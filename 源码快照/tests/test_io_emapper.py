"""Tests for :func:`thetaverse.enzyme._emapper.read_emapper`.

The fixtures reproduce, byte for byte, the legacy eggNOG-mapper summary
layout: the same filenames, the same columns, the same tab separator, and the
same COG letter-counting semantics. Nothing here runs eggNOG-mapper or touches
the network, and every file is written under ``tmp_path``.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.enzyme._emapper import (
    COG_CATEGORY_GROUPS,
    COG_CATEGORY_NAMES,
    read_emapper,
    read_emapper_chunked,
)

# The raw eggNOG-mapper annotation columns, in the order emapper emits them,
# with sample and source_file inserted at the front.
HITS_COLUMNS = [
    "sample",
    "source_file",
    "query",
    "seed_ortholog",
    "evalue",
    "score",
    "eggNOG_OGs",
    "max_annot_lvl",
    "COG_category",
    "Description",
    "Preferred_name",
    "PFAMs",
]

# sample, query, COG_category, Description, Preferred_name
HIT_ROWS = [
    ("s1", "s1_00001", "EGP", "ABC transporter permease", "potA"),
    ("s1", "s1_00002", "S", "hypothetical protein", "-"),
    ("s1", "s1_00003", "-", "hypothetical protein", "-"),
    ("s2", "s2_00001", "E", "aspartate kinase", "lysC"),
    ("s2", "s2_00002", "JK", "transcription antiterminator", "nusG"),
    ("s3", "s3_00001", "-", "hypothetical protein", "-"),
]


def _split_cog(value: object) -> list[str]:
    text = str(value).strip()
    if not text or text == "-" or text.lower() == "nan":
        return []
    if ";" in text or "," in text:
        return [item.strip() for item in re.split(r"[;,]", text) if item.strip()]
    if len(text) > 1 and all(char.isalpha() for char in text):
        return list(text)
    return [text]


def _cog_counts(emapper_df: pd.DataFrame, sample_name: str) -> pd.Series:
    exploded = emapper_df.assign(_cog=emapper_df["COG_category"].apply(_split_cog)).explode("_cog")
    # Drop empty splits and NaN cells from explode on empty lists (pandas
    # stringifies those as the literal "nan", which is not a COG category).
    exploded = exploded[exploded["_cog"].notna()]
    exploded["_cog"] = exploded["_cog"].astype(str).str.strip()
    exploded = exploded[(exploded["_cog"] != "") & (exploded["_cog"].str.lower() != "nan")]
    if exploded.empty:
        return pd.Series(name=sample_name, dtype=float)
    counts = exploded.groupby("_cog").size().astype(float)
    counts.name = sample_name
    return counts


def _read_emapper_annotations(path: Path) -> pd.DataFrame:
    header = None
    rows: list[list[str]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").strip().split("\t")
                continue
            rows.append(line.rstrip("\n").split("\t"))

    if header is None and rows:
        header = rows[0]
        rows = rows[1:]
    return pd.DataFrame(rows, columns=header)


def _summarize_emapper_files(
    sample_files: list[tuple[str, Path]],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    hits_frames: list[pd.DataFrame] = []
    count_series: list[pd.Series] = []

    for sample_name, file_path in sample_files:
        frame = _read_emapper_annotations(file_path).copy()
        frame.insert(0, "sample", sample_name)
        frame.insert(1, "source_file", str(file_path))
        hits_frames.append(frame)
        count_series.append(_cog_counts(frame, sample_name))

    hits_df = pd.concat(hits_frames, ignore_index=True) if hits_frames else pd.DataFrame()
    counts_df = pd.DataFrame(count_series).fillna(0) if count_series else pd.DataFrame()
    counts_df.index = (
        [series.name for series in count_series] if count_series else pd.Index([], name="sample")
    )
    counts_df.index.name = "sample"
    counts_df = counts_df.sort_index().sort_index(axis=1)

    if not counts_df.empty:
        long_df = counts_df.reset_index().melt(
            id_vars="sample", var_name="category", value_name="count"
        )
        long_df = long_df[long_df["count"] > 0].copy()
    else:
        long_df = pd.DataFrame(columns=["sample", "category", "count"])
    return hits_df, counts_df, long_df


def _hits_frame() -> pd.DataFrame:
    """Build the concatenated hit table the fixture writer emits."""
    records = []
    for sample, query, cog, description, preferred in HIT_ROWS:
        records.append(
            {
                "sample": sample,
                "source_file": f"/runs/{sample}/{sample}.emapper.annotations",
                "query": query,
                "seed_ortholog": "1234.ABC001",
                "evalue": "1.2e-40",
                "score": "150.5",
                "eggNOG_OGs": "COG0001@1|root,COG0001@2|Bacteria",
                "max_annot_lvl": "2|Bacteria",
                "COG_category": cog,
                "Description": description,
                "Preferred_name": preferred,
                "PFAMs": "ABC_tran",
            }
        )
    return pd.DataFrame(records, columns=HITS_COLUMNS)


def _counts_frame() -> pd.DataFrame:
    """Build the wide count matrix, exactly as ``_summarize_emapper_files`` does."""
    series = [_cog_counts(group, sample) for sample, group in _hits_frame().groupby("sample")]
    counts = pd.DataFrame(series).fillna(0)
    counts.index = [item.name for item in series]
    counts.index.name = "sample"
    return counts.sort_index().sort_index(axis=1)


def write_outputs(directory: Path, prefix: str = "eggnog") -> dict[str, Path]:
    """Write all four summary outputs into ``directory`` and return their paths."""
    directory.mkdir(parents=True, exist_ok=True)
    hits = _hits_frame()
    counts = _counts_frame()
    long_counts = counts.reset_index().melt(
        id_vars="sample", var_name="category", value_name="count"
    )
    long_counts = long_counts[long_counts["count"] > 0].copy()

    paths = {
        "hits": directory / f"{prefix}_hits.tsv",
        "cog_counts": directory / f"{prefix}_cog_counts.tsv",
        "counts": directory / f"{prefix}_counts.tsv",
        "cog_counts_long": directory / f"{prefix}_cog_counts_long.tsv",
    }
    hits.to_csv(paths["hits"], sep="\t", index=False)
    counts.to_csv(paths["cog_counts"], sep="\t")
    counts.to_csv(paths["counts"], sep="\t")
    long_counts.to_csv(paths["cog_counts_long"], sep="\t", index=False)
    return paths


# -- the long hit table -------------------------------------------------------


def test_hits_splits_multiletter_cog_into_one_count_per_letter(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"])

    # "EGP" on one protein is one count each for E, G and P.
    assert tdata.X.loc["s1", "E"] == 1.0
    assert tdata.X.loc["s1", "G"] == 1.0
    assert tdata.X.loc["s1", "P"] == 1.0
    assert tdata.X.loc["s1", "S"] == 1.0
    # "JK" on one protein is one count each for J and K.
    assert tdata.X.loc["s2", "J"] == 1.0
    assert tdata.X.loc["s2", "K"] == 1.0
    assert tdata.X.loc["s2", "E"] == 1.0
    # A letter another sample carries is zero here, not missing.
    assert tdata.X.loc["s2", "G"] == 0.0
    assert list(tdata.var_names) == ["E", "G", "J", "K", "P", "S"]
    assert tdata.assay_type == "cog"


def test_chunked_hits_expands_categories_without_materialising_full_table(tmp_path):
    paths = write_outputs(tmp_path)
    chunks = list(read_emapper_chunked(paths["hits"], chunksize=2))
    assert len(chunks) >= 2
    assert all({"sample", "cog_category", "source_file"} <= set(chunk.columns) for chunk in chunks)
    assert chunks[0].attrs["table"] == "hits"
    expanded = pd.concat(chunks, ignore_index=True)
    assert expanded.loc[expanded["sample"] == "s1", "cog_category"].tolist() == ["E", "G", "P", "S"]


def test_chunked_hits_rejects_invalid_chunk_size(tmp_path):
    paths = write_outputs(tmp_path)
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_emapper_chunked(paths["hits"], chunksize=0))


def test_hits_match_the_fixture_counts(tmp_path):
    """The reader must reproduce the letter-splitting counts exactly."""
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"])
    expected = _counts_frame()

    got = tdata.X.reindex(index=expected.index, columns=expected.columns).fillna(0.0)
    pd.testing.assert_frame_equal(got, expected.astype(float), check_names=False, check_freq=False)


def test_dash_only_sample_survives_as_an_all_zero_row(tmp_path):
    """s3's only protein is '-', so it was searched and found nothing."""
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"])

    assert "s3" in tdata.obs_names
    assert tdata.X.loc["s3"].sum() == 0.0


def test_hits_records_source_file_as_sample_metadata(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"])

    assert tdata.obs.loc["s1", "source_file"].endswith("s1.emapper.annotations")


def test_delimited_cog_values_are_split_on_the_delimiter_not_into_letters(tmp_path):
    frame = _hits_frame()
    frame.loc[0, "COG_category"] = "AB;CD"
    hits = tmp_path / "eggnog_hits.tsv"
    frame.to_csv(hits, sep="\t", index=False)

    tdata = read_emapper(hits)
    assert "AB" in tdata.var_names
    assert "CD" in tdata.var_names
    assert tdata.X.loc["s1", "AB"] == 1.0


def test_repeated_categories_within_a_sample_accumulate(tmp_path):
    frame = _hits_frame()
    frame.loc[1, "COG_category"] = "S"
    frame.loc[2, "COG_category"] = "S"
    hits = tmp_path / "eggnog_hits.tsv"
    frame.to_csv(hits, sep="\t", index=False)

    tdata = read_emapper(hits)
    assert tdata.X.loc["s1", "S"] == 2.0


# -- the wide and melted count tables ----------------------------------------


def test_wide_counts_table_gives_the_same_matrix_as_the_hits(tmp_path):
    paths = write_outputs(tmp_path)
    from_hits = read_emapper(paths["hits"])
    from_wide = read_emapper(paths["cog_counts"])

    pd.testing.assert_frame_equal(
        from_wide.X.reindex(index=from_hits.obs_names, columns=from_hits.var_names).fillna(0.0),
        from_hits.X,
        check_names=False,
    )


def test_counts_tsv_alias_is_read_the_same_way(tmp_path):
    paths = write_outputs(tmp_path)
    assert read_emapper(paths["counts"]).X.equals(read_emapper(paths["cog_counts"]).X)


def test_melted_long_counts_table_is_pivoted_back(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["cog_counts_long"])

    assert tdata.X.loc["s1", "E"] == 1.0
    assert tdata.X.loc["s2", "J"] == 1.0
    # The melted file drops zero cells, so s3 has no rows at all there.
    assert "s3" not in tdata.obs_names


def test_counts_layer_mirrors_x(tmp_path):
    paths = write_outputs(tmp_path)
    for key in ("hits", "cog_counts", "cog_counts_long"):
        tdata = read_emapper(paths[key])
        assert "counts" in tdata.layers
        pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)


# -- directory resolution -----------------------------------------------------


def test_directory_input_prefers_the_hit_table(tmp_path):
    write_outputs(tmp_path)
    tdata = read_emapper(tmp_path)

    assert tdata.name == "eggnog_hits"
    assert "s3" in tdata.obs_names  # only the hit table knows about s3
    assert tdata.provenance.to_list()[-1]["parameters"]["table"] == "hits"


def test_directory_input_with_table_override(tmp_path):
    write_outputs(tmp_path)

    wide = read_emapper(tmp_path, table="counts")
    assert wide.name == "eggnog_cog_counts"
    assert wide.provenance.to_list()[-1]["parameters"]["table"] == "wide"

    melted = read_emapper(tmp_path, table="long")
    assert melted.name == "eggnog_cog_counts_long"
    assert melted.provenance.to_list()[-1]["parameters"]["table"] == "long"


def test_directory_input_honours_a_custom_prefix(tmp_path):
    write_outputs(tmp_path, prefix="run7")
    tdata = read_emapper(tmp_path, prefix="run7")
    assert tdata.name == "run7_hits"


def test_unknown_table_argument_is_rejected(tmp_path):
    write_outputs(tmp_path)
    with pytest.raises(ValidationError, match="table must be one of"):
        read_emapper(tmp_path, table="cogs")  # type: ignore[arg-type]


# -- the samples= argument ----------------------------------------------------


def test_samples_argument_adds_all_zero_rows_for_searched_but_empty_samples(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"], samples=["s1", "s2", "s3", "s4"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3", "s4"]
    assert tdata.X.loc["s4"].sum() == 0.0
    assert not tdata.X.isna().to_numpy().any()


def test_samples_argument_applies_to_the_wide_table_too(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["cog_counts"], samples=["s2", "s1", "s9"])

    assert list(tdata.obs_names) == ["s2", "s1", "s9"]
    assert tdata.X.loc["s9"].sum() == 0.0
    assert tdata.X.loc["s2", "J"] == 1.0


def test_samples_argument_applies_to_the_melted_table_too(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["cog_counts_long"], samples=["s1", "s3"])

    assert list(tdata.obs_names) == ["s1", "s3"]
    assert tdata.X.loc["s3"].sum() == 0.0


def test_samples_argument_restricts_to_the_listed_samples(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"], samples=["s1"])
    assert list(tdata.obs_names) == ["s1"]


# -- annotation ---------------------------------------------------------------


@pytest.mark.parametrize("key", ["hits", "cog_counts", "cog_counts_long"])
def test_cog_names_are_attached_to_var(tmp_path, key):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths[key])

    assert "cog_name" in tdata.var.columns
    assert "cog_group" in tdata.var.columns
    assert tdata.var.loc["J", "cog_name"] == COG_CATEGORY_NAMES["J"]
    assert tdata.var.loc["J", "cog_group"] == "Information storage and processing"
    assert tdata.var.loc["E", "cog_group"] == "Metabolism"
    assert tdata.var.loc["S", "cog_name"] == "Function unknown"
    assert list(tdata.var.index) == list(tdata.var_names)


def test_unknown_category_letter_gets_a_missing_name(tmp_path):
    frame = _hits_frame()
    frame.loc[0, "COG_category"] = "@"
    hits = tmp_path / "eggnog_hits.tsv"
    frame.to_csv(hits, sep="\t", index=False)

    tdata = read_emapper(hits)
    assert "@" in tdata.var_names
    assert pd.isna(tdata.var.loc["@", "cog_name"])


def test_annotate_false_leaves_var_empty(tmp_path):
    paths = write_outputs(tmp_path)
    for key in ("hits", "cog_counts", "cog_counts_long"):
        tdata = read_emapper(paths[key], annotate=False)
        assert "cog_name" not in tdata.var.columns


def test_every_named_category_has_a_group():
    assert set(COG_CATEGORY_NAMES) == set(COG_CATEGORY_GROUPS)


# -- errors -------------------------------------------------------------------


def test_missing_file_raises_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError, match="no such file or directory"):
        read_emapper(tmp_path / "absent" / "eggnog_hits.tsv")


def test_empty_directory_raises_file_not_found_listing_the_patterns(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError) as excinfo:
        read_emapper(empty)
    message = str(excinfo.value)
    assert "eggNOG-mapper" in message
    assert "eggnog_hits.tsv" in message


@pytest.mark.parametrize("table", ["auto", "hits"])
def test_hit_table_without_a_cog_column_raises_parser_error(tmp_path, table):
    frame = _hits_frame().drop(columns=["COG_category", "eggNOG_OGs"])
    hits = tmp_path / "eggnog_hits.tsv"
    frame.to_csv(hits, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_emapper(hits, table=table)
    message = str(excinfo.value)
    assert "eggnog_hits.tsv" in message
    assert "COG" in message
    assert "Preferred_name" in message  # the available columns are listed


def test_header_only_file_raises_parser_error(tmp_path):
    hits = tmp_path / "eggnog_hits.tsv"
    hits.write_text("\t".join(HITS_COLUMNS) + "\n")

    with pytest.raises(ParserError, match="no rows"):
        read_emapper(hits)


def test_completely_empty_file_raises_parser_error(tmp_path):
    hits = tmp_path / "eggnog_hits.tsv"
    hits.write_text("")

    with pytest.raises(ParserError) as excinfo:
        read_emapper(hits)
    assert "eggnog_hits.tsv" in str(excinfo.value)


def test_hit_table_with_no_assigned_categories_raises_parser_error(tmp_path):
    frame = _hits_frame()
    frame["COG_category"] = "-"
    hits = tmp_path / "eggnog_hits.tsv"
    frame.to_csv(hits, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_emapper(hits)
    message = str(excinfo.value)
    assert "eggnog_hits.tsv" in message
    assert "COG_category" in message


def test_duplicate_sample_rows_in_the_wide_table_raise_parser_error(tmp_path):
    counts = _counts_frame()
    doubled = pd.concat([counts, counts.loc[["s1"]]])
    doubled.index.name = "sample"
    path = tmp_path / "eggnog_cog_counts.tsv"
    doubled.to_csv(path, sep="\t")

    with pytest.raises(ParserError, match="duplicate sample name"):
        read_emapper(path)


def test_ragged_file_raises_parser_error_naming_the_file(tmp_path):
    path = tmp_path / "eggnog_cog_counts.tsv"
    path.write_text("sample\tE\tG\ns1\t1\t2\ns2\t1\t2\t3\t4\t5\n")

    with pytest.raises(ParserError) as excinfo:
        read_emapper(path)
    assert "eggnog_cog_counts.tsv" in str(excinfo.value)


# -- provenance ---------------------------------------------------------------


def test_provenance_records_the_source_path_and_shape(tmp_path):
    paths = write_outputs(tmp_path)
    tdata = read_emapper(paths["hits"], samples=["s1", "s2", "s3"])

    record = tdata.provenance.to_list()[-1]
    assert record["operation"] == "io.read_emapper"
    assert record["inputs"] == [str(paths["hits"])]
    assert record["parameters"]["path"] == str(paths["hits"])
    assert record["parameters"]["assay_type"] == "cog"
    assert record["parameters"]["samples"] == ["s1", "s2", "s3"]
    assert "3 sample(s) x 6 COG category(ies)" in record["notes"]
    assert "eggnog_hits.tsv" in record["notes"]


# -- round trip through raw annotation files -----------------------------------


def test_reader_agrees_with_raw_annotation_round_trip(tmp_path):
    """Raw ``*.emapper.annotations`` files summarize to the same matrix the reader builds."""
    raw = tmp_path / "raw"
    raw.mkdir()
    for sample in ("s1", "s2"):
        rows = [row for row in HIT_ROWS if row[0] == sample]
        lines = ["## emapper-2.1.12", "#query\tseed_ortholog\tCOG_category\tDescription"]
        lines += [
            f"{query}\t1234.ABC001\t{cog}\t{description}" for _, query, cog, description, _ in rows
        ]
        (raw / f"{sample}.emapper.annotations").write_text("\n".join(lines) + "\n")

    sample_files = sorted((path.name.split(".")[0], path) for path in raw.glob("*.annotations"))
    _hits, counts_df, _long = _summarize_emapper_files(sample_files)

    out = tmp_path / "out"
    out.mkdir()
    counts_df.to_csv(out / "eggnog_cog_counts.tsv", sep="\t")
    tdata = read_emapper(out / "eggnog_cog_counts.tsv")

    pd.testing.assert_frame_equal(
        tdata.X,
        counts_df.astype(float).rename_axis(index="sample", columns="feature"),
        check_names=True,
    )


def test_assay_validates(tmp_path):
    paths = write_outputs(tmp_path)
    read_emapper(paths["hits"]).validate()
    read_emapper(paths["cog_counts"], samples=["s1", "s9"]).validate()
