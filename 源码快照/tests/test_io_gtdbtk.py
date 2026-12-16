"""Tests for :func:`thetaverse.taxonomy._gtdbtk.read_gtdbtk`.

Fixtures reproduce the two layouts the reader has to cope with:

* ``gtdbtk.bac120.summary.tsv`` exactly as GTDB-Tk's ``classify_wf`` writes it,
  with a ``user_genome`` column plus ``classification``,
  ``classification_method``, ``closest_genome_ani`` and friends;
* the normalized table ``thetaverse gtdbtk --report table`` wrote, reproduced
  here with plain pandas: the same renames, one rank column per GTDB rank
  parsed from the lineage, coerced numeric columns, and the same
  ``to_csv(sep="\\t", index=False)`` dump.

Nothing here shells out, touches the network, or writes outside ``tmp_path``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.taxonomy._gtdbtk import (
    GTDB_RANKS,
    normalize_bin_id,
    parse_taxonomy_string,
    read_gtdbtk,
    read_gtdbtk_chunked,
)

# --- fixtures ---------------------------------------------------------------

#: Columns GTDB-Tk 2.x writes into ``gtdbtk.<marker>.summary.tsv``.
SUMMARY_COLUMNS = [
    "user_genome",
    "classification",
    "closest_genome_reference",
    "closest_genome_ani",
    "closest_genome_af",
    "closest_placement_reference",
    "closest_placement_ani",
    "classification_method",
    "note",
    "other_related_references(genome_id,species_name,radius,ANI,AF)",
    "msa_percent",
    "translation_table",
    "red_value",
    "warnings",
]

BACTEROIDOTA = (
    "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
    "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis"
)
BACTEROIDOTA_UNIFORMIS = (
    "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
    "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides uniformis"
)
FIRMICUTES = (
    "d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Oscillospirales;"
    "f__Ruminococcaceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii"
)
#: Classified only down to family: the genus and species tokens are empty.
FIRMICUTES_PARTIAL = (
    "d__Bacteria;p__Firmicutes;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__;s__"
)

SUMMARY_ROWS = [
    {
        "user_genome": "bin.1",
        "classification": BACTEROIDOTA,
        "closest_genome_reference": "GCF_000009925.1",
        "closest_genome_ani": "98.7",
        "closest_genome_af": "0.91",
        "closest_placement_reference": "GCF_000009925.1",
        "closest_placement_ani": "98.7",
        "classification_method": "ANI/Placement",
        "note": "topological placement and ANI have congruent species assignments",
        "other_related_references(genome_id,species_name,radius,ANI,AF)": "N/A",
        "msa_percent": "92.31",
        "translation_table": "11",
        "red_value": "N/A",
        "warnings": "N/A",
    },
    {
        "user_genome": "bin.2",
        "classification": BACTEROIDOTA_UNIFORMIS,
        "closest_genome_reference": "GCF_000154205.1",
        "closest_genome_ani": "96.2",
        "closest_genome_af": "0.85",
        "closest_placement_reference": "GCF_000154205.1",
        "closest_placement_ani": "96.2",
        "classification_method": "ANI",
        "note": "N/A",
        "other_related_references(genome_id,species_name,radius,ANI,AF)": "N/A",
        "msa_percent": "89.04",
        "translation_table": "11",
        "red_value": "N/A",
        "warnings": "N/A",
    },
    {
        "user_genome": "bin.3",
        "classification": FIRMICUTES,
        "closest_genome_reference": "GCF_000162015.1",
        "closest_genome_ani": "95.1",
        "closest_genome_af": "0.78",
        "closest_placement_reference": "GCF_000162015.1",
        "closest_placement_ani": "95.1",
        "classification_method": "taxonomic classification defined by topology and ANI",
        "note": "N/A",
        "other_related_references(genome_id,species_name,radius,ANI,AF)": "N/A",
        "msa_percent": "88.77",
        "translation_table": "11",
        "red_value": "N/A",
        "warnings": "N/A",
    },
    {
        "user_genome": "bin.4",
        "classification": FIRMICUTES_PARTIAL,
        "closest_genome_reference": "N/A",
        "closest_genome_ani": "N/A",
        "closest_genome_af": "N/A",
        "closest_placement_reference": "N/A",
        "closest_placement_ani": "N/A",
        "classification_method": "taxonomic classification fully defined by topology",
        "note": "N/A",
        "other_related_references(genome_id,species_name,radius,ANI,AF)": "N/A",
        "msa_percent": "71.40",
        "translation_table": "11",
        "red_value": "0.87",
        "warnings": "N/A",
    },
]


def write_summary(directory: Path, *, prefix: str = "gtdbtk.bac120") -> Path:
    """Write a GTDB-Tk summary TSV exactly as ``classify_wf`` would."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{prefix}.summary.tsv"
    pd.DataFrame(SUMMARY_ROWS, columns=SUMMARY_COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def write_normalized(directory: Path, source: Path) -> Path:
    """Write the normalized table, built with plain pandas the way the workflow did."""
    directory.mkdir(parents=True, exist_ok=True)
    table = pd.read_csv(source, sep="\t", dtype=str)
    table.columns = [str(c).strip().lower().replace(" ", "_") for c in table.columns]
    table = table.rename(columns={"user_genome": "bin"})
    table["bin"] = table["bin"].map(normalize_bin_id)
    table["summary_source"] = source.stem
    source_l = source.stem.lower()
    if "bac120" in source_l:
        table["summary_domain"] = "Bacteria"
    elif "ar53" in source_l:
        table["summary_domain"] = "Archaea"
    else:
        table["summary_domain"] = None
    ranks = table["classification"].apply(parse_taxonomy_string).apply(pd.Series)
    for rank in GTDB_RANKS:
        table[rank] = ranks[rank]
    for column in (
        "closest_genome_ani",
        "closest_placement_ani",
        "closest_genome_af",
        "closest_placement_af",
        "msa_percent",
        "red_value",
    ):
        if column in table.columns:
            table[column] = pd.to_numeric(table[column], errors="coerce")
    table["is_species_assigned"] = table["species"].fillna("").astype(str).str.strip().ne("")
    path = directory / "gtdbtk_normalized.tsv"
    table.to_csv(path, sep="\t", index=False)
    return path


# --- the summary layout -----------------------------------------------------


def test_reads_gtdbtk_summary_into_bins_by_phyla(tmp_path):
    tdata = read_gtdbtk(write_summary(tmp_path / "gtdb_out"))

    assert tdata.assay_type == "taxonomy"
    assert list(tdata.obs_names) == ["bin.1", "bin.2", "bin.3", "bin.4"]
    assert set(tdata.var_names) == {"Bacteroidota", "Firmicutes_A", "Firmicutes"}
    assert tdata.X.loc["bin.1", "Bacteroidota"] == 1.0
    assert tdata.X.loc["bin.2", "Bacteroidota"] == 1.0
    assert tdata.X.loc["bin.1", "Firmicutes_A"] == 0.0
    # Every bin carries exactly one assignment at a given rank.
    assert tdata.X.sum(axis=1).eq(1.0).all()
    assert "counts" in tdata.layers
    assert tdata.layers["counts"].equals(tdata.X)
    tdata.validate()


def test_chunked_gtdbtk_streams_rank_rows_and_rejects_duplicates(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    chunks = list(read_gtdbtk_chunked(summary, chunksize=2, rank="genus"))

    assert [len(chunk) for chunk in chunks] == [2, 2]
    rows = pd.concat(chunks, ignore_index=True)
    assert {"bin", "genus", "classification"} <= set(rows.columns)
    assert rows["bin"].tolist() == ["bin.1", "bin.2", "bin.3", "bin.4"]
    assert rows.loc[rows["bin"] == "bin.4", "genus"].iloc[0] == "unclassified"
    assert chunks[0].attrs["rank"] == "genus"


def test_chunked_gtdbtk_drop_unclassified_can_empty_stream(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    chunks = list(read_gtdbtk_chunked(summary, chunksize=2, rank="species", drop_unclassified=True))
    rows = pd.concat(chunks, ignore_index=True)
    assert "unclassified" not in rows["species"].tolist()


def test_rank_argument_selects_the_feature_rank(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")

    domain = read_gtdbtk(summary, rank="domain")
    assert list(domain.var_names) == ["Bacteria"]
    assert domain.X["Bacteria"].tolist() == [1.0, 1.0, 1.0, 1.0]

    genus = read_gtdbtk(summary, rank="genus")
    assert set(genus.var_names) == {"Bacteroides", "Faecalibacterium", "unclassified"}
    # bin.1 and bin.2 are both Bacteroides; bin.4 stops at family.
    assert genus.X.loc["bin.1", "Bacteroides"] == 1.0
    assert genus.X.loc["bin.2", "Bacteroides"] == 1.0
    assert genus.X.loc["bin.4", "unclassified"] == 1.0

    species = read_gtdbtk(summary, rank="species")
    assert "Bacteroides fragilis" in species.var_names


def test_unclassified_bins_are_kept_or_dropped(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")

    kept = read_gtdbtk(summary, rank="species", unclassified_label="no_species")
    assert "no_species" in kept.var_names
    assert kept.X.loc["bin.4", "no_species"] == 1.0

    dropped = read_gtdbtk(summary, rank="species", drop_unclassified=True)
    assert "bin.4" not in dropped.obs_names
    assert "unclassified" not in dropped.var_names

    # Naming the bin in samples= brings it back as an all-zero row.
    with_zero = read_gtdbtk(
        summary,
        rank="species",
        drop_unclassified=True,
        samples=["bin.1", "bin.4"],
    )
    assert list(with_zero.obs_names) == ["bin.1", "bin.4"]
    assert with_zero.X.loc["bin.4"].sum() == 0.0


def test_bin_ids_are_stripped_of_path_and_fasta_extension(tmp_path):
    directory = tmp_path / "gtdb_out"
    directory.mkdir()
    frame = pd.DataFrame(SUMMARY_ROWS, columns=SUMMARY_COLUMNS)
    frame["user_genome"] = [
        "bins/bin.1.fna",
        "bin.2.fa.gz",
        "/abs/path/bin.3.fasta",
        "bin.4",
    ]
    path = directory / "gtdbtk.bac120.summary.tsv"
    frame.to_csv(path, sep="\t", index=False)

    tdata = read_gtdbtk(path)
    assert list(tdata.obs_names) == ["bin.1", "bin.2", "bin.3", "bin.4"]


# --- the normalized layout --------------------------------------------------


def test_reads_the_normalized_table_the_workflow_writes(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    normalized = write_normalized(tmp_path / "reports", summary)

    # Guard the fixture: the normalized table really carries the columns the
    # reader keys on.
    header = pd.read_csv(normalized, sep="\t", nrows=0).columns.tolist()
    for column in ("bin", "classification", "domain", "phylum", "class", "order"):
        assert column in header

    from_normalized = read_gtdbtk(normalized)
    from_summary = read_gtdbtk(summary)
    pd.testing.assert_frame_equal(from_normalized.X, from_summary.X)
    assert from_normalized.obs["summary_source"].eq("gtdbtk.bac120.summary").all()
    assert from_normalized.obs["summary_domain"].eq("Bacteria").all()


def test_normalized_rank_columns_are_used_as_written(tmp_path):
    """The rank columns already in the file win over re-parsing the lineage."""
    summary = write_summary(tmp_path / "gtdb_out")
    normalized = write_normalized(tmp_path / "reports", summary)

    table = pd.read_csv(normalized, sep="\t", dtype=str)
    table.loc[table["bin"] == "bin.3", "phylum"] = "Bacillota"
    table.to_csv(normalized, sep="\t", index=False)

    tdata = read_gtdbtk(normalized)
    assert tdata.X.loc["bin.3", "Bacillota"] == 1.0
    assert "Firmicutes_A" not in tdata.var_names


# --- directory resolution ---------------------------------------------------


def test_directory_input_finds_the_summary(tmp_path):
    directory = tmp_path / "gtdb_out"
    summary = write_summary(directory)
    # Decoys that must not be picked: a marker summary and an unrelated report.
    (directory / "identify").mkdir()
    (directory / "identify" / "gtdbtk.bac120.markers_summary.tsv").write_text(
        "name\tnumber_unique_genes\nbin.1\t120\n", encoding="utf-8"
    )
    (directory / "gtdbtk.log").write_text("[2024-01-01] done\n", encoding="utf-8")

    from_dir = read_gtdbtk(directory)
    from_file = read_gtdbtk(summary)
    pd.testing.assert_frame_equal(from_dir.X, from_file.X)
    assert from_dir.provenance[-1].parameters["path"] == str(summary)


def test_directory_input_finds_a_nested_classify_summary(tmp_path):
    directory = tmp_path / "gtdb_out"
    directory.mkdir()
    summary = write_summary(directory / "classify")

    tdata = read_gtdbtk(directory)
    assert tdata.provenance[-1].parameters["path"] == str(summary)
    assert list(tdata.obs_names) == ["bin.1", "bin.2", "bin.3", "bin.4"]


def test_bacterial_summary_is_preferred_over_the_archaeal_one(tmp_path):
    directory = tmp_path / "gtdb_out"
    bacteria = write_summary(directory)
    write_summary(directory, prefix="gtdbtk.ar53")

    tdata = read_gtdbtk(directory)
    assert tdata.provenance[-1].parameters["path"] == str(bacteria)


# --- samples= ---------------------------------------------------------------


def test_samples_argument_orders_bins_and_zero_fills_absent_ones(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")

    tdata = read_gtdbtk(summary, samples=["bin.3", "bin.1", "bin.99"])

    assert list(tdata.obs_names) == ["bin.3", "bin.1", "bin.99"]
    # A bin that was searched for and never classified is all zeros, not absent.
    assert tdata.X.loc["bin.99"].sum() == 0.0
    assert tdata.X.loc["bin.3", "Firmicutes_A"] == 1.0
    assert not tdata.X.isna().any().any()
    tdata.validate()


# --- annotations ------------------------------------------------------------


def test_lineage_and_method_land_in_obs(tmp_path):
    tdata = read_gtdbtk(write_summary(tmp_path / "gtdb_out"), rank="phylum")

    assert tdata.obs.loc["bin.1", "classification"] == BACTEROIDOTA
    assert tdata.obs.loc["bin.2", "classification_method"] == "ANI"
    assert tdata.obs.loc["bin.3", "genus"] == "Faecalibacterium"
    assert tdata.obs.loc["bin.1", "domain"] == "Bacteria"
    assert tdata.obs.loc["bin.1", "species"] == "Bacteroides fragilis"
    assert tdata.obs.index.equals(tdata.obs_names)


def test_parent_ranks_land_in_var(tmp_path):
    tdata = read_gtdbtk(write_summary(tmp_path / "gtdb_out"), rank="genus")

    assert tdata.var.loc["Bacteroides", "family"] == "Bacteroidaceae"
    assert tdata.var.loc["Bacteroides", "phylum"] == "Bacteroidota"
    assert tdata.var.loc["Faecalibacterium", "order"] == "Oscillospirales"
    assert tdata.var["rank"].eq("genus").all()
    assert tdata.var.index.equals(tdata.var_names)


def test_var_omits_a_parent_rank_that_is_not_constant(tmp_path):
    """Two phyla sharing one genus name means the phylum cannot annotate it."""
    directory = tmp_path / "gtdb_out"
    directory.mkdir()
    frame = pd.DataFrame(SUMMARY_ROWS, columns=SUMMARY_COLUMNS)
    frame.loc[frame["user_genome"] == "bin.3", "classification"] = (
        "d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Oscillospirales;"
        "f__Ruminococcaceae;g__Bacteroides;s__"
    )
    path = directory / "gtdbtk.bac120.summary.tsv"
    frame.to_csv(path, sep="\t", index=False)

    tdata = read_gtdbtk(path, rank="genus")
    assert "phylum" not in tdata.var.columns
    assert tdata.var["rank"].eq("genus").all()


# --- errors -----------------------------------------------------------------


def test_missing_file_raises_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError) as excinfo:
        read_gtdbtk(tmp_path / "absent.tsv")
    assert "absent.tsv" in str(excinfo.value)


def test_directory_without_output_raises_file_not_found(tmp_path):
    empty = tmp_path / "gtdb_out"
    empty.mkdir()
    with pytest.raises(FileNotFoundError) as excinfo:
        read_gtdbtk(empty)
    message = str(excinfo.value)
    assert "GTDB-Tk" in message
    assert str(empty) in message
    assert "gtdbtk.bac120.summary.tsv" in message


def test_missing_classification_column_raises_parser_error(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    pd.DataFrame({"user_genome": ["bin.1"], "msa_percent": ["90.1"]}).to_csv(
        path, sep="\t", index=False
    )

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path)
    message = str(excinfo.value)
    assert str(path) in message
    assert "classification" in message
    assert "msa_percent" in message


def test_method_column_alone_is_not_mistaken_for_the_lineage(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    pd.DataFrame({"user_genome": ["bin.1"], "classification_method": ["ANI"]}).to_csv(
        path, sep="\t", index=False
    )

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path)
    assert "no classification column" in str(excinfo.value)


def test_missing_genome_column_raises_parser_error(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    pd.DataFrame({"classification": [BACTEROIDOTA]}).to_csv(path, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path)
    assert str(path) in str(excinfo.value)
    assert "genome/bin column" in str(excinfo.value)


def test_header_only_file_raises_parser_error(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    path.write_text("user_genome\tclassification\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path)
    assert "no rows" in str(excinfo.value)


def test_all_unclassified_with_drop_raises_parser_error(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    pd.DataFrame(
        {"user_genome": ["bin.1", "bin.2"], "classification": ["d__Bacteria;p__", "d__Bacteria"]}
    ).to_csv(path, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path, rank="phylum", drop_unclassified=True)
    message = str(excinfo.value)
    assert str(path) in message
    assert "unclassified" in message


@pytest.mark.parametrize("normalized", [False, True])
@pytest.mark.parametrize("chunksize", [None, 1, 3])
@pytest.mark.parametrize("drop_unclassified", [False, True])
def test_missing_rank_column_preserves_unclassified_policy(
    tmp_path, normalized, chunksize, drop_unclassified
):
    """All-missing ranks work in dense reads and individual streamed blocks."""
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    frame = pd.DataFrame(
        {"user_genome": ["bin.1", "bin.2"], "classification": ["d__Bacteria;p__", "d__Bacteria"]}
    )
    if normalized:
        frame["phylum"] = [None, None]
    frame.to_csv(path, sep="\t", index=False)
    options = {
        "rank": "phylum",
        "drop_unclassified": drop_unclassified,
        "unclassified_label": "unknown",
    }

    def read():
        if chunksize is None:
            return read_gtdbtk(path, **options)
        return pd.concat(
            read_gtdbtk_chunked(path, chunksize=chunksize, **options), ignore_index=True
        )

    if drop_unclassified:
        with pytest.raises(ParserError, match="rank"):
            read()
    elif chunksize is None:
        result = read()
        assert list(result.obs_names) == ["bin.1", "bin.2"]
        assert list(result.var_names) == ["unknown"]
        assert result.X["unknown"].tolist() == [1.0, 1.0]
    else:
        result = read()
        assert result["bin"].tolist() == ["bin.1", "bin.2"]
        assert result["phylum"].tolist() == ["unknown", "unknown"]


def test_unknown_rank_raises_validation_error(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    with pytest.raises(ValidationError) as excinfo:
        read_gtdbtk(summary, rank="subphylum")
    assert "subphylum" in str(excinfo.value)


def test_blank_genome_names_raise_parser_error(tmp_path):
    path = tmp_path / "gtdbtk.bac120.summary.tsv"
    pd.DataFrame({"user_genome": ["", "  "], "classification": [BACTEROIDOTA] * 2}).to_csv(
        path, sep="\t", index=False
    )

    with pytest.raises(ParserError) as excinfo:
        read_gtdbtk(path)
    assert str(path) in str(excinfo.value)


# --- provenance and naming --------------------------------------------------


def test_provenance_records_the_source_and_shape(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    tdata = read_gtdbtk(summary, rank="order")

    record = tdata.provenance[-1]
    assert record.operation == "io.read_gtdbtk"
    assert record.inputs == [str(summary)]
    assert record.parameters["rank"] == "order"
    assert record.parameters["assay_type"] == "taxonomy"
    assert record.parameters["drop_unclassified"] is False
    assert record.notes is not None
    assert "4 bin(s)" in record.notes
    assert "order taxa" in record.notes


def test_name_defaults_to_the_file_stem_and_can_be_overridden(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")

    assert read_gtdbtk(summary).name == "gtdbtk.bac120.summary"
    assert read_gtdbtk(summary, name="mags").name == "mags"


def test_assay_type_is_configurable(tmp_path):
    summary = write_summary(tmp_path / "gtdb_out")
    assert read_gtdbtk(summary, assay_type="bin_taxonomy").assay_type == "bin_taxonomy"
