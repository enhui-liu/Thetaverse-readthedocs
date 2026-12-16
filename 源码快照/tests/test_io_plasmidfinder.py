"""Tests for :func:`thetaverse.plasmid._plasmidfinder.read_plasmidfinder`.

The fixtures reproduce, byte for byte, the PlasmidFinder summary layout: a
tab-separated ``plasmidfinder_hits.tsv`` with no index, the wide
``plasmidfinder_plasmid_counts.tsv`` / ``plasmidfinder_counts.tsv`` matrices
written *with* their ``sample`` index, and the tidy
``plasmidfinder_plasmid_counts_long.tsv``. No PlasmidFinder executable, no
database and no network are involved.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.plasmid._plasmidfinder import read_plasmidfinder, read_plasmidfinder_chunked

# Column order exactly as ``parse_plasmidfinder_json`` builds it.
HIT_COLUMNS = [
    "sample",
    "database",
    "plasmid",
    "identity",
    "coverage",
    "contig_name",
    "positions_in_contig",
    "position_in_ref",
    "accession",
    "note",
    "hit_id",
    "source_file",
]

# s1 carries two IncFIB hits and one IncX1 hit; s2 carries a single low-identity
# IncFIB hit; s3 was searched but yielded nothing, so it never appears.
HIT_ROWS = [
    (
        "s1",
        "enterobacteriaceae",
        "IncFIB(AP001918)",
        100.00,
        1.0,
        "contig1",
        "1..682",
        "1..682",
        "AP001918",
        "",
        "hit1",
        "/raw/s1/data.json",
    ),
    (
        "s1",
        "enterobacteriaceae",
        "IncFIB(AP001918)",
        99.20,
        0.98,
        "contig4",
        "5..680",
        "1..682",
        "AP001918",
        "",
        "hit2",
        "/raw/s1/data.json",
    ),
    (
        "s1",
        "enterobacteriaceae",
        "IncX1",
        95.50,
        0.91,
        "contig2",
        "10..380",
        "1..372",
        "EU370913",
        "linked",
        "hit3",
        "/raw/s1/data.json",
    ),
    (
        "s2",
        "enterobacteriaceae",
        "IncFIB(AP001918)",
        88.00,
        0.72,
        "contig9",
        "3..500",
        "1..682",
        "AP001918",
        "",
        "hit4",
        "/raw/s2/data.json",
    ),
]


def write_hits(directory: Path, prefix: str = "plasmidfinder") -> Path:
    """Write ``<prefix>_hits.tsv`` in the summary layout."""
    frame = pd.DataFrame.from_records(list(HIT_ROWS), columns=HIT_COLUMNS)
    path = directory / f"{prefix}_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def _summarize() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pivot the fixture hits into the wide matrix and tidy counts."""
    hits = pd.DataFrame.from_records(list(HIT_ROWS), columns=HIT_COLUMNS)
    grouped = hits.groupby(["sample", "plasmid"], dropna=False).size().rename("count").reset_index()
    matrix = grouped.pivot_table(
        index="sample", columns="plasmid", values="count", aggfunc="sum", fill_value=0
    ).astype(int)
    matrix = matrix.loc[:, matrix.sum(axis=0).sort_values(ascending=False).index]
    return matrix, grouped


def write_outputs(directory: Path, prefix: str = "plasmidfinder") -> dict[str, Path]:
    """Write all four summary tables and return their paths."""
    matrix, grouped = _summarize()
    paths = {
        "hits": write_hits(directory, prefix),
        "plasmid_counts": directory / f"{prefix}_plasmid_counts.tsv",
        "counts": directory / f"{prefix}_counts.tsv",
        "plasmid_counts_long": directory / f"{prefix}_plasmid_counts_long.tsv",
    }
    matrix.to_csv(paths["plasmid_counts"], sep="\t")
    matrix.to_csv(paths["counts"], sep="\t")
    grouped.to_csv(paths["plasmid_counts_long"], sep="\t", index=False)
    return paths


# --------------------------------------------------------------------------- #
# the long hit table
# --------------------------------------------------------------------------- #


def test_reads_hit_table_counting_one_per_hit(tmp_path: Path) -> None:
    path = write_hits(tmp_path)

    tdata = read_plasmidfinder(path)

    assert tdata.assay_type == "plasmid"
    assert tdata.shape == (2, 2)
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert set(tdata.var_names) == {"IncFIB(AP001918)", "IncX1"}
    assert tdata.X.loc["s1", "IncFIB(AP001918)"] == 2.0
    assert tdata.X.loc["s1", "IncX1"] == 1.0
    assert tdata.X.loc["s2", "IncX1"] == 0.0
    assert tdata.layers["counts"].equals(tdata.X)
    tdata.validate()


def test_chunked_hits_preserve_replicon_rows_and_identity_filter(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)
    chunks = list(read_plasmidfinder_chunked(hits, chunksize=2, min_identity=95.0))

    assert [len(chunk) for chunk in chunks] == [2, 1]
    rows = pd.concat(chunks, ignore_index=True)
    assert {"sample", "plasmid", "count", "identity", "coverage", "accession"} <= set(rows.columns)
    assert rows["plasmid"].tolist() == ["IncFIB(AP001918)", "IncFIB(AP001918)", "IncX1"]
    assert rows["count"].tolist() == [1.0, 1.0, 1.0]
    assert chunks[0].attrs["chunksize"] == 2


def test_chunked_hits_reject_invalid_chunk_size(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_plasmidfinder_chunked(hits, chunksize=0))


def test_hit_table_attaches_database_and_accession_to_var(tmp_path: Path) -> None:
    tdata = read_plasmidfinder(write_hits(tmp_path))

    assert "database" in tdata.var.columns
    assert "accession" in tdata.var.columns
    assert tdata.var.loc["IncFIB(AP001918)", "accession"] == "AP001918"
    assert tdata.var.loc["IncX1", "accession"] == "EU370913"
    assert tdata.var.loc["IncX1", "database"] == "enterobacteriaceae"


def test_samples_argument_adds_all_zero_row_for_searched_empty_sample(tmp_path: Path) -> None:
    tdata = read_plasmidfinder(write_hits(tmp_path), samples=["s1", "s2", "s3"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert tdata.X.loc["s3"].sum() == 0.0
    assert not tdata.X.isna().any().any()


def test_min_identity_drops_weak_hits(tmp_path: Path) -> None:
    path = write_hits(tmp_path)

    tdata = read_plasmidfinder(path, min_identity=95.0)

    # s2's only hit sits at 88.0 identity, so the sample disappears entirely.
    assert list(tdata.obs_names) == ["s1"]
    assert tdata.X.loc["s1", "IncFIB(AP001918)"] == 2.0

    kept = read_plasmidfinder(path, min_identity=95.0, samples=["s1", "s2"])
    assert kept.X.loc["s2"].sum() == 0.0


def test_min_identity_filtering_everything_raises_parser_error(tmp_path: Path) -> None:
    path = write_hits(tmp_path)

    with pytest.raises(ParserError) as excinfo:
        read_plasmidfinder(path, min_identity=101.0)

    message = str(excinfo.value)
    assert str(path) in message
    assert "101.0" in message


def test_name_defaults_to_file_stem_and_can_be_overridden(tmp_path: Path) -> None:
    path = write_hits(tmp_path)

    assert read_plasmidfinder(path).name == "plasmidfinder_hits"
    assert read_plasmidfinder(path, name="replicons").name == "replicons"


# --------------------------------------------------------------------------- #
# the tidy count table and the wide matrix
# --------------------------------------------------------------------------- #


def test_reads_tidy_counts_long_table_using_its_count_column(tmp_path: Path) -> None:
    paths = write_outputs(tmp_path)

    tdata = read_plasmidfinder(paths["plasmid_counts_long"])

    assert tdata.shape == (2, 2)
    assert tdata.X.loc["s1", "IncFIB(AP001918)"] == 2.0
    assert tdata.X.loc["s2", "IncFIB(AP001918)"] == 1.0
    assert tdata.X.loc["s2", "IncX1"] == 0.0


def test_reads_wide_count_matrix(tmp_path: Path) -> None:
    paths = write_outputs(tmp_path)

    tdata = read_plasmidfinder(paths["counts"])

    assert tdata.assay_type == "plasmid"
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == ["IncFIB(AP001918)", "IncX1"]
    assert tdata.X.loc["s1", "IncFIB(AP001918)"] == 2.0
    assert tdata.layers["counts"].equals(tdata.X)
    tdata.validate()


def test_wide_matrix_honours_samples_argument(tmp_path: Path) -> None:
    paths = write_outputs(tmp_path)

    tdata = read_plasmidfinder(paths["plasmid_counts"], samples=["s2", "s1", "s3"])

    assert list(tdata.obs_names) == ["s2", "s1", "s3"]
    assert tdata.X.loc["s3"].sum() == 0.0
    assert tdata.X.loc["s1", "IncFIB(AP001918)"] == 2.0
    tdata.validate()


def test_min_identity_on_a_count_table_raises_parser_error(tmp_path: Path) -> None:
    paths = write_outputs(tmp_path)

    with pytest.raises(ParserError) as excinfo:
        read_plasmidfinder(paths["counts"], min_identity=99.0)

    message = str(excinfo.value)
    assert str(paths["counts"]) in message
    assert "identity" in message
    assert "_hits.tsv" in message


# --------------------------------------------------------------------------- #
# directory input
# --------------------------------------------------------------------------- #


def test_directory_input_prefers_the_hit_table(tmp_path: Path) -> None:
    write_outputs(tmp_path)

    tdata = read_plasmidfinder(tmp_path)

    assert tdata.name == "plasmidfinder_hits"
    assert tdata.provenance[-1].parameters["table"] == "hits"


def test_directory_input_with_only_the_wide_matrix(tmp_path: Path) -> None:
    matrix, _ = _summarize()
    matrix.to_csv(tmp_path / "plasmidfinder_counts.tsv", sep="\t")

    tdata = read_plasmidfinder(tmp_path)

    assert tdata.shape == (2, 2)
    assert tdata.provenance[-1].parameters["table"] == "counts"


@pytest.mark.parametrize(
    ("table", "expected_stem"),
    [
        ("hits", "plasmidfinder_hits"),
        ("counts", "plasmidfinder_counts"),
        ("long", "plasmidfinder_plasmid_counts_long"),
    ],
)
def test_table_argument_overrides_directory_resolution(
    tmp_path: Path, table: str, expected_stem: str
) -> None:
    write_outputs(tmp_path)

    tdata = read_plasmidfinder(tmp_path, table=table)  # type: ignore[arg-type]

    assert tdata.name == expected_stem
    assert tdata.shape == (2, 2)


def test_unknown_table_argument_raises_value_error(tmp_path: Path) -> None:
    write_outputs(tmp_path)

    with pytest.raises(ValueError, match="table must be one of"):
        read_plasmidfinder(tmp_path, table="wide")  # type: ignore[arg-type]


# --------------------------------------------------------------------------- #
# failure modes
# --------------------------------------------------------------------------- #


def test_missing_file_raises_file_not_found(tmp_path: Path) -> None:
    missing = tmp_path / "nope" / "plasmidfinder_hits.tsv"

    with pytest.raises(FileNotFoundError) as excinfo:
        read_plasmidfinder(missing)

    assert str(missing) in str(excinfo.value)


def test_directory_without_outputs_raises_file_not_found(tmp_path: Path) -> None:
    empty = tmp_path / "results"
    empty.mkdir()

    with pytest.raises(FileNotFoundError) as excinfo:
        read_plasmidfinder(empty)

    message = str(excinfo.value)
    assert str(empty) in message
    assert "plasmidfinder" in message


def test_hit_table_without_a_plasmid_column_raises_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "plasmidfinder_hits.tsv"
    pd.DataFrame({"sample": ["s1"], "database": ["enterobacteriaceae"], "identity": [99.0]}).to_csv(
        path, sep="\t", index=False
    )

    with pytest.raises(ParserError) as excinfo:
        read_plasmidfinder(path)

    message = str(excinfo.value)
    assert str(path) in message
    assert "plasmid" in message
    assert "database" in message  # the available columns are listed


def test_header_only_hit_table_raises_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "plasmidfinder_hits.tsv"
    path.write_text("\t".join(HIT_COLUMNS) + "\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_plasmidfinder(path)

    assert str(path) in str(excinfo.value)
    assert "no rows" in str(excinfo.value)


# --------------------------------------------------------------------------- #
# provenance
# --------------------------------------------------------------------------- #


def test_records_provenance(tmp_path: Path) -> None:
    path = write_hits(tmp_path)

    tdata = read_plasmidfinder(path, min_identity=95.0, samples=["s1", "s2"])

    record = tdata.provenance[-1]
    assert record.operation == "io.read_plasmidfinder"
    assert record.inputs == [str(path)]
    assert record.parameters["assay_type"] == "plasmid"
    assert record.parameters["min_identity"] == 95.0
    assert record.parameters["samples"] == ["s1", "s2"]
    assert "2 sample(s) x 2 plasmid replicon(s)" in record.notes
