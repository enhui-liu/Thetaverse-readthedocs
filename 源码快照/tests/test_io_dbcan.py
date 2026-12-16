"""Tests for :func:`thetaverse.enzyme._dbcan.read_dbcan`.

Fixtures reproduce exactly the byte layout the legacy dbCAN workflow wrote:
the fixture writer below keeps the same filenames, column order, separators
and count-matrix semantics, so the reader is tested against the real output
layout rather than against an assumption about it; the hand-written fixtures
then cover the edges (legacy alias only, custom prefixes, malformed input).

Nothing here shells out, touches the network, or writes outside ``tmp_path``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.enzyme._dbcan import read_dbcan, read_dbcan_chunked

# --------------------------------------------------------------------------
# fixtures
# --------------------------------------------------------------------------

CAZY_CLASS_ORDER = ["GH", "GT", "PL", "CE", "AA", "CBM"]
HIT_COLUMNS = [
    "sample",
    "query",
    "family",
    "class",
    "coverage",
    "tool",
    "source_file",
    "raw_annotation",
    "score",
]

#: One row per (sample, query, family, tool). ``s1`` has GH13 twice (two
#: queries) plus one GT2; ``s2`` has GH13 once from two tools, so it counts
#: twice, and one PL1.
_HIT_ROWS: list[dict[str, object]] = [
    {
        "sample": "s1",
        "query": "s1_00001",
        "family": "GH13",
        "class": "GH",
        "coverage": 0.91,
        "tool": "overview",
        "source_file": "/runs/s1/overview.tsv",
        "raw_annotation": "GH13_31(1-450)",
        "score": None,
    },
    {
        "sample": "s1",
        "query": "s1_00002",
        "family": "GH13",
        "class": "GH",
        "coverage": 0.88,
        "tool": "hmmer",
        "source_file": "/runs/s1/hmmer.out",
        "raw_annotation": "GH13.hmm",
        "score": None,
    },
    {
        "sample": "s1",
        "query": "s1_00003",
        "family": "GT2",
        "class": "GT",
        "coverage": None,
        "tool": "diamond",
        "source_file": "/runs/s1/diamond.out",
        "raw_annotation": "gb|ACD12345.1|GT2",
        "score": "312",
    },
    {
        "sample": "s2",
        "query": "s2_00007",
        "family": "GH13",
        "class": "GH",
        "coverage": 0.75,
        "tool": "overview",
        "source_file": "/runs/s2/overview.tsv",
        "raw_annotation": "GH13",
        "score": None,
    },
    {
        "sample": "s2",
        "query": "s2_00007",
        "family": "GH13",
        "class": "GH",
        "coverage": None,
        "tool": "hmmer",
        "source_file": "/runs/s2/hmmer.out",
        "raw_annotation": "GH13.hmm",
        "score": None,
    },
    {
        "sample": "s2",
        "query": "s2_00011",
        "family": "PL1",
        "class": "PL",
        "coverage": 0.60,
        "tool": "overview",
        "source_file": "/runs/s2/overview.tsv",
        "raw_annotation": "PL1",
        "score": None,
    },
]

#: Counts implied by ``_HIT_ROWS``, per level.
_EXPECTED_FAMILY = {
    ("s1", "GH13"): 2.0,
    ("s1", "GT2"): 1.0,
    ("s1", "PL1"): 0.0,
    ("s2", "GH13"): 2.0,
    ("s2", "GT2"): 0.0,
    ("s2", "PL1"): 1.0,
}
_EXPECTED_CLASS = {
    ("s1", "GH"): 2.0,
    ("s1", "GT"): 1.0,
    ("s1", "PL"): 0.0,
    ("s2", "GH"): 2.0,
    ("s2", "GT"): 0.0,
    ("s2", "PL"): 1.0,
}


def _count_matrix(
    hits: pd.DataFrame, group_col: str = "sample", feature_col: str = "family"
) -> pd.DataFrame:
    work = hits[[group_col, feature_col]].dropna().copy()
    work[group_col] = work[group_col].astype(str)
    work[feature_col] = work[feature_col].astype(str)
    matrix = work.groupby([group_col, feature_col]).size().unstack(fill_value=0)
    matrix.index.name = group_col
    matrix.columns.name = feature_col

    if feature_col == "class":
        ordered = [feature for feature in CAZY_CLASS_ORDER if feature in matrix.columns]
        ordered += [feature for feature in matrix.columns if feature not in ordered]
        matrix = matrix.loc[:, ordered]
    else:
        matrix = matrix.loc[:, matrix.sum(axis=0).sort_values(ascending=False).index]
    return matrix.astype(int)


def _matrix_to_long(matrix: pd.DataFrame, group_name: str, feature_name: str) -> pd.DataFrame:
    long_df = matrix.stack().reset_index(name="count")
    long_df.columns = [group_name, feature_name, "count"]
    return long_df.loc[long_df["count"] > 0].reset_index(drop=True)


def _write_analysis_tables(
    hits: pd.DataFrame, out_dir: Path, prefix: str = "dbcan", group_col: str = "sample"
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)

    family_counts = _count_matrix(hits, group_col=group_col, feature_col="family")
    class_counts = _count_matrix(hits, group_col=group_col, feature_col="class")
    family_long = _matrix_to_long(family_counts, group_name=group_col, feature_name="family")
    class_long = _matrix_to_long(class_counts, group_name=group_col, feature_name="class")

    hits.to_csv(out_dir / f"{prefix}_hits.tsv", sep="\t", index=False)
    family_counts.to_csv(out_dir / f"{prefix}_family_counts.tsv", sep="\t")
    family_counts.to_csv(out_dir / f"{prefix}_counts.tsv", sep="\t")
    family_long.to_csv(out_dir / f"{prefix}_family_counts_long.tsv", sep="\t", index=False)
    class_counts.to_csv(out_dir / f"{prefix}_class_counts.tsv", sep="\t")
    class_long.to_csv(out_dir / f"{prefix}_class_counts_long.tsv", sep="\t", index=False)


@pytest.fixture
def hits_frame() -> pd.DataFrame:
    """The long hit table in memory, in the documented column order."""
    return pd.DataFrame.from_records(_HIT_ROWS, columns=HIT_COLUMNS)


@pytest.fixture
def dbcan_dir(tmp_path: Path, hits_frame: pd.DataFrame) -> Path:
    """A directory of dbCAN summaries written by the fixture writer."""
    out_dir = tmp_path / "dbcan_out"
    _write_analysis_tables(hits_frame, out_dir, prefix="dbcan", group_col="sample")
    return out_dir


def _assert_matches(tdata, expected: dict[tuple[str, str], float]) -> None:
    """Every (sample, feature) cell equals the expected count."""
    for (sample, feature), value in expected.items():
        assert tdata.X.loc[sample, feature] == pytest.approx(value), (
            f"{sample}/{feature}: expected {value}, got {tdata.X.loc[sample, feature]}"
        )


# --------------------------------------------------------------------------
# the fixture is faithful to the documented layout
# --------------------------------------------------------------------------


def test_writer_produces_the_expected_files(dbcan_dir: Path) -> None:
    """The writer really produced every file this module claims to read."""
    written = {path.name for path in dbcan_dir.iterdir()}
    assert written == {
        "dbcan_hits.tsv",
        "dbcan_family_counts.tsv",
        "dbcan_family_counts_long.tsv",
        "dbcan_class_counts.tsv",
        "dbcan_class_counts_long.tsv",
        "dbcan_counts.tsv",
    }


def test_counts_alias_is_byte_identical(dbcan_dir: Path) -> None:
    """dbcan_counts.tsv really is a copy of dbcan_family_counts.tsv."""
    assert (dbcan_dir / "dbcan_counts.tsv").read_bytes() == (
        dbcan_dir / "dbcan_family_counts.tsv"
    ).read_bytes()


def test_hit_table_header_is_the_documented_one(dbcan_dir: Path) -> None:
    """The long table's header matches the columns the reader is written against."""
    header = (dbcan_dir / "dbcan_hits.tsv").read_text(encoding="utf-8").splitlines()[0]
    assert header.split("\t") == HIT_COLUMNS


# --------------------------------------------------------------------------
# long path
# --------------------------------------------------------------------------


def test_reads_hits_at_family_level(dbcan_dir: Path) -> None:
    """The long hit table pivots to a samples-by-family count matrix."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")

    assert tdata.assay_type == "cazyme"
    assert tdata.name == "dbcan_family"
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert set(tdata.var_names) == {"GH13", "GT2", "PL1"}
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_chunked_hits_stream_canonical_rows(dbcan_dir: Path) -> None:
    chunks = list(read_dbcan_chunked(dbcan_dir / "dbcan_hits.tsv", chunksize=2))
    assert len(chunks) == 3
    assert all({"sample", "feature", "count", "class"} <= set(chunk.columns) for chunk in chunks)
    assert chunks[0].attrs["level"] == "family"
    rows = pd.concat(chunks, ignore_index=True)
    assert rows.groupby(["sample", "feature"])["count"].sum().to_dict() == {
        ("s1", "GH13"): 2.0,
        ("s1", "GT2"): 1.0,
        ("s2", "GH13"): 2.0,
        ("s2", "PL1"): 1.0,
    }


def test_chunked_hits_reject_invalid_chunk_size(dbcan_dir: Path) -> None:
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_dbcan_chunked(dbcan_dir / "dbcan_hits.tsv", chunksize=0))


def test_reads_hits_at_class_level(dbcan_dir: Path) -> None:
    """``level="class"`` pivots the same file on the CAZy class column."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv", level="class")

    assert tdata.name == "dbcan_class"
    assert set(tdata.var_names) == {"GH", "GT", "PL"}
    _assert_matches(tdata, _EXPECTED_CLASS)


def test_counts_layer_mirrors_the_matrix(dbcan_dir: Path) -> None:
    """The raw counts are also kept in ``layers["counts"]``."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")
    pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)


def test_long_and_wide_routes_agree(dbcan_dir: Path) -> None:
    """Counting hit rows reproduces the pivoted count matrix."""
    from_hits = read_dbcan(dbcan_dir, table="hits")
    from_counts = read_dbcan(dbcan_dir, table="counts")

    aligned = from_counts.X.reindex(index=from_hits.obs_names, columns=from_hits.var_names)
    pd.testing.assert_frame_equal(from_hits.X, aligned, check_names=False)


def test_reads_the_tidy_counts_long_table(dbcan_dir: Path) -> None:
    """A ``*_counts_long.tsv`` file is used with its explicit ``count`` column."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts_long.tsv")

    assert set(tdata.var_names) == {"GH13", "GT2", "PL1"}
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_duplicate_hits_are_summed_not_deduplicated(dbcan_dir: Path) -> None:
    """One query hit by two tools counts twice, exactly as count_matrix does."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")
    # s2_00007 is reported by both overview and hmmer.
    assert tdata.X.loc["s2", "GH13"] == pytest.approx(2.0)


# --------------------------------------------------------------------------
# wide path
# --------------------------------------------------------------------------


def test_reads_the_family_count_matrix(dbcan_dir: Path) -> None:
    """dbcan_family_counts.tsv is read as an already-pivoted matrix."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts.tsv")

    assert tdata.assay_type == "cazyme"
    assert set(tdata.var_names) == {"GH13", "GT2", "PL1"}
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_reads_the_class_count_matrix(dbcan_dir: Path) -> None:
    """dbcan_class_counts.tsv is read at class level."""
    tdata = read_dbcan(dbcan_dir / "dbcan_class_counts.tsv", level="class")

    assert set(tdata.var_names) == {"GH", "GT", "PL"}
    _assert_matches(tdata, _EXPECTED_CLASS)


def test_legacy_counts_alias_is_read_as_family_counts(dbcan_dir: Path) -> None:
    """The legacy dbcan_counts.tsv name gives the same tdata as the new name."""
    alias = read_dbcan(dbcan_dir / "dbcan_counts.tsv")
    canonical = read_dbcan(dbcan_dir / "dbcan_family_counts.tsv")
    pd.testing.assert_frame_equal(alias.X, canonical.X)


def test_directory_holding_only_the_legacy_alias_resolves(tmp_path: Path, dbcan_dir: Path) -> None:
    """A directory with only dbcan_counts.tsv is still found by table="counts"."""
    legacy_only = tmp_path / "legacy"
    legacy_only.mkdir()
    (legacy_only / "dbcan_counts.tsv").write_bytes((dbcan_dir / "dbcan_counts.tsv").read_bytes())

    tdata = read_dbcan(legacy_only, table="counts")
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_wide_matrix_is_numeric(dbcan_dir: Path) -> None:
    """Counts are coerced to float, not left as object/string columns."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts.tsv")
    assert all(pd.api.types.is_float_dtype(dtype) for dtype in tdata.X.dtypes)
    tdata.validate()


# --------------------------------------------------------------------------
# directory resolution
# --------------------------------------------------------------------------


def test_directory_input_prefers_the_hit_table(dbcan_dir: Path) -> None:
    """With everything present, "auto" opens the long table (it carries more)."""
    tdata = read_dbcan(dbcan_dir)
    record = tdata.provenance[-1]
    assert Path(record.parameters["path"]).name == "dbcan_hits.tsv"
    assert "long hit table" in record.notes


def test_directory_input_falls_back_to_the_count_matrix(tmp_path: Path, dbcan_dir: Path) -> None:
    """Without a hit table, "auto" falls back to the count matrix."""
    counts_only = tmp_path / "counts_only"
    counts_only.mkdir()
    (counts_only / "dbcan_family_counts.tsv").write_bytes(
        (dbcan_dir / "dbcan_family_counts.tsv").read_bytes()
    )

    tdata = read_dbcan(counts_only)
    assert Path(tdata.provenance[-1].parameters["path"]).name == "dbcan_family_counts.tsv"
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_table_counts_overrides_the_hit_table(dbcan_dir: Path) -> None:
    """table="counts" opens the matrix even though the hit table is present."""
    tdata = read_dbcan(dbcan_dir, table="counts")
    assert Path(tdata.provenance[-1].parameters["path"]).name == "dbcan_family_counts.tsv"


def test_directory_input_honours_the_level_for_counts(dbcan_dir: Path) -> None:
    """table="counts" with level="class" picks the class matrix, not the family one."""
    tdata = read_dbcan(dbcan_dir, level="class", table="counts")
    assert Path(tdata.provenance[-1].parameters["path"]).name == "dbcan_class_counts.tsv"
    _assert_matches(tdata, _EXPECTED_CLASS)


def test_custom_prefix_is_found(tmp_path: Path, hits_frame: pd.DataFrame) -> None:
    """A non-default --prefix still resolves, since the patterns are suffix-based."""
    out_dir = tmp_path / "cazy_out"
    _write_analysis_tables(hits_frame, out_dir, prefix="cazy", group_col="sample")

    tdata = read_dbcan(out_dir)
    assert Path(tdata.provenance[-1].parameters["path"]).name == "cazy_hits.tsv"
    _assert_matches(tdata, _EXPECTED_FAMILY)


# --------------------------------------------------------------------------
# samples=
# --------------------------------------------------------------------------


def test_samples_adds_all_zero_rows_from_the_long_table(dbcan_dir: Path) -> None:
    """A searched-but-empty sample becomes a zero row, not a missing row."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv", samples=["s1", "s2", "s3"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert tdata.X.loc["s3"].sum() == pytest.approx(0.0)
    assert not tdata.X.isna().to_numpy().any()
    _assert_matches(tdata, _EXPECTED_FAMILY)


def test_samples_adds_all_zero_rows_from_the_wide_table(dbcan_dir: Path) -> None:
    """The same holds when reading the already-pivoted matrix."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts.tsv", samples=["s3", "s1", "s2"])

    assert list(tdata.obs_names) == ["s3", "s1", "s2"]
    assert tdata.X.loc["s3"].sum() == pytest.approx(0.0)
    tdata.validate()


def test_samples_can_restrict_to_a_subset(dbcan_dir: Path) -> None:
    """Samples left out of ``samples`` are dropped from the ThetaData."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv", samples=["s2"])
    assert list(tdata.obs_names) == ["s2"]
    assert tdata.X.loc["s2", "GH13"] == pytest.approx(2.0)


# --------------------------------------------------------------------------
# annotation
# --------------------------------------------------------------------------


def test_class_annotation_lands_in_var_from_the_long_table(dbcan_dir: Path) -> None:
    """The hit table's ``class`` column becomes per-feature metadata."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")

    assert "class" in tdata.var.columns
    assert tdata.var.loc["GH13", "class"] == "GH"
    assert tdata.var.loc["GT2", "class"] == "GT"
    assert tdata.var.loc["PL1", "class"] == "PL"


def test_class_annotation_is_derived_for_the_wide_table(dbcan_dir: Path) -> None:
    """The matrix carries no class column, so it is derived from the family label."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts.tsv")

    assert tdata.var.loc["GH13", "class"] == "GH"
    assert tdata.var.loc["PL1", "class"] == "PL"


def test_class_annotation_is_derived_for_the_tidy_table(dbcan_dir: Path) -> None:
    """A ``*_family_counts_long.tsv`` has no class column either."""
    tdata = read_dbcan(dbcan_dir / "dbcan_family_counts_long.tsv")
    assert tdata.var.loc["GT2", "class"] == "GT"


def test_var_is_aligned_with_the_features(dbcan_dir: Path) -> None:
    """var is indexed by exactly the feature names, in order."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")
    assert list(tdata.var.index) == list(tdata.var_names)


def test_varying_annotation_is_not_attached(dbcan_dir: Path) -> None:
    """Per-hit columns like coverage vary within a family and stay out of var."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")
    assert set(tdata.var.columns) == {"class"}


def test_class_level_assay_has_no_redundant_annotation(dbcan_dir: Path) -> None:
    """At class level the feature *is* the class, so nothing is duplicated."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv", level="class")
    assert list(tdata.var.columns) == []


# --------------------------------------------------------------------------
# errors
# --------------------------------------------------------------------------


def test_missing_file_raises_file_not_found(tmp_path: Path) -> None:
    """A path that does not exist names itself in the error."""
    missing = tmp_path / "nope" / "dbcan_hits.tsv"
    with pytest.raises(FileNotFoundError, match=r"dbcan_hits\.tsv"):
        read_dbcan(missing)


def test_empty_directory_lists_the_patterns_tried(tmp_path: Path) -> None:
    """An empty directory reports what was searched for."""
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError) as info:
        read_dbcan(empty)
    message = str(info.value)
    assert str(empty) in message
    assert "*dbcan_hits.tsv" in message
    assert "*family_counts.tsv" in message


def test_class_counts_alone_is_not_mistaken_for_family_counts(
    tmp_path: Path, dbcan_dir: Path
) -> None:
    """A directory with only the class matrix does not silently answer for families."""
    class_only = tmp_path / "class_only"
    class_only.mkdir()
    (class_only / "dbcan_class_counts.tsv").write_bytes(
        (dbcan_dir / "dbcan_class_counts.tsv").read_bytes()
    )

    with pytest.raises(FileNotFoundError, match="family_counts"):
        read_dbcan(class_only, table="counts")


def test_header_only_hit_table_raises_parser_error(tmp_path: Path) -> None:
    """A file with a header and no rows is a parse failure, not an empty tdata."""
    path = tmp_path / "dbcan_hits.tsv"
    path.write_text("\t".join(HIT_COLUMNS) + "\n", encoding="utf-8")

    with pytest.raises(ParserError) as info:
        read_dbcan(path)
    message = str(info.value)
    assert str(path) in message
    assert "no rows" in message


def test_hit_table_without_a_family_column_raises_parser_error(tmp_path: Path) -> None:
    """A malformed hit table names the file and lists the columns it did have."""
    path = tmp_path / "dbcan_hits.tsv"
    path.write_text("sample\tquery\tclass\tcoverage\ns1\ts1_00001\tGH\t0.9\n", encoding="utf-8")

    with pytest.raises(ParserError) as info:
        read_dbcan(path, level="family")
    message = str(info.value)
    assert str(path) in message
    assert "family" in message
    assert "coverage" in message, "the error should list the columns that were available"


def test_tidy_table_at_the_wrong_level_raises_parser_error(dbcan_dir: Path) -> None:
    """Asking for classes from the family tidy table fails loudly."""
    path = dbcan_dir / "dbcan_family_counts_long.tsv"
    with pytest.raises(ParserError) as info:
        read_dbcan(path, level="class")
    assert str(path) in str(info.value)


def test_matrix_with_no_numeric_columns_raises_parser_error(tmp_path: Path) -> None:
    """A count matrix whose cells are not numbers is a parse failure."""
    path = tmp_path / "dbcan_family_counts.tsv"
    path.write_text("sample\tGH13\ns1\tlots\ns2\tsome\n", encoding="utf-8")

    with pytest.raises(ParserError) as info:
        read_dbcan(path)
    message = str(info.value)
    assert str(path) in message
    assert "numeric" in message


def test_unparseable_file_raises_parser_error(tmp_path: Path) -> None:
    """A corrupt file reports the file, not a raw pandas/codec traceback."""
    path = tmp_path / "dbcan_family_counts.tsv"
    path.write_bytes(b"sample\tGH13\ns1\t\xff\xfe\x00\x81\n")

    with pytest.raises(ParserError) as info:
        read_dbcan(path)
    assert str(path) in str(info.value)


@pytest.mark.parametrize("bad_level", ["families", "cazy", ""])
def test_unknown_level_is_rejected(dbcan_dir: Path, bad_level: str) -> None:
    """An unsupported level fails before any file is opened."""
    with pytest.raises(ValidationError, match="level"):
        read_dbcan(dbcan_dir, level=bad_level)  # type: ignore[arg-type]


def test_unknown_table_is_rejected(dbcan_dir: Path) -> None:
    """An unsupported table selector fails the same way."""
    with pytest.raises(ValidationError, match="table"):
        read_dbcan(dbcan_dir, table="matrix")  # type: ignore[arg-type]


# --------------------------------------------------------------------------
# provenance
# --------------------------------------------------------------------------


def test_provenance_records_the_read(dbcan_dir: Path) -> None:
    """The read is logged with its operation, inputs, parameters and shape."""
    path = dbcan_dir / "dbcan_hits.tsv"
    tdata = read_dbcan(path, samples=["s1", "s2", "s3"])

    record = tdata.provenance[-1]
    assert record.operation == "io.read_dbcan"
    assert record.inputs == [str(path)]
    assert record.parameters["path"] == str(path)
    assert record.parameters["level"] == "family"
    assert record.parameters["table"] == "auto"
    assert record.parameters["assay_type"] == "cazyme"
    assert record.parameters["samples"] == ["s1", "s2", "s3"]
    assert "3 sample(s) x 3 CAZy family(s)" in record.notes


def test_provenance_notes_the_wide_shape(dbcan_dir: Path) -> None:
    """Reading the matrix records that it was already pivoted."""
    tdata = read_dbcan(dbcan_dir / "dbcan_class_counts.tsv", level="class")
    assert "wide count matrix" in tdata.provenance[-1].notes
    assert tdata.provenance[-1].parameters["level"] == "class"


def test_provenance_is_serialisable(dbcan_dir: Path) -> None:
    """The record survives the JSON-friendly round trip the log promises."""
    tdata = read_dbcan(dbcan_dir / "dbcan_hits.tsv")
    payload = tdata.provenance.to_list()
    assert payload[-1]["operation"] == "io.read_dbcan"
