"""Tests for :func:`thetaverse.arg._vfdb.read_vfdb`.

The fixtures reproduce, byte for byte, the VFDB summary layout:
``vfdb_hits.tsv``, ``vfdb_category_counts.tsv``, ``vfdb_counts.tsv``,
``vfdb_category_counts_long.tsv`` and the raw ``<sample>.vfdb.m8`` DIAMOND
output. Nothing here shells out or touches the network.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.arg._vfdb import read_vfdb, read_vfdb_chunked
from thetaverse.core.exceptions import ParserError, ValidationError

# --------------------------------------------------------------------------
# fixtures mirroring the workflow's own output
# --------------------------------------------------------------------------

#: Subject titles in real VFDB format: the category is the part of the first
#: bracket after " - ", with the trailing VFC accession stripped.
_TITLE_PLC = (
    "VFG003386(gb|WP_001081735) (plc1) phospholipase C "
    "[PLC (VF0470) - Exotoxin (VFC0235)] [Bacillus cereus ATCC 14579]"
)
_TITLE_FIMA = (
    "VFG000123(gb|WP_000111222) (fimA) type 1 fimbriae major subunit "
    "[Type 1 fimbriae (VF0221) - Adherence (VFC0001)] [Escherichia coli K-12]"
)
_TITLE_ENTB = (
    "VFG000999(gb|WP_000333444) (entB) enterobactin synthase "
    "[Enterobactin (VF0228) - Nutritional/Metabolic factor (VFC0272)] [Escherichia coli K-12]"
)


@pytest.fixture
def hits_tsv(tmp_path: Path) -> Path:
    """``vfdb_hits.tsv``: sample, query_id, category — one row per query."""
    path = tmp_path / "vfdb_hits.tsv"
    path.write_text(
        "sample\tquery_id\tcategory\n"
        "s1\tq1\tExotoxin\n"
        "s1\tq2\tExotoxin\n"
        "s1\tq3\tAdherence\n"
        "s2\tq4\tAdherence\n",
        encoding="utf-8",
    )
    return path


@pytest.fixture
def counts_tsv(tmp_path: Path) -> Path:
    """The wide matrix, exactly as ``matrix_df.to_csv(sep='\\t')`` writes it."""
    path = tmp_path / "vfdb_category_counts.tsv"
    matrix = pd.DataFrame(
        [[1, 2], [1, 0]],
        index=pd.Index(["s1", "s2"], name="sample"),
        columns=pd.Index(["Adherence", "Exotoxin"], name="category"),
    )
    matrix.to_csv(path, sep="\t")
    return path


@pytest.fixture
def counts_long_tsv(tmp_path: Path) -> Path:
    """``vfdb_category_counts_long.tsv``: the melt, with zero cells dropped."""
    path = tmp_path / "vfdb_category_counts_long.tsv"
    path.write_text(
        "sample\tcategory\tcount\ns1\tAdherence\t1\ns2\tAdherence\t1\ns1\tExotoxin\t2\n",
        encoding="utf-8",
    )
    return path


def _m8_line(query: str, subject: str, pident: str, evalue: str, bits: str, title: str) -> str:
    return "\t".join([query, subject, pident, evalue, bits, title]) + "\n"


@pytest.fixture
def raw_dir(tmp_path: Path) -> Path:
    """A raw output directory: one ``<sample>.vfdb.m8`` per searched sample."""
    raw = tmp_path / "raw_vfdb"
    raw.mkdir()
    (raw / "s1.vfdb.m8").write_text(
        _m8_line("q1", "VFG003386", "88.5", "1e-40", "300.1", _TITLE_PLC)
        # A second, weaker hit for the same query: the workflow keeps only the
        # first, so q1 must count once.
        + _m8_line("q1", "VFG000123", "31.0", "1e-06", "60.2", _TITLE_FIMA)
        + _m8_line("q2", "VFG003386", "77.0", "1e-30", "250.0", _TITLE_PLC)
        + _m8_line("q3", "VFG000123", "95.0", "1e-80", "410.5", _TITLE_FIMA),
        encoding="utf-8",
    )
    (raw / "s2.vfdb.m8").write_text(
        _m8_line("q4", "VFG000123", "62.0", "1e-20", "180.0", _TITLE_FIMA)
        + _m8_line("q5", "VFG000999", "45.0", "1e-11", "120.0", _TITLE_ENTB),
        encoding="utf-8",
    )
    # Searched, nothing came back: DIAMOND still leaves an empty file behind.
    (raw / "s3.vfdb.m8").write_text("", encoding="utf-8")
    return raw


@pytest.fixture
def out_dir(tmp_path: Path, hits_tsv: Path, counts_tsv: Path, counts_long_tsv: Path) -> Path:
    """A full ``--out-dir``: every summary the workflow writes, plus ``raw_vfdb/``."""
    counts_alias = tmp_path / "vfdb_counts.tsv"
    counts_alias.write_bytes(counts_tsv.read_bytes())
    return tmp_path


# --------------------------------------------------------------------------
# the long hit table
# --------------------------------------------------------------------------


def test_reads_hits_table_into_category_matrix(hits_tsv: Path) -> None:
    tdata = read_vfdb(hits_tsv)

    assert tdata.assay_type == "vf"
    assert tdata.name == "vfdb"
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == ["Adherence", "Exotoxin"]
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0
    assert tdata.X.loc["s1", "Adherence"] == 1.0
    assert tdata.X.loc["s2", "Exotoxin"] == 0.0
    assert tdata.layers["counts"].equals(tdata.X)


def test_hits_table_with_query_features_puts_category_in_var(hits_tsv: Path) -> None:
    tdata = read_vfdb(hits_tsv, feature="query_id")

    assert list(tdata.var_names) == ["q1", "q2", "q3", "q4"]
    assert tdata.var.loc["q1", "category"] == "Exotoxin"
    assert tdata.var.loc["q4", "category"] == "Adherence"
    assert tdata.X.loc["s1", "q1"] == 1.0
    assert tdata.X.loc["s2", "q1"] == 0.0


def test_hits_table_cannot_supply_gene_features(hits_tsv: Path) -> None:
    with pytest.raises(ValidationError, match=r"raw \.m8"):
        read_vfdb(hits_tsv, feature="gene")


# --------------------------------------------------------------------------
# the wide and long count tables
# --------------------------------------------------------------------------


def test_reads_wide_count_matrix(counts_tsv: Path) -> None:
    tdata = read_vfdb(counts_tsv)

    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == ["Adherence", "Exotoxin"]
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0
    assert tdata.X.loc["s2", "Exotoxin"] == 0.0
    assert tdata.X.dtypes.unique().tolist() == [float]


def test_reads_long_count_table(counts_long_tsv: Path) -> None:
    tdata = read_vfdb(counts_long_tsv)

    assert tdata.X.loc["s1", "Exotoxin"] == 2.0
    assert tdata.X.loc["s2", "Adherence"] == 1.0
    assert tdata.X.loc["s2", "Exotoxin"] == 0.0


def test_all_three_summaries_agree(hits_tsv: Path, counts_tsv: Path, counts_long_tsv: Path) -> None:
    """The workflow writes all three from one dataset, so they must read alike."""
    from_hits = read_vfdb(hits_tsv).X
    from_wide = read_vfdb(counts_tsv).X
    from_long = read_vfdb(counts_long_tsv).X

    pd.testing.assert_frame_equal(from_hits, from_wide)
    pd.testing.assert_frame_equal(from_hits, from_long)


def test_wide_matrix_cannot_supply_query_features(counts_tsv: Path) -> None:
    with pytest.raises(ValidationError, match="wide count matrix"):
        read_vfdb(counts_tsv, feature="query_id")


def test_aggregated_long_table_cannot_supply_query_features(counts_long_tsv: Path) -> None:
    with pytest.raises(ValidationError, match="already"):
        read_vfdb(counts_long_tsv, feature="query_id")


# --------------------------------------------------------------------------
# directory resolution
# --------------------------------------------------------------------------


def test_directory_input_prefers_the_hit_table(out_dir: Path) -> None:
    tdata = read_vfdb(out_dir)

    record = tdata.provenance[-1]
    assert record.parameters["table"] == "hits"
    assert record.inputs == [str(out_dir / "vfdb_hits.tsv")]
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0


def test_directory_input_honours_a_table_override(out_dir: Path) -> None:
    tdata = read_vfdb(out_dir, table="counts")

    record = tdata.provenance[-1]
    assert record.parameters["table"] == "counts"
    assert Path(record.inputs[0]).name in {"vfdb_category_counts.tsv", "vfdb_counts.tsv"}
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0


def test_directory_input_falls_back_to_raw_m8(raw_dir: Path) -> None:
    """With only ``.m8`` files present, the raw parser takes over."""
    tdata = read_vfdb(raw_dir)

    assert tdata.provenance[-1].parameters["table"] == "raw"
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0


def test_directory_input_finds_raw_vfdb_subdirectory(tmp_path: Path, raw_dir: Path) -> None:
    """``--out-dir`` with no summaries still exposes ``raw_vfdb/``."""
    assert raw_dir.parent == tmp_path
    tdata = read_vfdb(tmp_path, table="raw")

    assert tdata.provenance[-1].parameters["table"] == "raw"
    assert sorted(tdata.obs_names) == ["s1", "s2", "s3"]


def test_requesting_a_table_the_file_is_not_is_an_error(counts_tsv: Path) -> None:
    with pytest.raises(ValidationError, match="counts"):
        read_vfdb(counts_tsv, table="hits")


# --------------------------------------------------------------------------
# raw m8 parsing
# --------------------------------------------------------------------------


def test_raw_m8_directory_reproduces_the_workflow_summary(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw")

    # s3 was searched and hit nothing; its file exists, so it is a zero row.
    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert list(tdata.var_names) == ["Adherence", "Exotoxin", "Nutritional/Metabolic factor"]
    # q1's weaker second hit is ignored, exactly as parse_hits_tsv does.
    assert tdata.X.loc["s1", "Exotoxin"] == 2.0
    assert tdata.X.loc["s1", "Adherence"] == 1.0
    assert tdata.X.loc["s2", "Adherence"] == 1.0
    assert tdata.X.loc["s2", "Nutritional/Metabolic factor"] == 1.0
    assert tdata.X.loc["s3"].sum() == 0.0


def test_raw_m8_single_file_names_its_sample_from_the_filename(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir / "s2.vfdb.m8")

    assert list(tdata.obs_names) == ["s2"]
    assert tdata.X.loc["s2", "Adherence"] == 1.0


def test_raw_m8_query_features_carry_the_full_annotation(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw", feature="query_id")

    assert tdata.var.loc["q3", "category"] == "Adherence"
    assert tdata.var.loc["q3", "vf_id"] == "VFG000123(gb|WP_000111222)"
    assert tdata.var.loc["q3", "subject_id"] == "VFG000123"
    assert tdata.var.loc["q3", "identity"] == 95.0
    assert tdata.var.loc["q3", "evalue"] == 1e-80
    assert tdata.var.loc["q3", "bitscore"] == 410.5


def test_raw_m8_can_group_by_vf_id_with_category_annotation(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw", feature="vf_id")

    assert tdata.X.loc["s1", "VFG003386(gb|WP_001081735)"] == 2.0
    assert tdata.var.loc["VFG003386(gb|WP_001081735)", "category"] == "Exotoxin"


def test_raw_m8_filters_apply_before_the_first_hit_is_chosen(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw", min_identity=80.0)

    # Only q1's 88.5% hit and q3's 95% hit clear the threshold.
    assert tdata.X.loc["s1", "Exotoxin"] == 1.0
    assert tdata.X.loc["s1", "Adherence"] == 1.0
    assert tdata.X.loc["s2"].sum() == 0.0


def test_raw_m8_evalue_filter(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw", max_evalue=1e-25)

    assert tdata.X.loc["s1", "Exotoxin"] == 2.0
    assert "Nutritional/Metabolic factor" not in tdata.var_names


def test_raw_m8_chunked_stream_preserves_query_dedup_and_annotations(raw_dir: Path) -> None:
    chunks = list(read_vfdb_chunked(raw_dir, chunksize=2))

    rows = pd.concat(chunks, ignore_index=True)
    assert [len(chunk) for chunk in chunks] == [2, 1, 2]
    assert rows["query_id"].tolist() == ["q1", "q2", "q3", "q4", "q5"]
    assert rows.loc[rows["query_id"] == "q1", "category"].iloc[0] == "Exotoxin"
    assert chunks[0].attrs["table"] == "raw"
    assert chunks[0].attrs["chunksize"] == 2


def test_raw_m8_chunked_applies_identity_filter(raw_dir: Path) -> None:
    chunks = list(read_vfdb_chunked(raw_dir, chunksize=10, min_identity=80.0))

    rows = pd.concat(chunks, ignore_index=True)
    assert rows["query_id"].tolist() == ["q1", "q3"]


def test_vfdb_chunked_rejects_count_matrix(counts_tsv: Path) -> None:
    with pytest.raises(ValidationError, match=r"expected an \.m8 file"):
        list(read_vfdb_chunked(counts_tsv))


def test_vfdb_chunked_summary_rejects_raw_only_filters(hits_tsv: Path) -> None:
    with pytest.raises(ValidationError, match=r"raw \.m8"):
        list(read_vfdb_chunked(hits_tsv, table="hits", min_identity=90.0))


def test_filters_are_rejected_for_summary_tables(hits_tsv: Path) -> None:
    with pytest.raises(ValidationError, match=r"raw \.m8"):
        read_vfdb(hits_tsv, min_identity=90.0)


def test_unparseable_vfdb_title_becomes_the_unknown_category(tmp_path: Path) -> None:
    """A subject title without brackets is category ``Unknown``, as in the workflow."""
    path = tmp_path / "s9.vfdb.m8"
    path.write_text(_m8_line("q1", "VFG1", "50.0", "1e-9", "99.0", "no_brackets_here"), "utf-8")

    tdata = read_vfdb(path)
    assert list(tdata.var_names) == ["Unknown"]


# --------------------------------------------------------------------------
# the samples= argument
# --------------------------------------------------------------------------


def test_samples_argument_adds_zero_rows_from_the_hit_table(hits_tsv: Path) -> None:
    tdata = read_vfdb(hits_tsv, samples=["s1", "s2", "s3"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert tdata.X.loc["s3"].sum() == 0.0
    assert not tdata.X.isna().to_numpy().any()


def test_samples_argument_adds_zero_rows_to_the_wide_matrix(counts_tsv: Path) -> None:
    tdata = read_vfdb(counts_tsv, samples=["s1", "s2", "s3"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert tdata.X.loc["s3"].tolist() == [0.0, 0.0]


def test_samples_argument_overrides_the_files_present(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw", samples=["s2", "s9"])

    assert list(tdata.obs_names) == ["s2", "s9"]
    assert tdata.X.loc["s9"].sum() == 0.0


# --------------------------------------------------------------------------
# failure modes
# --------------------------------------------------------------------------


def test_missing_path_raises_file_not_found(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match=r"nope\.tsv"):
        read_vfdb(tmp_path / "nope.tsv")


def test_directory_without_vfdb_output_raises_file_not_found(tmp_path: Path) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "readme.txt").write_text("not vfdb output\n", encoding="utf-8")

    with pytest.raises(FileNotFoundError) as excinfo:
        read_vfdb(empty)
    message = str(excinfo.value)
    assert str(empty) in message
    assert "vfdb_hits.tsv" in message


def test_hit_table_without_a_category_column_raises_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "vfdb_hits.tsv"
    path.write_text("sample\tquery_id\tvirulence\ns1\tq1\tExotoxin\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_vfdb(path)
    message = str(excinfo.value)
    assert str(path) in message
    assert "category" in message
    assert "virulence" in message  # the columns that were actually there


def test_header_only_hit_table_raises_parser_error(tmp_path: Path) -> None:
    """The workflow writes a bare header when nothing was found anywhere."""
    path = tmp_path / "vfdb_hits.tsv"
    path.write_text("sample\tquery_id\tcategory\n", encoding="utf-8")

    with pytest.raises(ParserError, match="no rows"):
        read_vfdb(path)


def test_truncated_m8_raises_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "s1.vfdb.m8"
    path.write_text("q1\tVFG1\t88.5\n" + "q2\tVFG2\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_vfdb(path)
    message = str(excinfo.value)
    assert str(path) in message
    assert "stitle" in message


def test_over_filtered_m8_reports_the_thresholds(raw_dir: Path) -> None:
    with pytest.raises(ParserError, match=r"identity >= 99\.9"):
        read_vfdb(raw_dir, table="raw", min_identity=99.9)


def test_wide_matrix_with_no_numeric_columns_raises_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "vfdb_counts.tsv"
    path.write_text("sample\tAdherence\ns1\tyes\ns2\tno\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_vfdb(path)
    assert str(path) in str(excinfo.value)
    assert "count matrix" in str(excinfo.value)


def test_duplicate_samples_in_the_wide_matrix_raise_parser_error(tmp_path: Path) -> None:
    path = tmp_path / "vfdb_counts.tsv"
    path.write_text("sample\tAdherence\ns1\t1\ns1\t2\n", encoding="utf-8")

    with pytest.raises(ParserError, match="repeat"):
        read_vfdb(path)


def test_unknown_feature_choice_is_rejected(hits_tsv: Path) -> None:
    with pytest.raises(ValidationError, match="feature must be"):
        read_vfdb(hits_tsv, feature="banana")  # type: ignore[arg-type]


# --------------------------------------------------------------------------
# provenance
# --------------------------------------------------------------------------


def test_provenance_records_the_source_and_shape(hits_tsv: Path) -> None:
    tdata = read_vfdb(hits_tsv, samples=["s1", "s2", "s3"])

    record = tdata.provenance[-1]
    assert record.operation == "io.read_vfdb"
    assert record.inputs == [str(hits_tsv)]
    assert record.parameters["path"] == str(hits_tsv)
    assert record.parameters["assay_type"] == "vf"
    assert record.parameters["feature"] == "category"
    assert record.parameters["samples"] == ["s1", "s2", "s3"]
    assert record.notes is not None
    assert "3 sample(s) x 2 category(s)" in record.notes


def test_provenance_lists_every_raw_file(raw_dir: Path) -> None:
    tdata = read_vfdb(raw_dir, table="raw")

    record = tdata.provenance[-1]
    assert [Path(p).name for p in record.inputs] == [
        "s1.vfdb.m8",
        "s2.vfdb.m8",
        "s3.vfdb.m8",
    ]
    assert record.notes is not None
    assert "3 file(s)" in record.notes


def test_custom_name_and_assay_type_are_honoured(hits_tsv: Path) -> None:
    # Use a free-form type that is not an ontology alias of ``vf`` (``virulence``
    # normalises to ``vf``). Unknown types are kept as-is with a warning.
    tdata = read_vfdb(hits_tsv, name="cohort-vf", assay_type="custom_vf_profile")

    assert tdata.name == "cohort-vf"
    assert tdata.assay_type == "custom_vf_profile"
    assert tdata.provenance[-1].parameters["assay_type"] == "custom_vf_profile"


def test_matches_the_legacy_header_parser(raw_dir: Path) -> None:
    """The local copy of the VFDB header parser must not drift from the original."""
    legacy = pytest.importorskip("thetaverse.pl.vfdb")
    from thetaverse.arg._vfdb import _parse_vfdb_header

    for title in (_TITLE_PLC, _TITLE_FIMA, _TITLE_ENTB, "no_brackets_here", ""):
        assert _parse_vfdb_header(title) == legacy.parse_vfdb_header(title)
