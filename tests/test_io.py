"""Tests for :mod:`thetaverse.io._tables` and :mod:`thetaverse.io._serialize`."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal, assert_series_equal

import thetaverse.io._serialize as serialize_module
from thetaverse.core import MuThetaData, SparseThetaData, ThetaData
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.io import (
    MTDATA_SUFFIX,
    TDATA_SUFFIX,
    load_mtdata,
    load_tdata,
    migrate_mtdata,
    migrate_tdata,
    read_abundance_table,
    read_abundance_table_chunked,
    read_feature_metadata,
    read_sample_metadata,
    save_mtdata,
    save_tdata,
    tdata_to_frame,
    write_table,
)

# --------------------------------------------------------------------------
# fixtures / helpers
# --------------------------------------------------------------------------


@pytest.fixture
def samples_as_rows_csv(tmp_path: Path) -> Path:
    """A 2x2 comma-separated table laid out with samples down the side."""
    path = tmp_path / "counts.csv"
    path.write_text("sample,f1,f2\ns1,1,2\ns2,3,4\n", encoding="utf-8")
    return path


@pytest.fixture
def features_as_rows_tsv(tmp_path: Path) -> Path:
    """A tab-separated table with taxonomic lineages down the side."""
    path = tmp_path / "taxa.tsv"
    path.write_text(
        "taxon\ts1\ts2\nd__Bacteria;p__Firmicutes\t5\t7\nd__Bacteria;p__Bacteroidota\t1\t0\n",
        encoding="utf-8",
    )
    return path


def _demo_tdata() -> ThetaData:
    """A small tdata carrying every aligned field plus rich ``uns`` entries."""
    X = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["s1", "s2"], columns=["f1", "f2"])
    tdata = ThetaData(
        X,
        obs=pd.DataFrame({"group": ["case", "ctrl"]}, index=["s1", "s2"]),
        var=pd.DataFrame({"phylum": ["Firmicutes", "Bacteroidota"]}, index=["f1", "f2"]),
        assay_type="taxonomy",
        name="demo",
    )
    tdata.layers["relative"] = X / 10.0
    tdata.obsm["pcoa"] = pd.DataFrame(
        [[0.1, 0.2], [0.3, 0.4]], index=["s1", "s2"], columns=["PC1", "PC2"]
    )
    tdata.obsp["braycurtis"] = pd.DataFrame(
        [[0.0, 0.5], [0.5, 0.0]], index=["s1", "s2"], columns=["s1", "s2"]
    )
    tdata.uns["da"] = pd.DataFrame(
        {"lfc": [1.5, -2.0], "n": [10, 20], "tag": ["up", "down"]}, index=["f1", "f2"]
    )
    tdata.uns["pvals"] = pd.Series([0.01, 0.9], index=["f1", "f2"], name="pval")
    tdata.uns["threshold"] = 0.05
    tdata.uns["nested"] = {"method": "wilcoxon", "sizes": [1, 2, 3]}
    tdata.record("test.setup", alpha=1)
    return tdata


# --------------------------------------------------------------------------
# read_abundance_table: explicit orientation
# --------------------------------------------------------------------------


def test_read_samples_are_rows_keeps_layout_verbatim(samples_as_rows_csv: Path) -> None:
    """samples_are_rows reads the file without transposing it."""
    tdata = read_abundance_table(samples_as_rows_csv, orientation="samples_are_rows")

    assert tdata.shape == (2, 2)
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == ["f1", "f2"]
    assert tdata.X.loc["s1", "f2"] == 2
    assert tdata.X.loc["s2", "f1"] == 3


def test_read_abundance_table_can_enter_native_sparse_core(samples_as_rows_csv: Path) -> None:
    """The file reader exposes the CSR storage choice explicitly."""
    dense = read_abundance_table(samples_as_rows_csv, orientation="samples_are_rows")
    sparse_data = read_abundance_table(
        samples_as_rows_csv, orientation="samples_are_rows", sparse=True
    )

    assert isinstance(sparse_data, SparseThetaData)
    assert sparse_data.is_sparse
    assert sparse_data.provenance[0].parameters["storage"] == "csr"
    assert sparse_data.obs_names.equals(dense.obs_names)
    assert sparse_data.var_names.equals(dense.var_names)
    pd.testing.assert_frame_equal(sparse_data.get_matrix(), dense.X, check_dtype=False)


def test_chunked_abundance_reader_matches_sparse_reader_and_lifts_sample_columns(
    tmp_path: Path,
) -> None:
    """Chunked ingestion assembles CSR rows without retaining the full pandas table."""
    path = tmp_path / "chunked.tsv"
    path.write_text(
        "sample\tgroup\tf1\tf2\tf3\n"
        "s1\tA\t1\t0\t2\n"
        "s2\tB\t0\t3\t0\n"
        "s3\tA\t4\t0\t0\n"
        "s4\tB\t0\t0\t5\n",
        encoding="utf-8",
    )
    chunked = read_abundance_table_chunked(path, chunksize=2)
    regular = read_abundance_table(path, orientation="samples_are_rows", sparse=True)

    assert isinstance(chunked, SparseThetaData)
    assert chunked.provenance[0].operation == "io.read_abundance_table_chunked"
    assert chunked.obs["group"].tolist() == ["A", "B", "A", "B"]
    assert chunked.var_names.tolist() == regular.var_names.tolist()
    pd.testing.assert_frame_equal(chunked.get_matrix(), regular.get_matrix())


def test_chunked_abundance_reader_rejects_invalid_chunk_size(tmp_path: Path) -> None:
    path = tmp_path / "counts.tsv"
    path.write_text("sample\tf1\ns1\t1\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="chunksize"):
        read_abundance_table_chunked(path, chunksize=0)
    with pytest.raises(ValidationError, match="chunksize"):
        read_abundance_table_chunked(path, chunksize="2")  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="samples_are_rows"):
        read_abundance_table_chunked(path, orientation="features_are_rows")  # type: ignore[arg-type]


def test_read_features_are_rows_transposes(features_as_rows_tsv: Path) -> None:
    """features_are_rows flips the table so samples end up as rows."""
    tdata = read_abundance_table(features_as_rows_tsv, orientation="features_are_rows")

    assert tdata.shape == (2, 2)
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == [
        "d__Bacteria;p__Firmicutes",
        "d__Bacteria;p__Bacteroidota",
    ]
    # Value at (feature=Firmicutes, sample=s2) was 7 in the file.
    assert tdata.X.loc["s2", "d__Bacteria;p__Firmicutes"] == 7
    assert tdata.X.loc["s2", "d__Bacteria;p__Bacteroidota"] == 0


def test_explicit_orientation_overrides_the_heuristic(features_as_rows_tsv: Path) -> None:
    """An explicit orientation is obeyed even when it contradicts the labels."""
    tdata = read_abundance_table(features_as_rows_tsv, orientation="samples_are_rows")

    # Forced the wrong way round: lineages are now the *samples*.
    assert list(tdata.obs_names) == [
        "d__Bacteria;p__Firmicutes",
        "d__Bacteria;p__Bacteroidota",
    ]
    assert list(tdata.var_names) == ["s1", "s2"]


# --------------------------------------------------------------------------
# read_abundance_table: auto-detection heuristic
# --------------------------------------------------------------------------


def test_auto_detects_lineage_index_as_features_are_rows(
    features_as_rows_tsv: Path,
) -> None:
    """A 'd__Bacteria;p__X' style index is detected as features-as-rows."""
    tdata = read_abundance_table(features_as_rows_tsv, assay_type="taxonomy")

    assert list(tdata.obs_names) == ["s1", "s2"]
    assert list(tdata.var_names) == [
        "d__Bacteria;p__Firmicutes",
        "d__Bacteria;p__Bacteroidota",
    ]
    assert tdata.X.loc["s1", "d__Bacteria;p__Firmicutes"] == 5
    # The decision is recorded in provenance.
    assert tdata.provenance[0].parameters["orientation"] == "features_are_rows"


@pytest.mark.parametrize(
    "index_label",
    ["k__Bacteria", "d__Bacteria;p__X", "g__Escherichia", "s__coli", "a|b"],
)
def test_taxonomic_markers_in_index_trigger_transpose(tmp_path: Path, index_label: str) -> None:
    """Any taxonomy-ish marker in the index forces features-as-rows."""
    path = tmp_path / "t.csv"
    path.write_text(f"taxon,s1,s2\n{index_label},5,7\nplainname,1,0\n", encoding="utf-8")

    tdata = read_abundance_table(path)

    assert list(tdata.obs_names) == ["s1", "s2"]
    assert index_label in list(tdata.var_names)


def test_auto_detects_lineage_columns_as_samples_are_rows(tmp_path: Path) -> None:
    """Lineages in the *columns* mean the table is already samples-as-rows."""
    path = tmp_path / "wide.csv"
    path.write_text(
        "sample,d__Bacteria;p__Firmicutes,d__Bacteria;p__Bacteroidota\ns1,5,1\ns2,7,0\n",
        encoding="utf-8",
    )

    tdata = read_abundance_table(path)

    assert list(tdata.obs_names) == ["s1", "s2"]
    assert tdata.X.loc["s2", "d__Bacteria;p__Firmicutes"] == 7


@pytest.mark.parametrize(
    ("n_rows", "n_cols", "expect_transposed"),
    [(4, 2, True), (2, 4, False)],
)
def test_auto_falls_back_on_shape_when_no_markers(
    tmp_path: Path, n_rows: int, n_cols: int, expect_transposed: bool
) -> None:
    """Without taxonomy markers, more rows than columns means features-as-rows."""
    columns = [f"c{i}" for i in range(n_cols)]
    frame = pd.DataFrame(
        [[i * 10 + j for j in range(n_cols)] for i in range(n_rows)],
        index=[f"r{i}" for i in range(n_rows)],
        columns=columns,
    )
    path = tmp_path / "plain.csv"
    frame.to_csv(path, index_label="id")

    tdata = read_abundance_table(path)

    if expect_transposed:
        assert list(tdata.obs_names) == columns
        assert tdata.shape == (n_cols, n_rows)
    else:
        assert list(tdata.obs_names) == [f"r{i}" for i in range(n_rows)]
        assert tdata.shape == (n_rows, n_cols)


# --------------------------------------------------------------------------
# separator inference
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("filename", "separator"),
    [("t.csv", ","), ("t.tsv", "\t"), ("t.tab", "\t"), ("t.txt", "\t")],
)
def test_separator_inferred_from_extension(tmp_path: Path, filename: str, separator: str) -> None:
    """.csv is read comma-separated; .tsv/.tab/.txt tab-separated."""
    path = tmp_path / filename
    rows = ["sample", "f1", "f2"], ["s1", "1", "2"], ["s2", "3", "4"]
    path.write_text("\n".join(separator.join(r) for r in rows) + "\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows")

    assert tdata.shape == (2, 2)
    assert list(tdata.var_names) == ["f1", "f2"]


def test_wrong_separator_is_not_silently_tolerated(tmp_path: Path) -> None:
    """A comma table named .tsv fails loudly instead of yielding a 1-column tdata.

    Split on tabs the file has a single field per line, which index_col=0
    consumes as the index, leaving no columns at all.
    """
    path = tmp_path / "mislabelled.tsv"
    path.write_text("sample,f1,f2\ns1,1,2\ns2,3,4\n", encoding="utf-8")

    with pytest.raises(ParserError, match="the table is empty"):
        read_abundance_table(path, orientation="samples_are_rows")


def test_explicit_sep_overrides_the_extension(tmp_path: Path) -> None:
    """An explicit sep beats whatever the extension implies."""
    path = tmp_path / "mislabelled.tsv"
    path.write_text("sample,f1,f2\ns1,1,2\ns2,3,4\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows", sep=",")

    assert tdata.shape == (2, 2)
    assert tdata.X.loc["s2", "f2"] == 4


def test_separator_inferred_past_compression_suffix(tmp_path: Path) -> None:
    """.csv.gz looks past the .gz to pick the comma separator."""
    path = tmp_path / "counts.csv.gz"
    pd.DataFrame([[1, 2], [3, 4]], index=["s1", "s2"], columns=["f1", "f2"]).to_csv(
        path, index_label="sample", compression="gzip"
    )

    tdata = read_abundance_table(path, orientation="samples_are_rows")

    assert tdata.shape == (2, 2)
    assert tdata.X.loc["s1", "f1"] == 1


# --------------------------------------------------------------------------
# non-numeric columns
# --------------------------------------------------------------------------


def test_non_numeric_column_is_moved_out_of_x_rather_than_raising(
    tmp_path: Path,
) -> None:
    """A string column is dropped from X and named in obs instead of erroring.

    In a samples-as-rows table the column is indexed by sample, so it is
    sample metadata. The features-as-rows case, where the same column is
    indexed by feature and lands in var, is covered by the next test.
    """
    path = tmp_path / "annot.csv"
    path.write_text("sample,f1,f2,lineage\ns1,1,2,case\ns2,3,4,ctrl\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows")

    # X holds only the numeric features.
    assert list(tdata.var_names) == ["f1", "f2"]
    assert tdata.X.loc["s2", "f1"] == 3
    # The discarded column is recorded as a sample-metadata field.
    assert "lineage" in tdata.obs.columns
    assert "lineage" not in tdata.var.columns


def test_lineage_column_of_a_features_as_rows_table_becomes_feature_metadata(
    tmp_path: Path,
) -> None:
    """A lineage column must land in var, not become a phantom zero-filled sample."""
    path = tmp_path / "annot.csv"
    path.write_text(
        "feature,s1,s2,lineage\n"
        "f1,1,3,d__Bacteria;p__Firmicutes\n"
        "f2,2,4,d__Bacteria;p__Bacteroidota\n",
        encoding="utf-8",
    )

    tdata = read_abundance_table(path, orientation="features_are_rows")

    # The annotation must not be mistaken for a third sample.
    assert list(tdata.obs_names) == ["s1", "s2"]
    # ...and must be preserved as feature metadata.
    assert tdata.var.loc["f1", "lineage"] == "d__Bacteria;p__Firmicutes"
    assert tdata.var["lineage"].notna().all()


def test_non_numeric_column_values_survive_the_move(tmp_path: Path) -> None:
    """Values moved out of X keep their contents, rather than blanking to NaN."""
    path = tmp_path / "annot.csv"
    path.write_text("sample,f1,f2,lineage\ns1,1,2,case\ns2,3,4,ctrl\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows")

    assert tdata.obs["lineage"].tolist() == ["case", "ctrl"]


def test_supplied_sample_metadata_wins_over_a_stray_annotation_column(
    tmp_path: Path,
) -> None:
    """An explicit sample_metadata column beats a same-named column in the table."""
    path = tmp_path / "annot.csv"
    path.write_text("sample,f1,f2,group\ns1,1,2,case\ns2,3,4,ctrl\n", encoding="utf-8")
    supplied = pd.DataFrame(
        {"group": ["AUTHORITATIVE1", "AUTHORITATIVE2"], "site": ["gut", "oral"]},
        index=["s1", "s2"],
    )

    tdata = read_abundance_table(path, orientation="samples_are_rows", sample_metadata=supplied)

    assert tdata.obs["group"].tolist() == ["AUTHORITATIVE1", "AUTHORITATIVE2"]
    assert tdata.obs["site"].tolist() == ["gut", "oral"]
    # The stray column must not be duplicated alongside the supplied one.
    assert list(tdata.obs.columns).count("group") == 1


def test_supplied_feature_metadata_is_merged_with_a_lineage_column(
    tmp_path: Path,
) -> None:
    """A features-as-rows lineage column joins, not replaces, supplied var columns."""
    path = tmp_path / "annot.csv"
    path.write_text("feature,s1,s2,lineage\nf1,1,3,d__A;p__X\nf2,2,4,d__A;p__Y\n", encoding="utf-8")
    supplied = pd.DataFrame({"pathway": ["glycolysis", "tca"]}, index=["f1", "f2"])

    tdata = read_abundance_table(path, orientation="features_are_rows", feature_metadata=supplied)

    assert set(tdata.var.columns) == {"pathway", "lineage"}
    assert tdata.var.loc["f2", "pathway"] == "tca"
    assert tdata.var.loc["f2", "lineage"] == "d__A;p__Y"


def test_all_columns_non_numeric_raises_parser_error(tmp_path: Path) -> None:
    """A table with nothing numeric in it is a ParserError, not an empty tdata."""
    path = tmp_path / "strings.csv"
    path.write_text("sample,a,b\ns1,x,y\ns2,z,w\n", encoding="utf-8")

    with pytest.raises(ParserError, match="no numeric columns were found"):
        read_abundance_table(path, orientation="samples_are_rows")


# --------------------------------------------------------------------------
# fill_missing
# --------------------------------------------------------------------------


def test_fill_missing_defaults_to_none(tmp_path: Path) -> None:
    """A blank cell remains missing instead of becoming an observed zero."""
    path = tmp_path / "gappy.csv"
    path.write_text("sample,f1,f2\ns1,1,\ns2,3,4\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows")

    assert pd.isna(tdata.X.loc["s1", "f2"])
    assert tdata.uns["reader_contract"]["fill_missing"] is None
    assert tdata.uns["reader_contract"]["missing_values"] == 1
    assert tdata.uns["reader_contract"]["missing_filled"] == 0


@pytest.mark.parametrize("fill", [0.0, -1.0, 99.5])
def test_fill_missing_uses_the_given_value(tmp_path: Path, fill: float) -> None:
    """fill_missing substitutes exactly the value supplied."""
    path = tmp_path / "gappy.csv"
    path.write_text("sample,f1,f2\ns1,1,\ns2,3,4\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows", fill_missing=fill)

    assert tdata.X.loc["s1", "f2"] == fill
    # Present values are untouched.
    assert tdata.X.loc["s2", "f2"] == 4.0
    assert tdata.uns["reader_contract"]["fill_missing"] == fill
    assert tdata.uns["reader_contract"]["missing_values"] == 1
    assert tdata.uns["reader_contract"]["missing_filled"] == 1
    assert tdata.provenance[0].parameters["missing_filled"] == 1


def test_fill_missing_none_leaves_nan(tmp_path: Path) -> None:
    """fill_missing=None keeps the gap as NaN."""
    path = tmp_path / "gappy.csv"
    path.write_text("sample,f1,f2\ns1,1,\ns2,3,4\n", encoding="utf-8")

    tdata = read_abundance_table(path, orientation="samples_are_rows", fill_missing=None)

    assert pd.isna(tdata.X.loc["s1", "f2"])
    assert int(tdata.X.isna().sum().sum()) == 1


def test_chunked_reader_preserves_missing_by_default_and_records_explicit_fill(
    tmp_path: Path,
) -> None:
    path = tmp_path / "gappy.tsv"
    path.write_text("sample\tf1\tf2\ns1\t1\t\ns2\t3\t4\n", encoding="utf-8")

    preserved = read_abundance_table_chunked(path, chunksize=1)
    filled = read_abundance_table_chunked(path, chunksize=1, fill_missing=0.0)

    assert pd.isna(preserved.get_matrix().loc["s1", "f2"])
    assert preserved.uns["reader_contract"]["missing_values"] == 1
    assert preserved.uns["reader_contract"]["missing_filled"] == 0
    assert filled.get_matrix().loc["s1", "f2"] == 0.0
    assert filled.uns["reader_contract"]["missing_filled"] == 1
    assert filled.provenance[0].parameters["missing_filled"] == 1


# --------------------------------------------------------------------------
# read_abundance_table: error paths
# --------------------------------------------------------------------------


def test_empty_file_raises_parser_error(tmp_path: Path) -> None:
    """A zero-byte file is reported as unparseable, not as an empty tdata."""
    path = tmp_path / "empty.tsv"
    path.write_text("", encoding="utf-8")

    with pytest.raises(ParserError, match="pandas could not read it"):
        read_abundance_table(path)


def test_header_only_file_raises_parser_error(tmp_path: Path) -> None:
    """A header with no data rows raises ParserError naming the empty table."""
    path = tmp_path / "header.tsv"
    path.write_text("sample\tf1\tf2\n", encoding="utf-8")

    with pytest.raises(ParserError, match="the table is empty"):
        read_abundance_table(path)


def test_missing_file_raises_file_not_found(tmp_path: Path) -> None:
    """A nonexistent path raises FileNotFoundError before any parsing."""
    with pytest.raises(FileNotFoundError, match="Abundance table not found"):
        read_abundance_table(tmp_path / "nope.tsv")


def test_parser_error_carries_path_and_reason(tmp_path: Path) -> None:
    """ParserError exposes the offending path and the reason separately."""
    path = tmp_path / "strings.csv"
    path.write_text("sample,a\ns1,x\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_abundance_table(path, orientation="samples_are_rows")

    assert excinfo.value.path == str(path)
    assert excinfo.value.reason == "no numeric columns were found"


# --------------------------------------------------------------------------
# read_abundance_table: metadata attachment and provenance
# --------------------------------------------------------------------------


def test_sample_metadata_frame_is_aligned_onto_samples(
    samples_as_rows_csv: Path,
) -> None:
    """A passed-in obs frame is reindexed onto the ThetaData's samples."""
    metadata = pd.DataFrame({"site": ["gut", "oral"]}, index=["s2", "s1"])

    tdata = read_abundance_table(
        samples_as_rows_csv, orientation="samples_are_rows", sample_metadata=metadata
    )

    assert list(tdata.obs.index) == ["s1", "s2"]
    assert tdata.obs.loc["s1", "site"] == "oral"
    assert tdata.obs.loc["s2", "site"] == "gut"


def test_name_defaults_to_the_file_stem(samples_as_rows_csv: Path) -> None:
    """An unnamed tdata takes its label from the filename stem."""
    tdata = read_abundance_table(samples_as_rows_csv, orientation="samples_are_rows")
    assert tdata.name == "counts"

    named = read_abundance_table(samples_as_rows_csv, orientation="samples_are_rows", name="custom")
    assert named.name == "custom"


def test_comment_lines_are_skipped(tmp_path: Path) -> None:
    """A comment character strips banner lines from tabular reports."""
    path = tmp_path / "reference.tsv"
    path.write_text(
        "# Constructed from biom file\nsample\tf1\tf2\ns1\t1\t2\ns2\t3\t4\n",
        encoding="utf-8",
    )

    tdata = read_abundance_table(path, orientation="samples_are_rows", comment="#")

    assert tdata.shape == (2, 2)
    assert list(tdata.var_names) == ["f1", "f2"]


def test_read_records_provenance(samples_as_rows_csv: Path) -> None:
    """Reading records one provenance step naming the file and layout."""
    tdata = read_abundance_table(
        samples_as_rows_csv, orientation="samples_are_rows", assay_type="taxonomy"
    )

    assert tdata.provenance.operations() == ["io.read_abundance_table"]
    record = tdata.provenance[0]
    assert record.parameters["orientation"] == "samples_are_rows"
    assert record.parameters["assay_type"] == "taxonomy"
    assert record.inputs == [str(samples_as_rows_csv)]
    assert record.notes == "2 sample(s) x 2 feature(s)"


# --------------------------------------------------------------------------
# read_sample_metadata / read_feature_metadata
# --------------------------------------------------------------------------


def test_read_sample_metadata_indexes_by_sample_name(tmp_path: Path) -> None:
    """The first column becomes a string index."""
    path = tmp_path / "meta.tsv"
    path.write_text("sample\tgroup\tage\n1\tcase\t30\n2\tctrl\t40\n", encoding="utf-8")

    metadata = read_sample_metadata(path)

    # Numeric-looking sample names are coerced to str so they match X's index.
    assert list(metadata.index) == ["1", "2"]
    assert metadata.loc["1", "group"] == "case"
    assert metadata.loc["2", "age"] == 40


def test_read_sample_metadata_rejects_duplicate_sample_names(tmp_path: Path) -> None:
    """Repeated sample names are a ValidationError naming the offenders."""
    path = tmp_path / "dup.tsv"
    path.write_text("sample\tgroup\ns1\ta\ns1\tb\ns2\tc\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="Duplicate sample names in"):
        read_sample_metadata(path)


def test_read_feature_metadata_rejects_duplicate_feature_names(tmp_path: Path) -> None:
    """The feature reader applies the same uniqueness rule."""
    path = tmp_path / "dup.csv"
    path.write_text("feature,phylum\nf1,A\nf1,B\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="Duplicate feature names in"):
        read_feature_metadata(path)


def test_read_sample_metadata_accepts_unique_names(tmp_path: Path) -> None:
    """A table with unique names round-trips without complaint."""
    path = tmp_path / "ok.csv"
    path.write_text("sample,group\ns1,a\ns2,b\n", encoding="utf-8")

    metadata = read_sample_metadata(path)

    assert list(metadata.index) == ["s1", "s2"]
    assert not metadata.index.has_duplicates


# --------------------------------------------------------------------------
# tdata_to_frame
# --------------------------------------------------------------------------


def test_tdata_to_frame_samples_as_rows() -> None:
    """The default orientation returns X unchanged."""
    tdata = _demo_tdata()

    frame = tdata_to_frame(tdata)

    assert list(frame.index) == ["s1", "s2"]
    assert list(frame.columns) == ["f1", "f2"]
    assert frame.loc["s2", "f1"] == 3.0


def test_tdata_to_frame_features_as_rows_transposes() -> None:
    """features_are_rows returns the transpose of X."""
    tdata = _demo_tdata()

    frame = tdata_to_frame(tdata, orientation="features_are_rows")

    assert list(frame.index) == ["f1", "f2"]
    assert list(frame.columns) == ["s1", "s2"]
    # X[s2, f1] == 3.0 must appear at [f1, s2].
    assert frame.loc["f1", "s2"] == 3.0


def test_tdata_to_frame_with_metadata_prepends_obs() -> None:
    """with_metadata puts obs columns in front of the samples-as-rows matrix."""
    tdata = _demo_tdata()

    frame = tdata_to_frame(tdata, with_metadata=True)

    assert list(frame.columns) == ["group", "f1", "f2"]
    assert frame.loc["s1", "group"] == "case"
    assert frame.loc["s1", "f2"] == 2.0


def test_tdata_to_frame_with_metadata_prepends_var_when_transposed() -> None:
    """In features-as-rows the var columns are joined onto the feature rows."""
    tdata = _demo_tdata()

    frame = tdata_to_frame(tdata, orientation="features_are_rows", with_metadata=True)

    assert list(frame.columns) == ["phylum", "s1", "s2"]
    assert frame.loc["f2", "phylum"] == "Bacteroidota"
    assert frame.loc["f2", "s1"] == 2.0


def test_tdata_to_frame_with_metadata_is_a_noop_when_annotations_are_empty() -> None:
    """A ThetaData with no obs/var yields the bare matrix even with with_metadata."""
    bare = ThetaData(pd.DataFrame([[1.0, 2.0]], index=["s1"], columns=["f1", "f2"]))

    assert list(tdata_to_frame(bare, with_metadata=True).columns) == ["f1", "f2"]
    assert list(
        tdata_to_frame(bare, orientation="features_are_rows", with_metadata=True).columns
    ) == ["s1"]


def test_tdata_to_frame_exports_a_layer() -> None:
    """layer= exports that layer's values rather than X."""
    tdata = _demo_tdata()

    frame = tdata_to_frame(tdata, layer="relative")

    assert frame.loc["s2", "f1"] == pytest.approx(0.3)
    assert frame.loc["s1", "f2"] == pytest.approx(0.2)


def test_tdata_to_frame_unknown_layer_raises_keyerror() -> None:
    """An unknown layer name lists the layers that do exist."""
    tdata = _demo_tdata()

    with pytest.raises(KeyError, match="No layer 'missing'"):
        tdata_to_frame(tdata, layer="missing")


# --------------------------------------------------------------------------
# write_table
# --------------------------------------------------------------------------


def test_write_table_round_trip_creates_parent_directories(tmp_path: Path) -> None:
    """write_table makes missing parents and picks the separator by extension."""
    frame = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["s1", "s2"], columns=["f1", "f2"])
    destination = tmp_path / "deep" / "nested" / "out.csv"

    written = write_table(frame, destination)

    assert written == destination
    assert destination.is_file()
    assert destination.read_text(encoding="utf-8").splitlines()[0].count(",") == 2
    reloaded = pd.read_csv(destination, index_col=0)
    # The default float_format renders 1.0 as "1", so dtypes need not survive.
    assert_frame_equal(reloaded, frame, check_names=False, check_dtype=False)
    assert list(reloaded.index) == ["s1", "s2"]


def test_write_table_default_float_format_truncates_to_six_significant_digits(
    tmp_path: Path,
) -> None:
    """The default float_format of '%.6g' rounds values on the way out."""
    frame = pd.DataFrame([[1.0 / 3.0]], index=["s1"], columns=["f1"])
    destination = tmp_path / "out.tsv"

    write_table(frame, destination)

    assert destination.read_text(encoding="utf-8").splitlines()[1] == "s1\t0.333333"


def test_write_table_float_format_none_keeps_full_precision(tmp_path: Path) -> None:
    """float_format=None writes the full repr, so a float round trip is exact."""
    frame = pd.DataFrame([[1.0 / 3.0]], index=["s1"], columns=["f1"])
    destination = tmp_path / "out.tsv"

    write_table(frame, destination, float_format=None)

    reloaded = pd.read_csv(destination, sep="\t", index_col=0)
    assert reloaded.loc["s1", "f1"] == 1.0 / 3.0


def test_write_table_uses_tab_for_tsv_and_can_drop_the_index(tmp_path: Path) -> None:
    """The .tsv extension selects tabs, and index=False omits the row labels."""
    frame = pd.DataFrame([[1, 2]], index=["s1"], columns=["f1", "f2"])
    destination = tmp_path / "out.tsv"

    write_table(frame, destination, index=False)

    lines = destination.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "f1\tf2"
    assert lines[1] == "1\t2"


# --------------------------------------------------------------------------
# save_tdata / load_tdata
# --------------------------------------------------------------------------


def test_save_tdata_appends_the_suffix(tmp_path: Path) -> None:
    """A destination without .tvtdata gains it."""
    destination = save_tdata(_demo_tdata(), tmp_path / "myassay")

    assert destination.name == "myassay" + TDATA_SUFFIX
    assert destination.is_dir()
    assert (destination / "manifest.json").is_file()
    assert (destination / "X.tsv").is_file()


def test_save_tdata_round_trip_preserves_matrix_and_annotations(tmp_path: Path) -> None:
    """X, obs, var, assay_type and name survive a save/load cycle."""
    original = _demo_tdata()

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))

    assert_frame_equal(loaded.X, original.X, check_names=False)
    assert list(loaded.obs["group"]) == ["case", "ctrl"]
    assert list(loaded.var["phylum"]) == ["Firmicutes", "Bacteroidota"]
    assert loaded.assay_type == "taxonomy"
    assert loaded.name == "demo"
    assert loaded.shape == (2, 2)


def test_save_tdata_round_trip_preserves_layers_obsm_obsp(tmp_path: Path) -> None:
    """Every aligned mapping comes back keyed and valued as it went in."""
    original = _demo_tdata()

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))

    assert set(loaded.layers) == {"relative"}
    assert set(loaded.obsm) == {"pcoa"}
    assert set(loaded.obsp) == {"braycurtis"}
    assert_frame_equal(loaded.layers["relative"], original.layers["relative"], check_names=False)
    assert list(loaded.obsm["pcoa"].columns) == ["PC1", "PC2"]
    assert loaded.obsm["pcoa"].loc["s2", "PC2"] == pytest.approx(0.4)
    # obsp stays square and symmetric over the sample names.
    assert list(loaded.obsp["braycurtis"].columns) == ["s1", "s2"]
    assert loaded.obsp["braycurtis"].loc["s1", "s2"] == pytest.approx(0.5)


def test_save_tdata_round_trip_preserves_provenance(tmp_path: Path) -> None:
    """The provenance log reloads with its operations and parameters intact."""
    original = _demo_tdata()

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))

    assert loaded.provenance.operations() == ["test.setup"]
    assert loaded.provenance[0].parameters == {"alpha": 1}
    assert loaded.provenance[0].timestamp == original.provenance[0].timestamp


def test_uns_dataframe_round_trips_as_a_dataframe(tmp_path: Path) -> None:
    """A DataFrame in uns returns as a DataFrame with the same values and dtypes."""
    original = _demo_tdata()
    expected = original.uns["da"]

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))
    restored = loaded.uns["da"]

    assert isinstance(restored, pd.DataFrame), f"got {type(restored).__name__}"
    assert_frame_equal(restored, expected)
    # Spelled out, because a naive JSON round trip loses all three of these.
    assert list(restored.index) == ["f1", "f2"]
    assert restored.loc["f1", "lfc"] == pytest.approx(1.5)
    assert restored.loc["f2", "tag"] == "down"
    assert pd.api.types.is_float_dtype(restored["lfc"])
    assert pd.api.types.is_integer_dtype(restored["n"])
    assert not pd.api.types.is_numeric_dtype(restored["tag"])


def test_uns_multiindex_dataframe_round_trips_as_a_multiindex(tmp_path: Path) -> None:
    """Feature/term result tables keep their level identity in native storage."""
    original = _demo_tdata()
    index = pd.MultiIndex.from_tuples([("f1", "time"), ("f2", "time")], names=["feature", "term"])
    original.uns["screen"] = pd.DataFrame(
        {"estimate": [1.0, -1.0], "status": ["ok", "ok"]}, index=index
    )

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))
    restored = loaded.uns["screen"]

    assert isinstance(restored.index, pd.MultiIndex)
    assert restored.index.names == ["feature", "term"]
    assert_frame_equal(restored, original.uns["screen"])


def test_uns_series_round_trips_as_a_series(tmp_path: Path) -> None:
    """A Series in uns returns as a Series, keeping its name, index and dtype."""
    original = _demo_tdata()
    expected = original.uns["pvals"]

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))
    restored = loaded.uns["pvals"]

    assert isinstance(restored, pd.Series), f"got {type(restored).__name__}"
    assert_series_equal(restored, expected)
    assert restored.name == "pval"
    assert restored.loc["f1"] == pytest.approx(0.01)
    assert pd.api.types.is_float_dtype(restored)


def test_uns_plain_values_round_trip(tmp_path: Path) -> None:
    """Scalars and nested containers in uns survive unchanged."""
    original = _demo_tdata()

    loaded = load_tdata(save_tdata(original, tmp_path / "a"))

    assert loaded.uns["threshold"] == pytest.approx(0.05)
    assert loaded.uns["nested"] == {"method": "wilcoxon", "sizes": [1, 2, 3]}


def test_uns_dataframe_is_not_stored_as_a_bare_dict(tmp_path: Path) -> None:
    """The on-disk manifest tags frames so loading can rebuild them."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")

    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))

    assert manifest["uns"]["da"]["__thetaverse_frame__"] is True
    assert manifest["uns"]["da"]["columns"] == ["lfc", "n", "tag"]
    assert manifest["uns"]["pvals"]["__thetaverse_series__"] is True


def test_save_tdata_manifest_contains_payload_integrity_index(tmp_path: Path) -> None:
    """Every persisted table is covered by a portable SHA-256 entry."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))

    integrity = manifest["integrity"]
    assert integrity["algorithm"] == "sha256"
    assert set(integrity["files"]) == {
        "X.tsv",
        "obs.tsv",
        "var.tsv",
        "layers/relative.tsv",
        "obsm/pcoa.tsv",
        "obsp/braycurtis.tsv",
    }
    assert integrity["files"]["X.tsv"]["bytes"] == (destination / "X.tsv").stat().st_size
    assert len(integrity["files"]["X.tsv"]["sha256"]) == 64


def test_load_tdata_rejects_a_tampered_payload_before_parsing(tmp_path: Path) -> None:
    """Changing one value is detected even when the table shape is unchanged."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    payload = destination / "X.tsv"
    payload.write_text(payload.read_text(encoding="utf-8").replace("1.0", "9.0"), encoding="utf-8")

    with pytest.raises(ParserError, match=r"integrity mismatch for X\.tsv"):
        load_tdata(destination)


def test_load_tdata_rejects_a_missing_integrity_payload(tmp_path: Path) -> None:
    """Deleting a declared table fails before a partial object can be used."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    (destination / "obs.tsv").unlink()

    with pytest.raises(ParserError, match=r"integrity file is missing: obs\.tsv"):
        load_tdata(destination)


def test_load_tdata_keeps_legacy_manifests_readable_without_integrity(
    tmp_path: Path,
) -> None:
    """Pre-checksum v1 saves remain available for explicit migration."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest.pop("integrity")
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    payload = destination / "X.tsv"
    payload.write_text(payload.read_text(encoding="utf-8").replace("1.0", "9.0"), encoding="utf-8")

    loaded = load_tdata(destination)
    assert loaded.X.loc["s1", "f1"] == 9.0


def test_migrate_tdata_rewrites_a_legacy_manifest_with_integrity(tmp_path: Path) -> None:
    """A migration creates a suffixed, integrity-checked copy."""
    original = _demo_tdata()
    source = save_tdata(original, tmp_path / "legacy")
    manifest_path = source / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest.pop("integrity")
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    migrated = migrate_tdata(source, tmp_path / "migrated")

    assert migrated.name == "migrated" + TDATA_SUFFIX
    migrated_manifest = json.loads((migrated / "manifest.json").read_text(encoding="utf-8"))
    assert migrated_manifest["integrity"]["algorithm"] == "sha256"
    loaded = load_tdata(migrated)
    assert_frame_equal(loaded.X, original.X, check_names=False)
    assert_frame_equal(loaded.obs, original.obs, check_names=False)
    assert_frame_equal(loaded.var, original.var, check_names=False)
    assert loaded.provenance.to_list() == original.provenance.to_list()


def test_migrate_tdata_requires_explicit_overwrite_for_in_place_upgrade(
    tmp_path: Path,
) -> None:
    """In-place migration never silently clobbers a source save."""
    source = save_tdata(_demo_tdata(), tmp_path / "legacy")
    with pytest.raises(FileExistsError, match="migrate in place"):
        migrate_tdata(source)
    migrated = migrate_tdata(source, overwrite=True)
    assert migrated == source
    assert "integrity" in json.loads((source / "manifest.json").read_text(encoding="utf-8"))


def test_load_tdata_rejects_unsafe_integrity_paths(tmp_path: Path) -> None:
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["integrity"]["files"]["../outside.tsv"] = {
        "bytes": 0,
        "sha256": "0" * 64,
    }
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match="unsafe integrity path"):
        load_tdata(destination)


def test_save_tdata_without_overwrite_raises_file_exists(tmp_path: Path) -> None:
    """Saving twice to the same path refuses to clobber the first copy."""
    tdata = _demo_tdata()
    save_tdata(tdata, tmp_path / "a")

    with pytest.raises(FileExistsError, match="pass overwrite=True"):
        save_tdata(tdata, tmp_path / "a")


def test_save_tdata_overwrite_replaces_the_directory(tmp_path: Path) -> None:
    """overwrite=True replaces the old save rather than merging into it."""
    save_tdata(_demo_tdata(), tmp_path / "a")
    stale = tmp_path / ("a" + TDATA_SUFFIX) / "stale.tsv"
    stale.write_text("junk\n", encoding="utf-8")

    smaller = ThetaData(pd.DataFrame([[9.0]], index=["s1"], columns=["f1"]), name="smaller")
    destination = save_tdata(smaller, tmp_path / "a", overwrite=True)

    assert not stale.exists()
    assert load_tdata(destination).shape == (1, 1)
    assert load_tdata(destination).name == "smaller"


def test_load_tdata_without_manifest_raises_parser_error(tmp_path: Path) -> None:
    """A directory with no manifest.json is not a ThetaVerse tdata."""
    plain = tmp_path / "not_an_assay"
    plain.mkdir()
    (plain / "X.tsv").write_text("sample\tf1\ns1\t1\n", encoding="utf-8")

    with pytest.raises(ParserError, match=r"no manifest\.json"):
        load_tdata(plain)


def test_load_tdata_from_a_missing_directory_raises_file_not_found(
    tmp_path: Path,
) -> None:
    """Pointing load_tdata at nothing raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError, match="Not a saved tdata directory"):
        load_tdata(tmp_path / "absent")


def test_load_tdata_rejects_a_newer_format_version(tmp_path: Path) -> None:
    """A save from a future ThetaVerse is refused with an upgrade hint."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["format_version"] = 99
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match="format version 99"):
        load_tdata(destination)


def test_saved_assay_keys_with_awkward_characters_are_slugged(tmp_path: Path) -> None:
    """A layer name with path separators is stored under a safe stem but keyed back."""
    tdata = ThetaData(pd.DataFrame([[1.0, 2.0]], index=["s1"], columns=["f1", "f2"]))
    tdata.layers["clr/normalised counts"] = pd.DataFrame(
        [[0.5, 0.25]], index=["s1"], columns=["f1", "f2"]
    )

    loaded = load_tdata(save_tdata(tdata, tmp_path / "a"))

    assert set(loaded.layers) == {"clr/normalised counts"}
    assert loaded.layers["clr/normalised counts"].loc["s1", "f2"] == pytest.approx(0.25)


def test_colliding_layer_slugs_round_trip_without_overwriting(tmp_path: Path) -> None:
    """Distinct keys that sanitise alike retain distinct files and values."""
    tdata = _demo_tdata()
    tdata.layers["normalised/counts"] = tdata.X * 2
    tdata.layers["normalised?counts"] = tdata.X * 3

    destination = save_tdata(tdata, tmp_path / "a")
    loaded = load_tdata(destination)
    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))

    assert len(manifest["layers"]) == 3
    assert len(set(manifest["layers"])) == 3
    assert_frame_equal(loaded.layers["normalised/counts"], tdata.X * 2, check_names=False)
    assert_frame_equal(loaded.layers["normalised?counts"], tdata.X * 3, check_names=False)


def test_load_tdata_rejects_a_wrong_format_marker(tmp_path: Path) -> None:
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["format"] = "thetaverse-mtdata"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match="expected format 'thetaverse-tdata'"):
        load_tdata(destination)


def test_load_tdata_rejects_a_non_mapping_frame_index(tmp_path: Path) -> None:
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["layers"] = []
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match="manifest field 'layers' must be an object"):
        load_tdata(destination)


def test_load_tdata_rejects_manifest_path_traversal(tmp_path: Path) -> None:
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["layers"] = {"../../outside": "stolen"}
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match=r"unsafe .* path component"):
        load_tdata(destination)


def test_load_tdata_rejects_a_missing_manifest_frame(tmp_path: Path) -> None:
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    (destination / "layers" / "relative.tsv").unlink()

    with pytest.raises(
        ParserError,
        match=r"(integrity file is missing: layers/relative\.tsv|requires missing layers)",
    ):
        load_tdata(destination)


def test_failed_overwrite_keeps_the_previous_tdata(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed staged write cannot destroy the last complete save."""
    destination = save_tdata(_demo_tdata(), tmp_path / "a")
    replacement = ThetaData(
        pd.DataFrame([[99.0]], index=["new"], columns=["feature"]), name="replacement"
    )

    def fail_write(_frame: pd.DataFrame, _path: Path) -> None:
        raise OSError("simulated disk failure")

    monkeypatch.setattr(serialize_module, "_write_frame", fail_write)
    with pytest.raises(OSError, match="simulated disk failure"):
        save_tdata(replacement, destination, overwrite=True)

    monkeypatch.undo()
    loaded = load_tdata(destination)
    assert loaded.name == "demo"
    assert loaded.shape == (2, 2)
    assert not list(tmp_path.glob(".a.tvtdata.tmp-*"))


# --------------------------------------------------------------------------
# save_mtdata / load_mtdata
# --------------------------------------------------------------------------


def _demo_mtdata(tmp_path: Path) -> MuThetaData:
    """A project with one tdata, a sample table and one artifact."""
    mtdata = MuThetaData(name="study")
    mtdata.add_tdata("taxonomy", _demo_tdata())
    mtdata.sample_metadata = pd.DataFrame(
        {"site": ["gut", "oral"], "depth": [10, 20]}, index=["s1", "s2"]
    )
    mtdata.add_artifact(
        "contigs",
        tmp_path / "assembly" / "contigs.fa",
        kind="contigs",
        tool="spades",
        n50=1234,
    )
    mtdata.uns["note"] = "pilot run"
    return mtdata


def test_save_mtdata_appends_the_suffix_and_nests_assays(tmp_path: Path) -> None:
    """A project directory holds one nested .tvtdata per tdata."""
    destination = save_mtdata(_demo_mtdata(tmp_path), tmp_path / "study")

    assert destination.name == "study" + MTDATA_SUFFIX
    assert (destination / "manifest.json").is_file()
    assert (destination / "sample_metadata.tsv").is_file()
    nested = list((destination / "assays").iterdir())
    assert len(nested) == 1
    assert (nested[0] / "manifest.json").is_file()


def test_save_mtdata_does_not_copy_artifact_payloads(tmp_path: Path) -> None:
    """Artifacts are recorded by path only, so saving never duplicates tool output."""
    mtdata = _demo_mtdata(tmp_path)
    payload = tmp_path / "assembly" / "contigs.fa"
    payload.parent.mkdir(parents=True, exist_ok=True)
    payload.write_text(">contig1\nACGT\n", encoding="utf-8")

    destination = save_mtdata(mtdata, tmp_path / "study")

    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["artifacts"]["contigs"]["path"] == str(payload)
    assert not list(destination.rglob("contigs.fa"))


def test_save_mtdata_integrity_covers_nested_assay_payloads(tmp_path: Path) -> None:
    """The project index covers nested assay files, not only its own TSV."""
    destination = save_mtdata(_demo_mtdata(tmp_path), tmp_path / "study")
    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))
    files = manifest["integrity"]["files"]

    assert "sample_metadata.tsv" in files
    assert "assays/taxonomy.tvtdata/X.tsv" in files

    payload = destination / "assays" / "taxonomy.tvtdata" / "X.tsv"
    payload.write_text(payload.read_text(encoding="utf-8").replace("1.0", "9.0"), encoding="utf-8")
    with pytest.raises(
        ParserError, match=r"integrity mismatch for assays/taxonomy\.tvtdata/X\.tsv"
    ):
        load_mtdata(destination)


def test_migrate_mtdata_rewrites_project_and_nested_assay_manifests(tmp_path: Path) -> None:
    """Project migration upgrades both the outer and nested integrity indexes."""
    source = save_mtdata(_demo_mtdata(tmp_path), tmp_path / "legacy")
    outer_manifest_path = source / "manifest.json"
    outer_manifest = json.loads(outer_manifest_path.read_text(encoding="utf-8"))
    outer_manifest.pop("integrity")
    outer_manifest_path.write_text(json.dumps(outer_manifest), encoding="utf-8")
    inner_manifest_path = source / "assays" / "taxonomy.tvtdata" / "manifest.json"
    inner_manifest = json.loads(inner_manifest_path.read_text(encoding="utf-8"))
    inner_manifest.pop("integrity")
    inner_manifest_path.write_text(json.dumps(inner_manifest), encoding="utf-8")

    migrated = migrate_mtdata(source, tmp_path / "migrated")

    assert migrated.name == "migrated" + MTDATA_SUFFIX
    outer = json.loads((migrated / "manifest.json").read_text(encoding="utf-8"))
    inner = json.loads(
        (migrated / "assays" / "taxonomy.tvtdata" / "manifest.json").read_text(encoding="utf-8")
    )
    assert outer["integrity"]["algorithm"] == "sha256"
    assert inner["integrity"]["algorithm"] == "sha256"
    assert load_mtdata(migrated).tdata_names == ["taxonomy"]


def test_save_mtdata_without_overwrite_raises_file_exists(tmp_path: Path) -> None:
    """An existing project directory is not clobbered by default."""
    mtdata = _demo_mtdata(tmp_path)
    save_mtdata(mtdata, tmp_path / "study")

    with pytest.raises(FileExistsError, match="pass overwrite=True"):
        save_mtdata(mtdata, tmp_path / "study")


def test_load_mtdata_without_manifest_raises_parser_error(tmp_path: Path) -> None:
    """A directory with no manifest.json is not a ThetaVerse mtdata."""
    plain = tmp_path / "not_a_project"
    (plain / "assays").mkdir(parents=True)

    with pytest.raises(ParserError, match=r"no manifest\.json"):
        load_mtdata(plain)


def test_load_mtdata_from_a_missing_directory_raises_file_not_found(
    tmp_path: Path,
) -> None:
    """Pointing load_mtdata at nothing raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError, match="Not a saved project directory"):
        load_mtdata(tmp_path / "absent")


def test_save_mtdata_load_mtdata_round_trip(tmp_path: Path) -> None:
    """A saved project reloads with its assays, sample table and artifacts."""
    original = _demo_mtdata(tmp_path)

    loaded = load_mtdata(save_mtdata(original, tmp_path / "study"))

    assert loaded.name == "study"
    assert loaded.tdata_names == ["taxonomy"]
    assert_frame_equal(loaded["taxonomy"].X, original["taxonomy"].X, check_names=False)
    assert loaded["taxonomy"].assay_type == "taxonomy"
    # uns tables inside a nested tdata survive too.
    assert isinstance(loaded["taxonomy"].uns["da"], pd.DataFrame)

    assert list(loaded.sample_metadata.index) == ["s1", "s2"]
    assert loaded.sample_metadata.loc["s2", "site"] == "oral"
    assert loaded.sample_metadata.loc["s1", "depth"] == 10

    artifact = loaded.get_artifact("contigs")
    assert artifact.kind == "contigs"
    assert artifact.tool == "spades"
    assert artifact.metadata == {"n50": 1234}
    assert artifact.path == tmp_path / "assembly" / "contigs.fa"

    assert loaded.uns["note"] == "pilot run"
    assert "core.add_tdata" in loaded.provenance.operations()


def test_save_mtdata_load_mtdata_preserves_project_tables(tmp_path: Path) -> None:
    """Non-assay MAG tables round-trip through the project manifest exactly."""
    original = MuThetaData(name="post-mag")
    original.add_table(
        "ani",
        pd.DataFrame(
            {
                "query": ["MAG1", "MAG2"],
                "reference": ["MAG2", "MAG1"],
                "ani": [99.2, 98.1],
                "matches": [100, 80],
                "fragments": [110, 90],
            }
        ),
    )
    original.add_table(
        "mag_quality",
        pd.DataFrame(
            {
                "genome": ["MAG1"],
                "completeness": [92.0],
                "contamination": [1.5],
                "genome_size": [1_200_000],
            }
        ),
    )

    loaded = load_mtdata(save_mtdata(original, tmp_path / "post-mag"))

    assert loaded.tdata_names == []
    assert loaded.table_names == ["ani", "mag_quality"]
    for name in original.table_names:
        assert_frame_equal(
            loaded.get_table(name).reset_index(drop=True),
            original.get_table(name).reset_index(drop=True),
            check_dtype=False,
        )


def test_colliding_assay_slugs_round_trip_without_overwriting(tmp_path: Path) -> None:
    first = ThetaData(pd.DataFrame([[1.0]], index=["s1"], columns=["f1"]))
    second = ThetaData(pd.DataFrame([[2.0]], index=["s1"], columns=["f2"]))
    original = MuThetaData(assays={"profile/a": first, "profile?a": second})

    destination = save_mtdata(original, tmp_path / "study")
    loaded = load_mtdata(destination)
    manifest = json.loads((destination / "manifest.json").read_text(encoding="utf-8"))

    assert len(manifest["assays"]) == 2
    assert loaded.tdata_names == ["profile/a", "profile?a"]
    assert loaded["profile/a"].X.iloc[0, 0] == 1.0
    assert loaded["profile?a"].X.iloc[0, 0] == 2.0


def test_load_mtdata_rejects_a_non_mapping_artifact_registry(tmp_path: Path) -> None:
    destination = save_mtdata(MuThetaData(), tmp_path / "study")
    manifest_path = destination / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["artifacts"] = []
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ParserError, match="manifest field 'artifacts' must be an object"):
        load_mtdata(destination)


def test_load_mtdata_restores_artifacts_that_do_not_exist_on_disk(
    tmp_path: Path,
) -> None:
    """A missing artifact path reloads fine and reports itself as absent."""
    loaded = load_mtdata(save_mtdata(_demo_mtdata(tmp_path), tmp_path / "study"))

    artifact = loaded.get_artifact("contigs")
    assert artifact.exists() is False
    assert artifact.size_bytes() is None


def test_load_mtdata_also_accepts_a_bare_slug_assay_directory(
    tmp_path: Path,
) -> None:
    """A nested tdata dir without the .tvtdata suffix still loads.

    save_mtdata writes ``assays/<slug>.tvtdata``; load_mtdata falls back to a
    bare ``assays/<slug>``, so projects written by older versions keep loading.
    """
    original = _demo_mtdata(tmp_path)
    destination = save_mtdata(original, tmp_path / "study")

    written = destination / "assays" / ("taxonomy" + TDATA_SUFFIX)
    assert written.is_dir(), "save_mtdata no longer appends the ThetaData suffix"
    written.rename(destination / "assays" / "taxonomy")

    loaded = load_mtdata(destination)

    assert loaded.tdata_names == ["taxonomy"]
    assert_frame_equal(loaded["taxonomy"].X, original["taxonomy"].X, check_names=False)
    assert isinstance(loaded["taxonomy"].uns["da"], pd.DataFrame)
    assert loaded.sample_metadata.loc["s2", "site"] == "oral"
    assert loaded.get_artifact("contigs").metadata == {"n50": 1234}
    assert loaded.uns["note"] == "pilot run"


def test_load_mtdata_without_sample_metadata_file(tmp_path: Path) -> None:
    """A project saved with an empty sample table reloads with an empty one."""
    mtdata = MuThetaData(name="bare")
    destination = save_mtdata(mtdata, tmp_path / "bare")

    assert not (destination / "sample_metadata.tsv").exists()

    loaded = load_mtdata(destination)

    assert loaded.sample_metadata.empty
    assert loaded.tdata_names == []
    assert loaded.name == "bare"
