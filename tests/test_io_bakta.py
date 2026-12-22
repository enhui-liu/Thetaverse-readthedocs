"""Tests for :func:`thetaverse.mag._bakta.read_bakta`.

The fixtures below reproduce the merged Bakta summary layout: a
``<results>/merged/bakta_merged.tsv`` with lowercased, underscore-joined Bakta
feature columns plus ``feature_length`` and ``bin``, and a sibling
``<results>/merged/bakta_feature_metrics.tsv`` with one row per bin. Nothing
here runs Bakta, touches the network, or writes outside ``tmp_path``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.mag._bakta import read_bakta, read_bakta_chunked

# -- fixtures -----------------------------------------------------------------

#: One row per annotated feature, as the workflow writes it. Bin "bin.1" is a
#: chromosome-plus-plasmid genome, "bin.2" a smaller one with no rRNA.
MERGED_ROWS: list[dict[str, object]] = [
    {
        "sequence_id": "contig_1",
        "type": "cds",
        "start": 1,
        "stop": 900,
        "strand": "+",
        "locus_tag": "BIN1_00001",
        "gene": "dnaA",
        "product": "chromosomal replication initiator protein DnaA",
        "dbxrefs": "SO:0001217",
        "feature_length": 900,
        "bin": "bin.1",
    },
    {
        "sequence_id": "contig_1",
        "type": "cds",
        "start": 1000,
        "stop": 1600,
        "strand": "+",
        "locus_tag": "BIN1_00002",
        "gene": "dnaN",
        "product": "DNA polymerase III subunit beta",
        "dbxrefs": "SO:0001217",
        "feature_length": 601,
        "bin": "bin.1",
    },
    {
        "sequence_id": "contig_1",
        "type": "trna",
        "start": 2000,
        "stop": 2075,
        "strand": "-",
        "locus_tag": "BIN1_00003",
        "gene": "",
        "product": "tRNA-Ala(tgc)",
        "dbxrefs": "SO:0000253",
        "feature_length": 76,
        "bin": "bin.1",
    },
    {
        "sequence_id": "contig_2",
        "type": "rrna",
        "start": 10,
        "stop": 1550,
        "strand": "+",
        "locus_tag": "BIN1_00004",
        "gene": "rrs",
        "product": "16S ribosomal RNA",
        "dbxrefs": "SO:0001000",
        "feature_length": 1541,
        "bin": "bin.1",
    },
    {
        "sequence_id": "contig_9",
        "type": "cds",
        "start": 5,
        "stop": 704,
        "strand": "+",
        "locus_tag": "BIN2_00001",
        "gene": "recA",
        "product": "recombinase RecA",
        "dbxrefs": "SO:0001217",
        "feature_length": 700,
        "bin": "bin.2",
    },
    {
        "sequence_id": "contig_9",
        "type": "trna",
        "start": 900,
        "stop": 975,
        "strand": "+",
        "locus_tag": "BIN2_00002",
        "gene": "",
        "product": "tRNA-Gly(gcc)",
        "dbxrefs": "SO:0000253",
        "feature_length": 76,
        "bin": "bin.2",
    },
]

#: One row per bin, columns exactly as ``analyze_bakta_outputs`` emits them.
METRICS_ROWS: list[dict[str, object]] = [
    {
        "bin": "bin.1",
        "total_feature_length": 3118,
        "genome_length": 4000,
        "feature_length_fraction": 0.7795,
        "coding_density": 0.7795,
        "estimated_genome_size_bp": 4000,
        "gc_content": 42.5,
    },
    {
        "bin": "bin.2",
        "total_feature_length": 776,
        "genome_length": 1200,
        "feature_length_fraction": 0.6467,
        "coding_density": 0.6467,
        "estimated_genome_size_bp": 1200,
        "gc_content": 38.25,
    },
]


def _write_tsv(path: Path, rows: list[dict[str, object]]) -> Path:
    """Write ``rows`` the way the workflow does: tab-separated, no index."""
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture
def results_dir(tmp_path: Path) -> Path:
    """A complete ``<results>`` tree with both merged tables."""
    merged_dir = tmp_path / "bakta_out_results" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    _write_tsv(merged_dir / "bakta_feature_metrics.tsv", METRICS_ROWS)
    return merged_dir.parent


@pytest.fixture
def merged_only_dir(tmp_path: Path) -> Path:
    """A merged directory holding the feature table but no metrics table."""
    merged_dir = tmp_path / "counts_only" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    return merged_dir


# -- the counts matrix --------------------------------------------------------


def test_counts_bins_by_feature_type(merged_only_dir: Path) -> None:
    """Rows are bins, columns are Bakta feature types, values are feature counts."""
    tdata = read_bakta(merged_only_dir / "bakta_merged.tsv")

    assert sorted(tdata.obs_names) == ["bin.1", "bin.2"]
    assert sorted(tdata.var_names) == ["cds", "rrna", "trna"]
    assert tdata.X.loc["bin.1", "cds"] == 2.0
    assert tdata.X.loc["bin.1", "trna"] == 1.0
    assert tdata.X.loc["bin.1", "rrna"] == 1.0
    assert tdata.X.loc["bin.2", "cds"] == 1.0
    # bin.2 has no rRNA: a searched-and-absent type is zero, never missing.
    assert tdata.X.loc["bin.2", "rrna"] == 0.0
    assert not tdata.X.isna().any().any()


def test_chunked_bakta_streams_feature_rows(merged_only_dir: Path) -> None:
    chunks = list(read_bakta_chunked(merged_only_dir, chunksize=2))

    assert [len(chunk) for chunk in chunks] == [2, 2, 2]
    rows = pd.concat(chunks, ignore_index=True)
    assert {"bin", "feature", "count", "sequence_id", "gene"} <= set(rows.columns)
    assert rows.groupby(["bin", "feature"])["count"].sum().to_dict() == {
        ("bin.1", "cds"): 2.0,
        ("bin.1", "rrna"): 1.0,
        ("bin.1", "trna"): 1.0,
        ("bin.2", "cds"): 1.0,
        ("bin.2", "trna"): 1.0,
    }
    assert chunks[0].attrs["chunksize"] == 2


def test_chunked_bakta_rejects_invalid_chunk_size(merged_only_dir: Path) -> None:
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_bakta_chunked(merged_only_dir, chunksize=0))


def test_defaults_and_counts_layer(merged_only_dir: Path) -> None:
    """assay_type is "gene", the name falls back to the file stem, counts are kept."""
    tdata = read_bakta(merged_only_dir)

    assert tdata.assay_type == "gene"
    assert tdata.name == "bakta_merged"
    assert "counts" in tdata.layers
    pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)
    tdata.validate()


def test_assay_type_and_name_are_overridable(merged_only_dir: Path) -> None:
    """Both labels can be set by the caller."""
    tdata = read_bakta(merged_only_dir, assay_type="feature", name="bakta-run-7")

    assert tdata.assay_type == "feature"
    assert tdata.name == "bakta-run-7"


# -- directory resolution -----------------------------------------------------


def test_directory_input_resolves_merged_dir(merged_only_dir: Path) -> None:
    """Handing over the ``merged`` directory finds ``bakta_merged.tsv`` inside it."""
    from_dir = read_bakta(merged_only_dir)
    from_file = read_bakta(merged_only_dir / "bakta_merged.tsv")

    pd.testing.assert_frame_equal(from_dir.X, from_file.X)


def test_directory_input_resolves_results_root(results_dir: Path) -> None:
    """The results root works too: the table lives one level down in ``merged/``."""
    tdata = read_bakta(results_dir)

    assert tdata.shape == (2, 3)
    assert "gc_content" in tdata.obs.columns


# -- the samples= argument ----------------------------------------------------


def test_samples_adds_all_zero_row_for_searched_but_empty_bin(
    merged_only_dir: Path,
) -> None:
    """A bin that was annotated but yielded nothing is an all-zero row, not absent."""
    tdata = read_bakta(merged_only_dir, samples=["bin.1", "bin.2", "bin.3"])

    assert list(tdata.obs_names) == ["bin.1", "bin.2", "bin.3"]
    assert tdata.X.loc["bin.3"].tolist() == [0.0, 0.0, 0.0]
    assert not tdata.X.isna().any().any()


def test_samples_selects_and_orders_bins(merged_only_dir: Path) -> None:
    """``samples`` also restricts and orders the rows."""
    tdata = read_bakta(merged_only_dir, samples=["bin.2"])

    assert list(tdata.obs_names) == ["bin.2"]
    assert tdata.X.loc["bin.2", "cds"] == 1.0


# -- var annotation -----------------------------------------------------------


def test_var_columns_attach_when_constant_within_a_feature_type(
    tmp_path: Path,
) -> None:
    """A column constant within a feature type lands in ``var``."""
    rows = [dict(row) for row in MERGED_ROWS]
    classes = {"cds": "coding", "trna": "non-coding", "rrna": "non-coding"}
    for row in rows:
        row["feature_class"] = classes[str(row["type"])]
    merged = _write_tsv(tmp_path / "merged" / "bakta_merged.tsv", rows)

    tdata = read_bakta(merged)

    assert "feature_class" in tdata.var.columns
    assert tdata.var.loc["cds", "feature_class"] == "coding"
    assert tdata.var.loc["trna", "feature_class"] == "non-coding"


def test_varying_columns_are_not_attached_to_var(merged_only_dir: Path) -> None:
    """``product`` differs between two CDS rows, so it must not be attached."""
    tdata = read_bakta(merged_only_dir, var_columns=["product", "dbxrefs"])

    assert "product" not in tdata.var.columns
    # db_xrefs is constant within each type, so it does come across.
    assert tdata.var.loc["cds", "dbxrefs"] == "SO:0001217"


# -- the metrics table as obs -------------------------------------------------


def test_metrics_attach_as_per_bin_obs(results_dir: Path) -> None:
    """Every genome-level covariate lands on ``obs``, aligned to the matrix rows."""
    tdata = read_bakta(results_dir)

    expected = [
        "total_feature_length",
        "genome_length",
        "feature_length_fraction",
        "coding_density",
        "estimated_genome_size_bp",
        "gc_content",
    ]
    assert list(tdata.obs.columns) == expected
    assert tdata.obs.index.equals(tdata.obs_names)
    assert tdata.obs.loc["bin.1", "gc_content"] == pytest.approx(42.5)
    assert tdata.obs.loc["bin.2", "genome_length"] == pytest.approx(1200)
    assert pd.api.types.is_numeric_dtype(tdata.obs["coding_density"])


def test_metrics_false_skips_the_lookup(results_dir: Path) -> None:
    """``metrics=False`` builds the counts alone even though the file is there."""
    tdata = read_bakta(results_dir, metrics=False)

    assert tdata.obs.empty or list(tdata.obs.columns) == []
    assert tdata.shape == (2, 3)


def test_missing_metrics_file_is_tolerated(merged_only_dir: Path) -> None:
    """An absent sibling metrics table does not stop the counts from loading."""
    tdata = read_bakta(merged_only_dir)

    assert tdata.shape == (2, 3)
    assert list(tdata.obs.columns) == []


def test_explicit_metrics_path(tmp_path: Path, merged_only_dir: Path) -> None:
    """A metrics file kept somewhere else can be pointed at directly."""
    elsewhere = _write_tsv(tmp_path / "side" / "bakta_feature_metrics.tsv", METRICS_ROWS)

    tdata = read_bakta(merged_only_dir, metrics=elsewhere)

    assert tdata.obs.loc["bin.1", "total_feature_length"] == pytest.approx(3118)


def test_explicit_metrics_path_that_is_missing_raises(
    tmp_path: Path, merged_only_dir: Path
) -> None:
    """Naming a metrics file is a promise: a missing one is an error, not a shrug."""
    absent = tmp_path / "nowhere" / "bakta_feature_metrics.tsv"

    with pytest.raises(FileNotFoundError) as excinfo:
        read_bakta(merged_only_dir, metrics=absent)

    assert "bakta_feature_metrics.tsv" in str(excinfo.value)


def test_metrics_bin_missing_from_counts_is_dropped(tmp_path: Path) -> None:
    """Metrics rows for bins with no features are dropped; obs still lines up."""
    merged_dir = tmp_path / "res" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    _write_tsv(
        merged_dir / "bakta_feature_metrics.tsv",
        [*METRICS_ROWS, {**METRICS_ROWS[0], "bin": "bin.99"}],
    )

    tdata = read_bakta(merged_dir)

    assert list(tdata.obs_names) == ["bin.1", "bin.2"]
    assert tdata.obs.index.equals(tdata.obs_names)


def test_bin_without_metrics_row_gets_missing_values(tmp_path: Path) -> None:
    """A counted bin absent from the metrics table gets NaN, not a shifted row."""
    merged_dir = tmp_path / "res" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    _write_tsv(merged_dir / "bakta_feature_metrics.tsv", METRICS_ROWS[:1])

    tdata = read_bakta(merged_dir)

    assert tdata.obs.loc["bin.1", "gc_content"] == pytest.approx(42.5)
    assert pd.isna(tdata.obs.loc["bin.2", "gc_content"])


def test_duplicate_bin_in_metrics_raises_parser_error(tmp_path: Path) -> None:
    """The metrics table is one row per bin; a repeat is a malformed file."""
    merged_dir = tmp_path / "res" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    _write_tsv(merged_dir / "bakta_feature_metrics.tsv", [*METRICS_ROWS, METRICS_ROWS[0]])

    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged_dir)

    message = str(excinfo.value)
    assert "bakta_feature_metrics.tsv" in message
    assert "bin.1" in message


def test_metrics_without_expected_columns_raises_parser_error(tmp_path: Path) -> None:
    """A metrics file with a bin column but no metrics is not usable."""
    merged_dir = tmp_path / "res" / "merged"
    _write_tsv(merged_dir / "bakta_merged.tsv", MERGED_ROWS)
    _write_tsv(
        merged_dir / "bakta_feature_metrics.tsv",
        [{"bin": "bin.1", "comment": "n/a"}, {"bin": "bin.2", "comment": "n/a"}],
    )

    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged_dir)

    message = str(excinfo.value)
    assert "bakta_feature_metrics.tsv" in message
    assert "total_feature_length" in message


# -- column overrides ---------------------------------------------------------


def test_explicit_type_and_bin_columns(tmp_path: Path) -> None:
    """A caller can name the columns when the defaults would guess wrong."""
    rows = [
        {"genome": "g1", "ftype": "CDS", "kind": "cds"},
        {"genome": "g1", "ftype": "tRNA", "kind": "trna"},
        {"genome": "g2", "ftype": "CDS", "kind": "cds"},
    ]
    merged = _write_tsv(tmp_path / "merged" / "bakta_merged.tsv", rows)

    tdata = read_bakta(merged, bin_column="genome", type_column="kind")

    assert sorted(tdata.obs_names) == ["g1", "g2"]
    assert sorted(tdata.var_names) == ["cds", "trna"]


def test_unknown_explicit_column_raises_parser_error(merged_only_dir: Path) -> None:
    """Naming a column that is not there names the file and lists what is."""
    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged_only_dir, type_column="nope")

    message = str(excinfo.value)
    assert "bakta_merged.tsv" in message
    assert "nope" in message
    assert "locus_tag" in message


# -- failure modes ------------------------------------------------------------


def test_missing_file_raises_file_not_found(tmp_path: Path) -> None:
    """A path that does not exist at all is a FileNotFoundError."""
    with pytest.raises(FileNotFoundError) as excinfo:
        read_bakta(tmp_path / "does_not_exist.tsv")

    assert "does_not_exist.tsv" in str(excinfo.value)


def test_empty_directory_raises_file_not_found(tmp_path: Path) -> None:
    """A directory with no Bakta output names the patterns that were tried."""
    empty = tmp_path / "empty"
    empty.mkdir()

    with pytest.raises(FileNotFoundError) as excinfo:
        read_bakta(empty)

    message = str(excinfo.value)
    assert str(empty) in message
    assert "bakta_merged.tsv" in message


def test_merged_without_type_column_raises_parser_error(tmp_path: Path) -> None:
    """No feature-type column means no feature axis; say so, naming the file."""
    rows = [
        {"bin": "bin.1", "locus_tag": "BIN1_00001", "product": "hypothetical protein"},
        {"bin": "bin.2", "locus_tag": "BIN2_00001", "product": "hypothetical protein"},
    ]
    merged = _write_tsv(tmp_path / "merged" / "bakta_merged.tsv", rows)

    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged)

    message = str(excinfo.value)
    assert "bakta_merged.tsv" in message
    assert "feature type" in message
    assert "locus_tag" in message


def test_header_only_merged_table_raises_parser_error(tmp_path: Path) -> None:
    """A table with a header and no rows is malformed, not an empty tdata."""
    merged = tmp_path / "merged" / "bakta_merged.tsv"
    merged.parent.mkdir(parents=True)
    merged.write_text("sequence_id\ttype\tstart\tstop\tbin\n", encoding="utf-8")

    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged)

    message = str(excinfo.value)
    assert "bakta_merged.tsv" in message
    assert "no rows" in message


def test_ragged_merged_table_raises_parser_error(tmp_path: Path) -> None:
    """A truncated write mid-run surfaces as ParserError, not a bare pandas error."""
    merged = tmp_path / "merged" / "bakta_merged.tsv"
    merged.parent.mkdir(parents=True)
    merged.write_text(
        "sequence_id\ttype\tbin\ncontig_1\tcds\tbin.1\ncontig_1\tcds\tbin.1\textra\tfields\there\n",
        encoding="utf-8",
    )

    with pytest.raises(ParserError) as excinfo:
        read_bakta(merged)

    assert "bakta_merged.tsv" in str(excinfo.value)


# -- provenance ---------------------------------------------------------------


def test_provenance_is_recorded(results_dir: Path) -> None:
    """The read is logged with both source files and a shape description."""
    tdata = read_bakta(results_dir)

    assert tdata.provenance.operations() == ["io.read_bakta"]
    record = tdata.provenance[0]
    parameters = record.parameters

    merged = str(results_dir / "merged" / "bakta_merged.tsv")
    metrics = str(results_dir / "merged" / "bakta_feature_metrics.tsv")
    assert parameters["path"] == merged
    assert parameters["metrics_path"] == metrics
    assert record.inputs == [merged, metrics]
    assert parameters["assay_type"] == "gene"
    assert parameters["bin_column"] == "bin"
    assert parameters["type_column"] == "type"
    assert "2 bin(s) x 3 Bakta feature type(s)" in record.notes


def test_provenance_without_metrics(merged_only_dir: Path) -> None:
    """With no metrics file the record says so and lists only the merged table."""
    tdata = read_bakta(merged_only_dir)

    record = tdata.provenance[0]
    assert record.parameters["metrics_path"] is None
    assert record.inputs == [str(merged_only_dir / "bakta_merged.tsv")]
    assert "6 row(s)" in record.notes
