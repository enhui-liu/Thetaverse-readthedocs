"""Tests for :func:`thetaverse.arg._card.read_card`.

The fixtures reproduce, byte for byte, the legacy CARD summary layout:
``card_hits.tsv`` is the concatenated RGI tables with ``sample`` and
``source_file`` inserted at the front and ``index=False``; the
``card_*_counts.tsv`` matrices are ``build_matrix(...).to_csv(path, sep="\\t")``
output, so their sample names sit in an unnamed leading column and their
features are sorted.

Nothing here runs RGI, touches the network, or writes outside ``tmp_path``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.arg._card import read_card, read_card_chunked
from thetaverse.core.exceptions import ParserError, ValidationError

# --------------------------------------------------------------------------- #
# Fixtures mirroring the workflow's output format
# --------------------------------------------------------------------------- #

#: Column order as RGI writes it, after the workflow prepends sample/source_file.
HITS_COLUMNS = [
    "sample",
    "source_file",
    "ORF_ID",
    "Contig",
    "Start",
    "Stop",
    "Orientation",
    "Cut_Off",
    "Best_Hit_ARO",
    "Best_Identities",
    "ARO",
    "Model_type",
    "Drug Class",
    "Resistance Mechanism",
    "AMR Gene Family",
    "Percentage Length of Reference Sequence",
]

HITS_ROWS = [
    # s1 carries tetM twice (two ORFs, same gene) plus one efflux pump whose
    # Drug Class cell is multi-valued, exactly as RGI emits it.
    {
        "sample": "s1",
        "source_file": "/raw_rgi/s1.txt",
        "ORF_ID": "s1_contig1_1",
        "Contig": "s1_contig1",
        "Start": "120",
        "Stop": "1998",
        "Orientation": "+",
        "Cut_Off": "Perfect",
        "Best_Hit_ARO": "tetM",
        "Best_Identities": "100.0",
        "ARO": "3000186",
        "Model_type": "protein homolog model",
        "Drug Class": "tetracycline antibiotic",
        "Resistance Mechanism": "antibiotic target protection",
        "AMR Gene Family": "tetracycline-resistant ribosomal protection protein",
        "Percentage Length of Reference Sequence": "100.0",
    },
    {
        "sample": "s1",
        "source_file": "/raw_rgi/s1.txt",
        "ORF_ID": "s1_contig4_9",
        "Contig": "s1_contig4",
        "Start": "88",
        "Stop": "1960",
        "Orientation": "-",
        "Cut_Off": "Strict",
        "Best_Hit_ARO": "tetM",
        "Best_Identities": "98.4",
        "ARO": "3000186",
        "Model_type": "protein homolog model",
        "Drug Class": "tetracycline antibiotic",
        "Resistance Mechanism": "antibiotic target protection",
        "AMR Gene Family": "tetracycline-resistant ribosomal protection protein",
        "Percentage Length of Reference Sequence": "99.1",
    },
    {
        "sample": "s1",
        "source_file": "/raw_rgi/s1.txt",
        "ORF_ID": "s1_contig2_3",
        "Contig": "s1_contig2",
        "Start": "540",
        "Stop": "3660",
        "Orientation": "+",
        "Cut_Off": "Strict",
        "Best_Hit_ARO": "mdtB",
        "Best_Identities": "72.5",
        "ARO": "3000794",
        "Model_type": "protein homolog model",
        "Drug Class": "macrolide antibiotic; fluoroquinolone antibiotic",
        "Resistance Mechanism": "antibiotic efflux",
        "AMR Gene Family": "resistance-nodulation-cell division (RND) efflux pump",
        "Percentage Length of Reference Sequence": "97.0",
    },
    {
        "sample": "s2",
        "source_file": "/raw_rgi/s2.txt",
        "ORF_ID": "s2_contig1_2",
        "Contig": "s2_contig1",
        "Start": "12",
        "Stop": "1044",
        "Orientation": "+",
        "Cut_Off": "Perfect",
        "Best_Hit_ARO": "vanA",
        "Best_Identities": "100.0",
        "ARO": "3000010",
        "Model_type": "protein homolog model",
        "Drug Class": "glycopeptide antibiotic",
        "Resistance Mechanism": "antibiotic target alteration",
        "AMR Gene Family": "glycopeptide resistance gene cluster",
        "Percentage Length of Reference Sequence": "100.0",
    },
]

#: The three matrices the workflow derives from the hits above, in the layout
#: ``build_matrix`` produces (samples as rows, features sorted).
GENE_MATRIX = pd.DataFrame(
    [[1, 0, 2], [0, 1, 0]],
    index=["s1", "s2"],
    columns=["mdtB", "vanA", "tetM"],
).sort_index(axis=1)

DRUG_MATRIX = pd.DataFrame(
    [[1, 0, 1, 2], [0, 1, 0, 0]],
    index=["s1", "s2"],
    columns=[
        "fluoroquinolone antibiotic",
        "glycopeptide antibiotic",
        "macrolide antibiotic",
        "tetracycline antibiotic",
    ],
)

MECHANISM_MATRIX = pd.DataFrame(
    [[1, 0, 2], [0, 1, 0]],
    index=["s1", "s2"],
    columns=[
        "antibiotic efflux",
        "antibiotic target alteration",
        "antibiotic target protection",
    ],
)


def write_hits(directory: Path, *, prefix: str = "card", rows: list[dict] | None = None) -> Path:
    """Write ``<prefix>_hits.tsv`` the way the workflow does."""
    frame = pd.DataFrame(rows if rows is not None else HITS_ROWS, columns=HITS_COLUMNS)
    destination = directory / f"{prefix}_hits.tsv"
    frame.to_csv(destination, sep="\t", index=False)
    return destination


def write_counts(directory: Path, *, prefix: str = "card") -> dict[str, Path]:
    """Write the four count matrices the workflow emits."""
    written: dict[str, Path] = {}
    for key, matrix in (
        ("gene_counts", GENE_MATRIX),
        ("drug_class_counts", DRUG_MATRIX),
        ("counts", DRUG_MATRIX),  # the workflow writes the drug matrix twice
        ("mechanism_counts", MECHANISM_MATRIX),
    ):
        destination = directory / f"{prefix}_{key}.tsv"
        matrix.to_csv(destination, sep="\t")
        written[key] = destination
    return written


@pytest.fixture
def card_dir(tmp_path: Path) -> Path:
    """A directory holding the complete set of workflow outputs."""
    directory = tmp_path / "card_out"
    directory.mkdir()
    write_hits(directory)
    write_counts(directory)
    return directory


# --------------------------------------------------------------------------- #
# The long path
# --------------------------------------------------------------------------- #


def test_long_gene_level_counts_hits_per_sample(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits)

    assert tdata.assay_type == "arg"
    assert list(tdata.obs_names) == ["s1", "s2"]
    assert tdata.X.loc["s1", "tetM"] == 2.0
    assert tdata.X.loc["s1", "mdtB"] == 1.0
    assert tdata.X.loc["s2", "vanA"] == 1.0
    assert tdata.X.loc["s2", "tetM"] == 0.0
    assert "counts" in tdata.layers
    pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)


def test_chunked_card_hits_split_multivalue_features(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    chunks = list(read_card_chunked(hits, chunksize=2, level="drug_class"))

    assert [len(chunk) for chunk in chunks] == [2, 2, 1]
    assert all({"sample", "feature", "count"} <= set(chunk.columns) for chunk in chunks)
    rows = pd.concat(chunks, ignore_index=True)
    assert rows.groupby(["sample", "feature"])["count"].sum().to_dict() == {
        ("s1", "fluoroquinolone antibiotic"): 1.0,
        ("s1", "macrolide antibiotic"): 1.0,
        ("s1", "tetracycline antibiotic"): 2.0,
        ("s2", "glycopeptide antibiotic"): 1.0,
    }
    assert chunks[0].attrs["level"] == "drug_class"


def test_chunked_card_rejects_invalid_chunk_size(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_card_chunked(hits, chunksize=0))


def test_long_gene_level_matches_the_workflows_own_matrix(tmp_path: Path) -> None:
    """The long path must reproduce what ``build_matrix`` computed."""
    hits = write_hits(tmp_path)

    tdata = read_card(hits, level="gene")

    expected = GENE_MATRIX.astype(float)
    got = tdata.X.reindex(index=expected.index, columns=expected.columns)
    pd.testing.assert_frame_equal(got, expected, check_names=False)


def test_long_annotation_lands_in_var(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits, level="gene")

    assert tdata.var.loc["tetM", "drug_class"] == "tetracycline antibiotic"
    assert tdata.var.loc["tetM", "resistance_mechanism"] == "antibiotic target protection"
    assert (
        tdata.var.loc["tetM", "amr_gene_family"]
        == "tetracycline-resistant ribosomal protection protein"
    )
    assert tdata.var.loc["tetM", "aro_accession"] == "3000186"
    assert tdata.var.loc["mdtB", "resistance_mechanism"] == "antibiotic efflux"
    # The multi-valued cell is preserved verbatim as annotation; it is only
    # split when drug class is the feature axis.
    assert tdata.var.loc["mdtB", "drug_class"] == "macrolide antibiotic; fluoroquinolone antibiotic"
    # Per-hit columns must not leak into per-feature annotation.
    assert "Best_Identities" not in tdata.var.columns
    assert "source_file" not in tdata.var.columns


def test_long_drug_class_level_splits_multivalued_cells(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits, level="drug_class")

    expected = DRUG_MATRIX.astype(float)
    got = tdata.X.reindex(index=expected.index, columns=expected.columns)
    pd.testing.assert_frame_equal(got, expected, check_names=False)
    # A drug class is not a gene, so no gene annotation is attached.
    assert tdata.var.empty or list(tdata.var.columns) == []


def test_long_mechanism_level(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits, level="mechanism")

    expected = MECHANISM_MATRIX.astype(float)
    got = tdata.X.reindex(index=expected.index, columns=expected.columns)
    pd.testing.assert_frame_equal(got, expected, check_names=False)


def test_long_samples_argument_adds_all_zero_rows(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits, samples=["s1", "s2", "s3"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert tdata.X.loc["s3"].sum() == 0.0
    assert tdata.layers["counts"].loc["s3"].sum() == 0.0
    tdata.validate()


# --------------------------------------------------------------------------- #
# The wide path
# --------------------------------------------------------------------------- #


def test_wide_gene_counts(tmp_path: Path) -> None:
    written = write_counts(tmp_path)

    tdata = read_card(written["gene_counts"], level="gene")

    expected = GENE_MATRIX.astype(float)
    pd.testing.assert_frame_equal(
        tdata.X.reindex(index=expected.index, columns=expected.columns),
        expected,
        check_names=False,
    )
    assert tdata.assay_type == "arg"
    assert "counts" in tdata.layers


def test_wide_drug_class_and_mechanism_from_directory(card_dir: Path) -> None:
    drug = read_card(card_dir, level="drug_class", table="wide")
    mechanism = read_card(card_dir, level="mechanism", table="wide")

    assert drug.X.loc["s1", "tetracycline antibiotic"] == 2.0
    assert drug.X.loc["s2", "glycopeptide antibiotic"] == 1.0
    assert mechanism.X.loc["s1", "antibiotic efflux"] == 1.0
    assert mechanism.X.loc["s2", "antibiotic target alteration"] == 1.0


def test_wide_samples_argument_adds_all_zero_rows(tmp_path: Path) -> None:
    written = write_counts(tmp_path)

    tdata = read_card(written["gene_counts"], table="wide", samples=["s2", "s1", "zz"])

    assert list(tdata.obs_names) == ["s2", "s1", "zz"]
    assert tdata.X.loc["zz"].sum() == 0.0
    assert tdata.X.loc["s1", "tetM"] == 2.0
    tdata.validate()


def test_wide_and_long_agree_at_every_level(card_dir: Path) -> None:
    for level in ("gene", "drug_class", "mechanism"):
        long_assay = read_card(card_dir, level=level, table="long")
        wide_assay = read_card(card_dir, level=level, table="wide")
        aligned = wide_assay.X.reindex(index=long_assay.obs_names, columns=long_assay.var_names)
        pd.testing.assert_frame_equal(long_assay.X, aligned, check_names=False)


# --------------------------------------------------------------------------- #
# Directory resolution and overrides
# --------------------------------------------------------------------------- #


def test_directory_input_prefers_the_hit_table(card_dir: Path) -> None:
    tdata = read_card(card_dir)

    record = tdata.provenance[-1]
    assert Path(record.inputs[0]).name == "card_hits.tsv"
    assert record.parameters["table"] == "long"
    # Only the long table can supply annotation, which is why it is preferred.
    assert "drug_class" in tdata.var.columns


def test_table_wide_overrides_the_preference(card_dir: Path) -> None:
    tdata = read_card(card_dir, level="gene", table="wide")

    assert Path(tdata.provenance[-1].inputs[0]).name == "card_gene_counts.tsv"
    assert tdata.var.empty or list(tdata.var.columns) == []


def test_custom_prefix_is_honoured(tmp_path: Path) -> None:
    directory = tmp_path / "run"
    directory.mkdir()
    write_hits(directory, prefix="rgi_batch1")

    tdata = read_card(directory, prefix="rgi_batch1")

    assert Path(tdata.provenance[-1].inputs[0]).name == "rgi_batch1_hits.tsv"
    assert tdata.X.loc["s1", "tetM"] == 2.0


def test_shape_is_detected_for_a_directly_named_file(card_dir: Path) -> None:
    """A file passed directly is classified by its columns, not its name."""
    long_assay = read_card(card_dir / "card_hits.tsv")
    wide_assay = read_card(card_dir / "card_counts.tsv")

    assert long_assay.provenance[-1].parameters["table"] == "long"
    assert wide_assay.provenance[-1].parameters["table"] == "wide"
    assert wide_assay.X.loc["s1", "tetracycline antibiotic"] == 2.0


# --------------------------------------------------------------------------- #
# Provenance
# --------------------------------------------------------------------------- #


def test_provenance_is_recorded(tmp_path: Path) -> None:
    hits = write_hits(tmp_path)

    tdata = read_card(hits, level="mechanism")

    record = tdata.provenance[-1]
    assert record.operation == "io.read_card"
    assert record.inputs == [str(hits)]
    assert record.parameters["level"] == "mechanism"
    assert record.parameters["assay_type"] == "arg"
    assert record.notes is not None
    assert "sample(s) x" in record.notes
    assert str(tdata.n_vars) in record.notes


# --------------------------------------------------------------------------- #
# Errors
# --------------------------------------------------------------------------- #


def test_missing_file_raises_file_not_found(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="no such file or directory"):
        read_card(tmp_path / "does_not_exist.tsv")


def test_empty_directory_lists_the_patterns_tried(tmp_path: Path) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()

    with pytest.raises(FileNotFoundError) as excinfo:
        read_card(empty)

    message = str(excinfo.value)
    assert str(empty) in message
    assert "card_hits.tsv" in message


def test_header_only_hit_table_raises_parser_error(tmp_path: Path) -> None:
    hits = tmp_path / "card_hits.tsv"
    hits.write_text("\t".join(HITS_COLUMNS) + "\n")

    with pytest.raises(ParserError) as excinfo:
        read_card(hits)

    message = str(excinfo.value)
    assert str(hits) in message
    assert "no rows" in message


def test_hit_table_without_a_gene_column_names_the_file_and_the_expectation(
    tmp_path: Path,
) -> None:
    hits = tmp_path / "card_hits.tsv"
    pd.DataFrame(
        {"sample": ["s1"], "source_file": ["/raw_rgi/s1.txt"], "Contig": ["s1_contig1"]}
    ).to_csv(hits, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_card(hits, table="long")

    message = str(excinfo.value)
    assert str(hits) in message
    assert "Best_Hit_ARO" in message
    assert "Contig" in message


def test_hit_table_without_a_sample_column_names_the_file(tmp_path: Path) -> None:
    hits = tmp_path / "card_hits.tsv"
    pd.DataFrame({"Best_Hit_ARO": ["tetM"], "ARO": ["3000186"]}).to_csv(hits, sep="\t", index=False)

    with pytest.raises(ParserError) as excinfo:
        read_card(hits, table="long")

    message = str(excinfo.value)
    assert str(hits) in message
    assert "sample" in message


def test_count_matrix_with_no_numeric_columns_raises_parser_error(tmp_path: Path) -> None:
    counts = tmp_path / "card_gene_counts.tsv"
    counts.write_text("\ttetM\nnotes\tabsent\n")

    with pytest.raises(ParserError) as excinfo:
        read_card(counts, table="wide")

    assert str(counts) in str(excinfo.value)
    assert "numeric" in str(excinfo.value)


def test_single_column_count_matrix_raises_parser_error(tmp_path: Path) -> None:
    counts = tmp_path / "card_gene_counts.tsv"
    counts.write_text("sample_names\ns1\ns2\n")

    with pytest.raises(ParserError) as excinfo:
        read_card(counts, table="wide")

    assert str(counts) in str(excinfo.value)
    assert "column" in str(excinfo.value)


@pytest.mark.parametrize("bad_level", ["genes", "arg", ""])
def test_unknown_level_is_rejected(card_dir: Path, bad_level: str) -> None:
    with pytest.raises(ValidationError, match="level must be one of"):
        read_card(card_dir, level=bad_level)  # type: ignore[arg-type]


def test_unknown_table_shape_is_rejected(card_dir: Path) -> None:
    with pytest.raises(ValidationError, match="table must be"):
        read_card(card_dir, table="tall")  # type: ignore[arg-type]
