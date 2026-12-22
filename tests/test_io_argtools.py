"""Tests for :mod:`thetaverse.arg._argtools`, :mod:`thetaverse.plasmid._genomad` and :mod:`thetaverse.enzyme._kofamscan`.

These readers differ from the workflow readers in that each tool writes *one
report per sample*, so the sample identity lives in the filename rather than in
a column. That makes the filename-to-sample rule load-bearing: ``S01_abricate.tsv``,
``S01_amrfinderplus.tsv`` and ``S01.mapping.ARG`` must all come back as ``S01``,
and a rule that silently returned ``S01_abricate`` would produce a ThetaData whose
rows no longer join to the sample metadata.

Every fixture reproduces the real header of the tool it stands for — ABRicate's
``%IDENTITY``/``%COVERAGE``, AMRFinderPlus's ``% Identity to reference sequence``,
DeepARG's ``#ARG``/``best-hit``/fractional ``identity``, fARGene's
``results_summary.txt`` prose, KofamScan's two-column mapper output and
geNomad's nested ``<prefix>_summary/`` directory — so a mapping pointed at the
wrong source column cannot pass.

Nothing here runs an external tool, touches the network, or writes outside
``tmp_path``.
"""

from __future__ import annotations

import importlib
from pathlib import Path

import pandas as pd
import pytest

from thetaverse.arg._argtools import (
    read_abricate,
    read_amrfinderplus,
    read_arg_reports,
    read_arg_reports_chunked,
    read_deeparg,
    read_fargene,
)
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.enzyme._kofamscan import (
    read_kofamscan,
    read_kofamscan_chunked,
)
from thetaverse.plasmid._genomad import read_genomad, read_genomad_chunked

# --------------------------------------------------------------------------- #
# ABRicate fixtures — the documented tab-separated report
# --------------------------------------------------------------------------- #

ABRICATE_COLUMNS = [
    "FILE",
    "SEQUENCE",
    "START",
    "END",
    "STRAND",
    "GENE",
    "%COVERAGE",
    "%IDENTITY",
    "DATABASE",
    "ACCESSION",
    "PRODUCT",
    "RESISTANCE",
]

#: S01 carries one clean hit, one below 95% identity and one below 90% coverage.
ABRICATE_ROWS: dict[str, list[dict[str, str]]] = {
    "S01": [
        {
            "FILE": "S01.fna",
            "SEQUENCE": "S01_contig1",
            "START": "100",
            "END": "960",
            "STRAND": "+",
            "GENE": "blaTEM-1",
            "%COVERAGE": "100.00",
            "%IDENTITY": "99.50",
            "DATABASE": "ncbi",
            "ACCESSION": "NG_050145.1",
            "PRODUCT": "beta-lactamase TEM-1",
            "RESISTANCE": "beta-lactam",
        },
        {
            "FILE": "S01.fna",
            "SEQUENCE": "S01_contig2",
            "START": "20",
            "END": "1940",
            "STRAND": "-",
            "GENE": "tetM",
            "%COVERAGE": "98.00",
            "%IDENTITY": "88.00",
            "DATABASE": "ncbi",
            "ACCESSION": "NG_048232.1",
            "PRODUCT": "ribosomal protection protein TetM",
            "RESISTANCE": "tetracycline",
        },
        {
            "FILE": "S01.fna",
            "SEQUENCE": "S01_contig3",
            "START": "5",
            "END": "845",
            "STRAND": "+",
            "GENE": "sul1",
            "%COVERAGE": "60.00",
            "%IDENTITY": "99.00",
            "DATABASE": "ncbi",
            "ACCESSION": "NG_048096.1",
            "PRODUCT": "dihydropteroate synthase Sul1",
            "RESISTANCE": "sulfonamide",
        },
    ],
    "S02": [
        {
            "FILE": "S02.fna",
            "SEQUENCE": "S02_contig1",
            "START": "12",
            "END": "1044",
            "STRAND": "+",
            "GENE": "vanA",
            "%COVERAGE": "100.00",
            "%IDENTITY": "100.00",
            "DATABASE": "ncbi",
            "ACCESSION": "NG_048341.1",
            "PRODUCT": "D-alanine--D-lactate ligase VanA",
            "RESISTANCE": "glycopeptide",
        },
    ],
}

# --------------------------------------------------------------------------- #
# AMRFinderPlus fixtures
# --------------------------------------------------------------------------- #

AMRFINDER_COLUMNS = [
    "Contig id",
    "Start",
    "Stop",
    "Strand",
    "Gene symbol",
    "Sequence name",
    "Element subtype",
    "Class",
    "Subclass",
    "% Identity to reference sequence",
    "% Coverage of reference sequence",
    "Accession of closest sequence",
]

AMRFINDER_ROWS: dict[str, list[dict[str, str]]] = {
    "S01": [
        {
            "Contig id": "S01_contig1",
            "Start": "100",
            "Stop": "960",
            "Strand": "+",
            "Gene symbol": "blaTEM-1",
            "Sequence name": "class A beta-lactamase TEM-1",
            "Element subtype": "AMR",
            "Class": "BETA-LACTAM",
            "Subclass": "BETA-LACTAM",
            "% Identity to reference sequence": "99.50",
            "% Coverage of reference sequence": "100.00",
            "Accession of closest sequence": "WP_000027057.1",
        },
        {
            "Contig id": "S01_contig2",
            "Start": "20",
            "Stop": "1940",
            "Strand": "-",
            "Gene symbol": "tetM",
            "Sequence name": "ribosomal protection protein TetM",
            "Element subtype": "AMR",
            "Class": "TETRACYCLINE",
            "Subclass": "TETRACYCLINE",
            "% Identity to reference sequence": "88.00",
            "% Coverage of reference sequence": "98.00",
            "Accession of closest sequence": "WP_002414694.1",
        },
        {
            "Contig id": "S01_contig4",
            "Start": "300",
            "Stop": "2940",
            "Strand": "+",
            "Gene symbol": "gyrA_S83L",
            "Sequence name": "DNA gyrase subunit A GyrA",
            "Element subtype": "POINT",
            "Class": "QUINOLONE",
            "Subclass": "QUINOLONE",
            "% Identity to reference sequence": "99.00",
            "% Coverage of reference sequence": "55.00",
            "Accession of closest sequence": "WP_001281944.1",
        },
    ],
    "S02": [
        {
            "Contig id": "S02_contig1",
            "Start": "12",
            "Stop": "1044",
            "Strand": "+",
            "Gene symbol": "vanA",
            "Sequence name": "D-alanine--D-lactate ligase VanA",
            "Element subtype": "AMR",
            "Class": "GLYCOPEPTIDE",
            "Subclass": "VANCOMYCIN",
            "% Identity to reference sequence": "100.00",
            "% Coverage of reference sequence": "100.00",
            "Accession of closest sequence": "WP_063855854.1",
        },
    ],
}

# --------------------------------------------------------------------------- #
# DeepARG fixtures — identities are fractions, and there is no coverage column
# --------------------------------------------------------------------------- #

DEEPARG_COLUMNS = [
    "#ARG",
    "query-start",
    "query-end",
    "read_id",
    "predicted_ARG-class",
    "best-hit",
    "identity",
]

DEEPARG_ROWS: dict[str, list[dict[str, str]]] = {
    "S01": [
        {
            "#ARG": "BLATEM-1",
            "query-start": "1",
            "query-end": "150",
            "read_id": "S01_read_1",
            "predicted_ARG-class": "beta-lactam",
            "best-hit": "blaTEM-1",
            "identity": "0.995",
        },
        {
            "#ARG": "TETM",
            "query-start": "5",
            "query-end": "400",
            "read_id": "S01_read_2",
            "predicted_ARG-class": "tetracycline",
            "best-hit": "tetM",
            "identity": "0.88",
        },
        {
            "#ARG": "SUL1",
            "query-start": "2",
            "query-end": "180",
            "read_id": "S01_read_3",
            "predicted_ARG-class": "sulfonamide",
            "best-hit": "sul1",
            "identity": "0.99",
        },
    ],
    "S02": [
        {
            "#ARG": "VANA",
            "query-start": "3",
            "query-end": "210",
            "read_id": "S02_read_1",
            "predicted_ARG-class": "glycopeptide",
            "best-hit": "vanA",
            "identity": "1.0",
        },
    ],
}

# --------------------------------------------------------------------------- #
# Per-tool registry, so the shared behaviour can be parametrized
# --------------------------------------------------------------------------- #

#: How each tool names its per-sample report, as the pipelines that run it do.
ARG_FILENAME = {
    "abricate": "{sample}_abricate.tsv",
    "amrfinderplus": "{sample}_amrfinderplus.tsv",
    "deeparg": "{sample}.mapping.ARG",
}

ARG_COLUMNS = {
    "abricate": ABRICATE_COLUMNS,
    "amrfinderplus": AMRFINDER_COLUMNS,
    "deeparg": DEEPARG_COLUMNS,
}

ARG_ROWS = {
    "abricate": ABRICATE_ROWS,
    "amrfinderplus": AMRFINDER_ROWS,
    "deeparg": DEEPARG_ROWS,
}

ARG_READER = {
    "abricate": read_abricate,
    "amrfinderplus": read_amrfinderplus,
    "deeparg": read_deeparg,
}

#: Gene symbols S01 yields, in the sorted order the pivot produces.
ARG_S01_GENES = {
    "abricate": ["blaTEM-1", "sul1", "tetM"],
    "amrfinderplus": ["blaTEM-1", "gyrA_S83L", "tetM"],
    "deeparg": ["blaTEM-1", "sul1", "tetM"],
}

#: Drug classes S01 yields, in each tool's own vocabulary and sorted.
ARG_S01_CLASSES = {
    "abricate": ["beta-lactam", "sulfonamide", "tetracycline"],
    "amrfinderplus": ["BETA-LACTAM", "QUINOLONE", "TETRACYCLINE"],
    "deeparg": ["beta-lactam", "sulfonamide", "tetracycline"],
}

ARG_TOOL_NAMES = ["abricate", "amrfinderplus", "deeparg"]


def write_arg_report(
    directory: Path,
    tool: str,
    sample: str = "S01",
    *,
    filename: str | None = None,
    empty: bool = False,
) -> Path:
    """Write one tool's per-sample report, header included, into ``directory``."""
    rows = [] if empty else ARG_ROWS[tool][sample]
    frame = pd.DataFrame(rows, columns=ARG_COLUMNS[tool])
    destination = directory / (filename or ARG_FILENAME[tool].format(sample=sample))
    frame.to_csv(destination, sep="\t", index=False)
    return destination


@pytest.fixture
def arg_dir(tmp_path: Path) -> Path:
    """A directory holding one ABRicate report for each of S01 and S02."""
    directory = tmp_path / "abricate_out"
    directory.mkdir()
    write_arg_report(directory, "abricate", "S01")
    write_arg_report(directory, "abricate", "S02")
    return directory


# --------------------------------------------------------------------------- #
# Single-file reads: the sample name
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_single_file_takes_the_sample_name_from_the_file_stem(tmp_path: Path, tool: str) -> None:
    """One report read on its own is named after its file, with the tool suffix gone."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report)

    assert tdata.obs_names.tolist() == ["S01"]
    assert tdata.var_names.tolist() == ARG_S01_GENES[tool]
    assert tdata.X.loc["S01"].tolist() == [1.0, 1.0, 1.0]
    assert tdata.assay_type == "arg"


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_sample_argument_overrides_the_file_stem(tmp_path: Path, tool: str) -> None:
    """sample= replaces the name the filename would have supplied."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report, sample="patient_07")

    assert tdata.obs_names.tolist() == ["patient_07"]
    assert tdata.X.loc["patient_07"].sum() == 3.0


# --------------------------------------------------------------------------- #
# Directory reads: one report per sample, sample recovered from the stem
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    ("tool", "filename"),
    [
        ("abricate", "S01_abricate.tsv"),
        ("amrfinderplus", "S01_amrfinderplus.tsv"),
        ("deeparg", "S01.mapping.ARG"),
    ],
)
def test_directory_read_strips_the_tool_suffix_from_each_stem(
    tmp_path: Path, tool: str, filename: str
) -> None:
    """A directory of reports names its samples S01/S02, not S01_abricate or S01.mapping."""
    directory = tmp_path / f"{tool}_out"
    directory.mkdir()
    first = write_arg_report(directory, tool, "S01")
    write_arg_report(directory, tool, "S02")

    tdata = ARG_READER[tool](directory)

    assert first.name == filename
    assert tdata.obs_names.tolist() == ["S01", "S02"]
    assert tdata.X.loc["S01"].sum() == 3.0
    assert tdata.X.loc["S02"].sum() == 1.0
    assert tdata.X.loc["S02", "vanA"] == 1.0


def test_directory_read_counts_each_sample_separately(arg_dir: Path) -> None:
    """S01's three genes and S02's one gene land on their own rows."""
    tdata = read_abricate(arg_dir)

    assert tdata.var_names.tolist() == ["blaTEM-1", "sul1", "tetM", "vanA"]
    assert tdata.X.loc["S01"].tolist() == [1.0, 1.0, 1.0, 0.0]
    assert tdata.X.loc["S02"].tolist() == [0.0, 0.0, 0.0, 1.0]
    pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)


def test_chunked_arg_reader_streams_harmonized_rows_and_filters(tmp_path: Path) -> None:
    report = write_arg_report(tmp_path, "abricate", "S01")
    chunks = list(
        read_arg_reports_chunked(
            report,
            tool="abricate",
            chunksize=2,
            min_identity=95.0,
            min_coverage=90.0,
        )
    )
    assert [len(chunk) for chunk in chunks] == [1]
    assert chunks[0]["gene_symbol"].tolist() == ["blaTEM-1"]
    assert chunks[0].attrs["tool"] == "abricate"
    assert chunks[0].attrs["chunk"] == 1


def test_chunked_arg_reader_rejects_invalid_chunk_size(tmp_path: Path) -> None:
    report = write_arg_report(tmp_path, "abricate", "S01")
    with pytest.raises(ValidationError, match="chunksize"):
        list(read_arg_reports_chunked(report, tool="abricate", chunksize=0))


# --------------------------------------------------------------------------- #
# samples=: a screened-but-empty sample is a zero row, in the order given
# --------------------------------------------------------------------------- #


def test_samples_adds_all_zero_rows_in_the_given_order(arg_dir: Path) -> None:
    """S03 was screened and nothing was found, and the order is the caller's."""
    tdata = read_abricate(arg_dir, samples=["S02", "S01", "S03"])

    assert tdata.obs_names.tolist() == ["S02", "S01", "S03"]
    assert tdata.X.loc["S03"].sum() == 0.0
    assert tdata.X.loc["S01", "tetM"] == 1.0
    tdata.validate()


# --------------------------------------------------------------------------- #
# Empty reports
# --------------------------------------------------------------------------- #


def test_an_empty_report_is_skipped_and_the_others_are_still_read(tmp_path: Path) -> None:
    """A header-only S02 does not stop S01 being read; S02 survives as a zero row."""
    directory = tmp_path / "abricate_out"
    directory.mkdir()
    write_arg_report(directory, "abricate", "S01")
    write_arg_report(directory, "abricate", "S02", empty=True)

    tdata = read_abricate(directory)

    assert tdata.obs_names.tolist() == ["S01", "S02"]
    assert tdata.X.loc["S01"].sum() == 3.0
    assert tdata.X.loc["S02"].sum() == 0.0


def test_every_report_empty_raises_validation_error(tmp_path: Path) -> None:
    """With nothing found anywhere there is no feature axis, so no tdata can be built."""
    directory = tmp_path / "abricate_out"
    directory.mkdir()
    write_arg_report(directory, "abricate", "S01", empty=True)
    write_arg_report(directory, "abricate", "S02", empty=True)

    with pytest.raises(ValidationError, match=r"every report under .* was empty"):
        read_abricate(directory)


# --------------------------------------------------------------------------- #
# The feature axis
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_level_drug_class_changes_the_feature_axis(tmp_path: Path, tool: str) -> None:
    """level='drug_class' pivots on each tool's own class vocabulary."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report, level="drug_class")

    assert tdata.var_names.tolist() == ARG_S01_CLASSES[tool]
    assert tdata.X.loc["S01"].tolist() == [1.0, 1.0, 1.0]
    assert tdata.name == f"{tool} drug class"


def test_level_resistance_mechanism_does_not_use_the_element_subtype(tmp_path: Path) -> None:
    """Element subtype is not biological resistance mechanism evidence."""
    report = write_arg_report(tmp_path, "amrfinderplus", "S01")

    with pytest.raises(ValidationError, match="No hits survive"):
        read_amrfinderplus(report, level="resistance_mechanism")


def test_level_resistance_mechanism_on_abricate_has_nothing_to_pivot(tmp_path: Path) -> None:
    """ABRicate reports no mechanism at all, so that axis is empty rather than invented."""
    report = write_arg_report(tmp_path, "abricate", "S01")

    with pytest.raises(ValidationError, match="No hits survive the filters"):
        read_abricate(report, level="resistance_mechanism")


# --------------------------------------------------------------------------- #
# Identity and coverage thresholds
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_min_identity_removes_the_below_threshold_hit(tmp_path: Path, tool: str) -> None:
    """Every tool's tetM sits at 88% identity, so 95% removes it and keeps the rest."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report, min_identity=95.0)

    expected = [g for g in ARG_S01_GENES[tool] if g != "tetM"]
    assert tdata.var_names.tolist() == expected
    assert "tetM" not in tdata.var_names
    assert tdata.X.loc["S01"].sum() == 2.0


@pytest.mark.parametrize(
    ("tool", "dropped", "kept"),
    [
        ("abricate", "sul1", ["blaTEM-1", "tetM"]),
        ("amrfinderplus", "gyrA_S83L", ["blaTEM-1", "tetM"]),
    ],
)
def test_min_coverage_removes_the_below_threshold_hit(
    tmp_path: Path, tool: str, dropped: str, kept: list[str]
) -> None:
    """The one hit under 90% reference coverage is gone; the two full-length ones stay."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report, min_coverage=90.0)

    assert tdata.var_names.tolist() == kept
    assert dropped not in tdata.var_names


def test_min_coverage_removes_every_deeparg_hit(tmp_path: Path) -> None:
    """DeepARG reports no coverage, so an unknown cannot meet a coverage threshold."""
    report = write_arg_report(tmp_path, "deeparg", "S01")

    with pytest.raises(ValidationError, match="No hits survive the filters"):
        read_deeparg(report, min_coverage=50.0)


def test_deeparg_fractional_identity_is_read_as_a_percentage(tmp_path: Path) -> None:
    """A DeepARG identity of 0.88 is a fraction, so a 95% threshold really does drop it."""
    report = write_arg_report(tmp_path, "deeparg", "S01")

    kept = read_deeparg(report, min_identity=95.0)
    all_hits = read_deeparg(report)

    assert all_hits.var_names.tolist() == ["blaTEM-1", "sul1", "tetM"]
    assert kept.var_names.tolist() == ["blaTEM-1", "sul1"]


# --------------------------------------------------------------------------- #
# var provenance
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_var_records_the_single_calling_tool(tmp_path: Path, tool: str) -> None:
    """A one-tool read gives called_by == that tool and n_tools == 1 for every feature."""
    report = write_arg_report(tmp_path, tool, "S01")

    tdata = ARG_READER[tool](report)

    assert tdata.var["called_by"].tolist() == [tool] * tdata.n_vars
    assert tdata.var["n_tools"].tolist() == [1] * tdata.n_vars


def test_var_carries_the_reference_database_and_drug_class(tmp_path: Path) -> None:
    """ABRicate names its own database per hit and its RESISTANCE cell is the class."""
    report = write_arg_report(tmp_path, "abricate", "S01")

    tdata = read_abricate(report)

    assert tdata.var.loc["blaTEM-1", "reference_database_name"] == "ncbi"
    assert tdata.var.loc["blaTEM-1", "drug_class"] == "beta-lactam"
    assert tdata.var.loc["sul1", "drug_class"] == "sulfonamide"


# --------------------------------------------------------------------------- #
# read_arg_reports: dispatch, patterns and errors
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", ARG_TOOL_NAMES)
def test_read_arg_reports_matches_the_named_reader(tmp_path: Path, tool: str) -> None:
    """The convenience wrappers are read_arg_reports with tool= pre-filled."""
    report = write_arg_report(tmp_path, tool, "S01")

    generic = read_arg_reports(report, tool=tool)
    specific = ARG_READER[tool](report)

    pd.testing.assert_frame_equal(generic.X, specific.X)


def test_unknown_tool_raises_listing_the_valid_tools(arg_dir: Path) -> None:
    """An unsupported caller is named alongside every tool that is supported."""
    with pytest.raises(ValidationError, match=r"Unknown ARG tool 'srax'"):
        read_arg_reports(arg_dir, tool="srax")

    with pytest.raises(
        ValidationError,
        match=r"Available: \['abricate', 'amrfinderplus', 'deeparg', 'rgi'\]",
    ):
        read_arg_reports(arg_dir, tool="srax")


def test_nonexistent_path_raises_file_not_found(tmp_path: Path) -> None:
    """A path that is neither a file nor a directory names the tool and the path."""
    missing = tmp_path / "absent.tsv"

    with pytest.raises(FileNotFoundError, match="abricate: no such file or directory"):
        read_abricate(missing)


def test_directory_without_a_matching_report_names_the_patterns_tried(tmp_path: Path) -> None:
    """An empty output directory is a FileNotFoundError listing every glob attempted."""
    directory = tmp_path / "abricate_out"
    directory.mkdir()
    (directory / "run.log").write_text("nothing useful here\n")

    with pytest.raises(FileNotFoundError) as excinfo:
        read_abricate(directory)

    message = str(excinfo.value)
    assert str(directory) in message
    assert "*abricate*.tsv" in message
    assert "*.tsv" in message


def test_pattern_overrides_the_default_glob(tmp_path: Path) -> None:
    """pattern= finds a report the tool's own globs would never match."""
    directory = tmp_path / "abricate_out"
    directory.mkdir()
    write_arg_report(directory, "abricate", "S01", filename="S01.screen.dat")

    with pytest.raises(FileNotFoundError, match="no report found"):
        read_abricate(directory)

    tdata = read_abricate(directory, pattern="*.dat")

    assert tdata.obs_names.tolist() == ["S01.screen"]
    assert tdata.var_names.tolist() == ["blaTEM-1", "sul1", "tetM"]


# --------------------------------------------------------------------------- #
# fARGene
# --------------------------------------------------------------------------- #

FARGENE_SUMMARY = """**** Analysis summary ****

Predicted genes and contigs from the sample S01

Number of predicted genes: 12
Retrieved contigs: 4
"""


def write_fargene(run_dir: Path, *, text: str = FARGENE_SUMMARY) -> Path:
    """Write ``<run>/results_summary.txt`` the way a fARGene run nests it."""
    run_dir.mkdir(parents=True, exist_ok=True)
    summary = run_dir / "results_summary.txt"
    summary.write_text(text, encoding="utf-8")
    return summary


def test_fargene_parses_the_counts_from_the_summary(tmp_path: Path) -> None:
    """The two labelled counts become two metrics valued exactly 12 and 4."""
    summary = write_fargene(tmp_path / "S01_class_a")

    tdata = read_fargene(summary)

    assert tdata.var_names.tolist() == ["Number of predicted genes", "Retrieved contigs"]
    assert tdata.X.loc["S01_class_a", "Number of predicted genes"] == 12.0
    assert tdata.X.loc["S01_class_a", "Retrieved contigs"] == 4.0
    assert tdata.assay_type == "arg"


def test_fargene_model_prefixes_each_metric_name(tmp_path: Path) -> None:
    """model= disambiguates metrics so several HMM runs can be merged."""
    summary = write_fargene(tmp_path / "S01_class_a")

    tdata = read_fargene(summary, model="class_a")

    assert tdata.var_names.tolist() == [
        "class_a:Number of predicted genes",
        "class_a:Retrieved contigs",
    ]
    assert tdata.X.loc["S01_class_a", "class_a:Number of predicted genes"] == 12.0
    assert tdata.name == "fargene class_a"


def test_fargene_searches_recursively_and_names_the_run_directory(tmp_path: Path) -> None:
    """A summary nested under the output root is found, and its run directory is the sample."""
    root = tmp_path / "fargene_out"
    write_fargene(root / "S01_class_a")

    tdata = read_fargene(root)

    assert tdata.obs_names.tolist() == ["S01_class_a"]
    assert tdata.X.loc["S01_class_a", "Retrieved contigs"] == 4.0


def test_fargene_sample_argument_overrides_the_run_directory(tmp_path: Path) -> None:
    """sample= replaces the run directory name."""
    summary = write_fargene(tmp_path / "S01_class_a")

    tdata = read_fargene(summary, sample="S01")

    assert tdata.obs_names.tolist() == ["S01"]
    assert tdata.X.loc["S01", "Number of predicted genes"] == 12.0


def test_fargene_samples_adds_all_zero_rows(tmp_path: Path) -> None:
    """A screened-but-empty sample is a zero row rather than an absent one."""
    summary = write_fargene(tmp_path / "S01_class_a")

    tdata = read_fargene(summary, sample="S01", samples=["S01", "S02"])

    assert tdata.obs_names.tolist() == ["S01", "S02"]
    assert tdata.X.loc["S02"].sum() == 0.0


def test_fargene_summary_without_counts_raises_parser_error(tmp_path: Path) -> None:
    """Prose with no ``label: number`` line yields nothing to count, which is an error."""
    summary = write_fargene(
        tmp_path / "S01_class_a",
        text="**** Analysis summary ****\nNo genes were predicted for this sample.\n",
    )

    with pytest.raises(ParserError, match="no predicted-gene counts could be parsed"):
        read_fargene(summary)


def test_fargene_records_provenance(tmp_path: Path) -> None:
    """A 'io.read_fargene' step names the model and the summary it read."""
    summary = write_fargene(tmp_path / "S01_class_a")

    tdata = read_fargene(summary, model="class_a")

    record = tdata.provenance[-1]
    assert record.operation == "io.read_fargene"
    assert record.parameters["model"] == "class_a"
    assert record.inputs == [str(summary)]
    assert record.notes is not None
    assert "metric(s)" in record.notes


# --------------------------------------------------------------------------- #
# KofamScan
# --------------------------------------------------------------------------- #

#: Mapper output, plus the awkward lines a real run mixes in: a comment header,
#: a gene with no significant hit, a detail-format significance marker, and a
#: plain-text header row whose second column is not a KO.
KOFAMSCAN_S01 = (
    "# gene name\tKO\tthrshld\tscore\tE-value\tKO definition\n"
    "S01_gene1\tK00001\n"
    "S01_gene2\tK00001\n"
    "S01_gene3\tK00002\n"
    "S01_gene4\n"
    "*\tS01_gene5\tK00003\t100.00\t250.1\t1.2e-70\talcohol dehydrogenase\n"
    "gene name\tKO definition\n"
)

KOFAMSCAN_S02 = "S02_gene1\tK00005\nS02_gene2\tK00006\n"


def write_kofamscan(directory: Path, sample: str, text: str) -> Path:
    """Write ``<sample>_kofamscan.tsv`` holding KofamScan mapper output."""
    destination = directory / f"{sample}_kofamscan.tsv"
    destination.write_text(text, encoding="utf-8")
    return destination


def test_kofamscan_counts_ko_assignments_per_sample(tmp_path: Path) -> None:
    """K00001 is assigned to two genes of S01, so its count is exactly 2."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result)

    assert tdata.obs_names.tolist() == ["S01"]
    assert tdata.var_names.tolist() == ["K00001", "K00002", "K00003"]
    assert tdata.X.loc["S01", "K00001"] == 2.0
    assert tdata.X.loc["S01", "K00002"] == 1.0
    assert tdata.assay_type == "ko"


def test_kofamscan_skips_unassigned_comment_and_non_ko_lines(tmp_path: Path) -> None:
    """S01_gene4 has no KO, the '#' line is a comment, and 'KO definition' is not a KO."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result)

    # Four KO assignments over three distinct KOs; the other three lines are noise.
    assert tdata.X.values.sum() == 4.0
    assert tdata.n_vars == 3
    for spurious in ("KO", "KO definition", "thrshld"):
        assert spurious not in tdata.var_names


def test_kofamscan_reads_the_detail_format_significance_line(tmp_path: Path) -> None:
    """A '*'-prefixed detail line is a significant assignment and is counted."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result)

    assert "K00003" in tdata.var_names
    assert tdata.X.loc["S01", "K00003"] == 1.0


def test_kofamscan_directory_reads_every_sample(tmp_path: Path) -> None:
    """A directory of ``*_kofamscan.tsv`` gives one row per sample, stem suffix stripped."""
    directory = tmp_path / "kofamscan_out"
    directory.mkdir()
    write_kofamscan(directory, "S01", KOFAMSCAN_S01)
    write_kofamscan(directory, "S02", KOFAMSCAN_S02)

    tdata = read_kofamscan(directory)

    assert tdata.obs_names.tolist() == ["S01", "S02"]
    assert tdata.var_names.tolist() == ["K00001", "K00002", "K00003", "K00005", "K00006"]
    assert tdata.X.loc["S01"].tolist() == [2.0, 1.0, 1.0, 0.0, 0.0]
    assert tdata.X.loc["S02"].tolist() == [0.0, 0.0, 0.0, 1.0, 1.0]


def test_kofamscan_sample_argument_overrides_the_file_stem(tmp_path: Path) -> None:
    """sample= names a single-file read whatever the file happens to be called."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result, sample="patient_07")

    assert tdata.obs_names.tolist() == ["patient_07"]
    assert tdata.X.loc["patient_07", "K00001"] == 2.0


def test_kofamscan_samples_adds_all_zero_rows(tmp_path: Path) -> None:
    """An annotated-but-empty sample is a zero row, in the order given."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result, samples=["S01", "S02"])

    assert tdata.obs_names.tolist() == ["S01", "S02"]
    assert tdata.X.loc["S02"].sum() == 0.0


def test_kofamscan_without_any_ko_raises_parser_error(tmp_path: Path) -> None:
    """A file of comments and unassigned genes holds nothing to count."""
    result = write_kofamscan(
        tmp_path, "S01", "# gene name\tKO\nS01_gene1\nS01_gene2\ngene name\tKO definition\n"
    )

    with pytest.raises(ParserError, match="no KO assignments were found"):
        read_kofamscan(result)


def test_kofamscan_records_provenance(tmp_path: Path) -> None:
    """A 'io.read_kofamscan' step names the file it read and the resulting shape."""
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    tdata = read_kofamscan(result)

    record = tdata.provenance[-1]
    assert record.operation == "io.read_kofamscan"
    assert record.inputs == [str(result)]
    assert record.notes == "1 sample(s) x 3 KO(s)"


def test_kofamscan_chunked_streams_irregular_mapper_and_detail_rows(tmp_path: Path) -> None:
    result = write_kofamscan(tmp_path, "S01", KOFAMSCAN_S01)

    chunks = list(read_kofamscan_chunked(result, chunksize=2))

    assert [len(chunk) for chunk in chunks] == [2, 2]
    assert all({"sample", "ko", "gene"} <= set(chunk.columns) for chunk in chunks)
    rows = pd.concat(chunks, ignore_index=True)
    assert rows["ko"].tolist() == ["K00001", "K00001", "K00002", "K00003"]
    assert rows.iloc[-1]["gene"] == "S01_gene5"
    assert chunks[0].attrs["chunksize"] == 2
    assert chunks[0].attrs["sample"] == "S01"


def test_kofamscan_chunked_empty_report_raises(tmp_path: Path) -> None:
    result = write_kofamscan(tmp_path, "S01", "# header\nS01_gene1\n")
    with pytest.raises(ParserError, match="no KO assignments"):
        list(read_kofamscan_chunked(result, chunksize=2))


# --------------------------------------------------------------------------- #
# geNomad
# --------------------------------------------------------------------------- #

PLASMID_COLUMNS = [
    "seq_name",
    "length",
    "topology",
    "n_genes",
    "plasmid_score",
    "fdr",
    "conjugation_genes",
    "amr_genes",
]

PLASMID_ROWS = [
    ["S01_contig1", 45210, "No terminal repeats", 52, 0.9812, 0.0021, 3, 1],
    ["S01_contig7", 8104, "No terminal repeats", 9, 0.7130, 0.0450, 0, 0],
    ["S01_contig9", 3021, "No terminal repeats", 4, 0.5120, 0.1900, 0, 0],
]

VIRUS_COLUMNS = [
    "seq_name",
    "length",
    "topology",
    "coordinates",
    "n_genes",
    "genetic_code",
    "virus_score",
    "fdr",
    "n_hallmarks",
    "marker_enrichment",
    "taxonomy",
]

VIRUS_ROWS = [
    [
        "S01_contig3",
        32011,
        "DTR",
        "NA",
        44,
        11,
        0.9931,
        0.0010,
        5,
        12.4,
        "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota",
    ],
    [
        "S01_contig8",
        6120,
        "No terminal repeats",
        "NA",
        7,
        11,
        0.6402,
        0.0800,
        0,
        1.1,
        "Viruses",
    ],
]


def write_genomad(
    out_dir: Path,
    *,
    prefix: str = "S01",
    plasmid_columns: list[str] | None = None,
    plasmid_rows: list[list[object]] | None = None,
) -> Path:
    """Write ``<out>/<prefix>_summary/`` with a plasmid and a virus summary."""
    summary_dir = out_dir / f"{prefix}_summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    columns = plasmid_columns or PLASMID_COLUMNS
    rows = plasmid_rows if plasmid_rows is not None else PLASMID_ROWS
    pd.DataFrame(rows, columns=columns).to_csv(
        summary_dir / f"{prefix}_plasmid_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame(VIRUS_ROWS, columns=VIRUS_COLUMNS).to_csv(
        summary_dir / f"{prefix}_virus_summary.tsv", sep="\t", index=False
    )
    return summary_dir


@pytest.fixture
def genomad_out(tmp_path: Path) -> Path:
    """A geNomad output root with the summaries nested under ``S01_summary/``."""
    root = tmp_path / "genomad_out"
    write_genomad(root)
    return root


def test_genomad_plasmid_summary_is_read(genomad_out: Path) -> None:
    """kind='plasmid' reads the plasmid summary: three sequences, one hit each."""
    tdata = read_genomad(genomad_out, kind="plasmid")

    assert tdata.obs_names.tolist() == ["S01"]
    assert tdata.var_names.tolist() == ["S01_contig1", "S01_contig7", "S01_contig9"]
    assert tdata.X.loc["S01"].tolist() == [1.0, 1.0, 1.0]
    assert tdata.assay_type == "plasmid"
    assert tdata.name == "geNomad plasmids"


def test_genomad_virus_summary_is_read(genomad_out: Path) -> None:
    """kind='virus' reads the matching virus summary instead."""
    tdata = read_genomad(genomad_out, kind="virus")

    assert tdata.obs_names.tolist() == ["S01"]
    assert tdata.var_names.tolist() == ["S01_contig3", "S01_contig8"]
    assert tdata.assay_type == "virus"
    assert tdata.var.loc["S01_contig3", "virus_score"] == pytest.approx(0.9931)
    assert tdata.var.loc["S01_contig3", "n_hallmarks"] == 5


def test_genomad_var_carries_the_plasmid_annotation(genomad_out: Path) -> None:
    """Score, FDR, length, topology, gene counts and the AMR count all reach var."""
    tdata = read_genomad(genomad_out, kind="plasmid")

    row = tdata.var.loc["S01_contig1"]
    assert row["plasmid_score"] == pytest.approx(0.9812)
    assert row["fdr"] == pytest.approx(0.0021)
    assert row["length"] == 45210
    assert row["topology"] == "No terminal repeats"
    assert row["n_genes"] == 52
    assert row["conjugation_genes"] == 3
    assert row["amr_genes"] == 1

    assert tdata.var.loc["S01_contig9", "amr_genes"] == 0
    assert tdata.var.loc["S01_contig9", "plasmid_score"] == pytest.approx(0.5120)


def test_genomad_min_score_drops_low_confidence_predictions(genomad_out: Path) -> None:
    """At 0.75 only the 0.98 plasmid survives; 0.71 and 0.51 are gone."""
    tdata = read_genomad(genomad_out, kind="plasmid", min_score=0.75)

    assert tdata.var_names.tolist() == ["S01_contig1"]


def test_genomad_max_fdr_drops_high_fdr_predictions(genomad_out: Path) -> None:
    """At an FDR ceiling of 0.05 the 0.19 prediction goes and the other two stay."""
    tdata = read_genomad(genomad_out, kind="plasmid", max_fdr=0.05)

    assert tdata.var_names.tolist() == ["S01_contig1", "S01_contig7"]


def test_genomad_filtering_everything_away_raises(genomad_out: Path) -> None:
    """When no prediction survives, the error repeats both thresholds back."""
    with pytest.raises(ValidationError, match=r"min_score=0.999, max_fdr=None"):
        read_genomad(genomad_out, kind="plasmid", min_score=0.999)

    with pytest.raises(ValidationError, match="no plasmid prediction survives the filters"):
        read_genomad(genomad_out, kind="plasmid", max_fdr=0.0)


def test_genomad_min_score_without_a_score_column_explains_why(tmp_path: Path) -> None:
    """A summary with no score column cannot be thresholded, and the message says so."""
    root = tmp_path / "genomad_out"
    write_genomad(
        root,
        plasmid_columns=["seq_name", "length", "topology", "n_genes", "fdr"],
        plasmid_rows=[["S01_contig1", 45210, "No terminal repeats", 52, 0.0021]],
    )

    with pytest.raises(ValidationError) as excinfo:
        read_genomad(root, kind="plasmid", min_score=0.5)

    message = str(excinfo.value)
    assert "the summary has no score column" in message
    assert "seq_name" in message


def test_genomad_chunked_streams_annotations_and_filters(genomad_out: Path) -> None:
    chunks = list(read_genomad_chunked(genomad_out, kind="plasmid", chunksize=2, min_score=0.7))

    assert [len(chunk) for chunk in chunks] == [2]
    assert {"sample", "sequence", "plasmid_score", "fdr", "amr_genes"} <= set(chunks[0].columns)
    assert chunks[0]["sequence"].tolist() == ["S01_contig1", "S01_contig7"]
    assert chunks[0]["plasmid_score"].tolist() == pytest.approx([0.9812, 0.7130])
    assert chunks[0].attrs["kind"] == "plasmid"
    assert chunks[0].attrs["chunksize"] == 2


def test_genomad_chunked_rejects_malformed_numeric_metric(tmp_path: Path) -> None:
    summary = write_genomad(
        tmp_path, prefix="S01", plasmid_rows=[["c1", 100, "DTR", 1, "bad", 0.1, 0, 0]]
    )
    with pytest.raises(ParserError, match=r"plasmid_score.*non-numeric"):
        list(read_genomad_chunked(summary / "S01_plasmid_summary.tsv", chunksize=1))


@pytest.mark.parametrize("kind", ["phage", "prophage", "plasmids", ""])
def test_genomad_invalid_kind_raises(genomad_out: Path, kind: str) -> None:
    """Only the two documented kinds are accepted."""
    with pytest.raises(ValidationError, match="kind must be 'plasmid' or 'virus'"):
        read_genomad(genomad_out, kind=kind)  # type: ignore[arg-type]


def test_genomad_finds_the_nested_summary_directory(tmp_path: Path) -> None:
    """geNomad nests its summaries, so the output root is searched recursively."""
    root = tmp_path / "genomad_out"
    summary_dir = write_genomad(root)

    tdata = read_genomad(root, kind="plasmid")
    direct = read_genomad(summary_dir / "S01_plasmid_summary.tsv")

    assert summary_dir.name == "S01_summary"
    pd.testing.assert_frame_equal(tdata.X, direct.X)
    assert direct.obs_names.tolist() == ["S01"]


def test_genomad_missing_summary_raises_file_not_found(tmp_path: Path) -> None:
    """A directory with no summary names the pattern that was looked for."""
    empty = tmp_path / "genomad_out"
    empty.mkdir()

    with pytest.raises(FileNotFoundError, match=r"no \*_plasmid_summary.tsv found under"):
        read_genomad(empty, kind="plasmid")


def test_genomad_records_provenance(genomad_out: Path) -> None:
    """A 'io.read_genomad' step records the kind and both thresholds."""
    tdata = read_genomad(genomad_out, kind="plasmid", min_score=0.6, max_fdr=0.05)

    record = tdata.provenance[-1]
    assert record.operation == "io.read_genomad"
    assert record.parameters["kind"] == "plasmid"
    assert record.parameters["min_score"] == 0.6
    assert record.parameters["max_fdr"] == 0.05
    assert Path(record.inputs[0]).name == "S01_plasmid_summary.tsv"
    assert record.notes == "1 sample(s) x 2 plasmid(s)"


# --------------------------------------------------------------------------- #
# Public surface
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    ("module", "reader"),
    [
        ("thetaverse.arg", "read_abricate"),
        ("thetaverse.arg", "read_amrfinderplus"),
        ("thetaverse.arg", "read_deeparg"),
        ("thetaverse.arg", "read_fargene"),
        ("thetaverse.arg", "read_arg_reports"),
        ("thetaverse.arg._argtools", "read_arg_reports_chunked"),
        ("thetaverse.enzyme", "read_kofamscan"),
    ],
)
def test_every_reader_is_exported_and_reachable_from_its_task_home(
    module: str, reader: str
) -> None:
    """Each reader is exported from the task package that now physically owns it."""
    namespace = importlib.import_module(module)
    assert reader in namespace.__all__
    assert callable(getattr(namespace, reader))
