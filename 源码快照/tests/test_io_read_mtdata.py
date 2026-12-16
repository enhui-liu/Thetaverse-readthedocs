"""Tests for :func:`thetaverse.io._read_mtdata.read_mtdata`.

The fixtures write, into one shared directory, the tables the seven annotation
workflows emit — ``card_hits.tsv``, ``dbcan_hits.tsv``, ``eggnog_hits.tsv``,
``vfdb_hits.tsv``, ``plasmidfinder_hits.tsv``, ``gtdbtk.bac120.summary.tsv``
and ``bakta_merged.tsv``. A shared directory is the interesting case: the
per-tool readers all accept a broad ``*_hits.tsv`` fallback when pointed at
their own output directory, so the scan has to be tool-specific or CARD ends up
reading VFDB's hits.

Documented behaviour pinned here: **an empty directory yields an empty mtdata**
(no assays, no error) unless ``strict=True``.

Nothing here shells out, touches the network, or writes outside ``tmp_path``.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.core.muthetadata import MuThetaData
from thetaverse.core.thetadata import SparseThetaData
from thetaverse.io._read_mtdata import TOOL_TDATA_NAMES, available_tools, read_mtdata
from thetaverse.mag import read_ani_table, read_mag_assignments, read_mag_quality

# --------------------------------------------------------------------------- #
# Fixtures: one file per workflow, in the byte layout each workflow writes
# --------------------------------------------------------------------------- #

#: Every fixture below describes the same three samples, so a mtdata built
#: from any subset of the tools shares one sample space.
SAMPLES = ("s1", "s2", "s3")


def write_card(directory: Path) -> Path:
    """Write ``card_hits.tsv``: one row per RGI hit, sample column prepended."""
    frame = pd.DataFrame(
        [
            (
                "s1",
                "/raw/s1.txt",
                "s1_1",
                "Perfect",
                "tetM",
                "3000186",
                "tetracycline antibiotic",
                "antibiotic target protection",
            ),
            (
                "s1",
                "/raw/s1.txt",
                "s1_2",
                "Strict",
                "tetM",
                "3000186",
                "tetracycline antibiotic",
                "antibiotic target protection",
            ),
            (
                "s1",
                "/raw/s1.txt",
                "s1_3",
                "Perfect",
                "acrB",
                "3000216",
                "fluoroquinolone antibiotic",
                "antibiotic efflux",
            ),
            (
                "s2",
                "/raw/s2.txt",
                "s2_1",
                "Perfect",
                "acrB",
                "3000216",
                "fluoroquinolone antibiotic",
                "antibiotic efflux",
            ),
        ],
        columns=[
            "sample",
            "source_file",
            "ORF_ID",
            "Cut_Off",
            "Best_Hit_ARO",
            "ARO",
            "Drug Class",
            "Resistance Mechanism",
        ],
    )
    path = directory / "card_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def write_dbcan(directory: Path) -> Path:
    """Write ``dbcan_hits.tsv``: one row per (sample, query, family, tool)."""
    frame = pd.DataFrame(
        [
            ("s1", "s1_00001", "GH13", "GH", "overview", "/runs/s1/overview.tsv"),
            ("s1", "s1_00002", "GH13", "GH", "hmmer", "/runs/s1/hmmer.out"),
            ("s1", "s1_00003", "GT2", "GT", "diamond", "/runs/s1/diamond.out"),
            ("s2", "s2_00001", "PL1", "PL", "overview", "/runs/s2/overview.tsv"),
        ],
        columns=["sample", "query", "family", "class", "tool", "source_file"],
    )
    path = directory / "dbcan_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def write_emapper(directory: Path) -> Path:
    """Write ``eggnog_hits.tsv``: one row per annotated query, COG letters joined."""
    frame = pd.DataFrame(
        [
            ("s1", "s1_00001", "J", "/runs/s1.emapper.annotations"),
            ("s1", "s1_00002", "EG", "/runs/s1.emapper.annotations"),
            ("s2", "s2_00001", "J", "/runs/s2.emapper.annotations"),
            ("s2", "s2_00002", "S", "/runs/s2.emapper.annotations"),
        ],
        columns=["sample", "query", "COG_category", "source_file"],
    )
    path = directory / "eggnog_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def write_vfdb(directory: Path) -> Path:
    """Write ``vfdb_hits.tsv``: one row per VFDB alignment, with its category."""
    frame = pd.DataFrame(
        [
            ("s1", "s1_00001", "VF0001", "Adherence", "fimA"),
            ("s1", "s1_00002", "VF0002", "Adherence", "fimH"),
            ("s1", "s1_00003", "VF0100", "Toxin", "hlyA"),
            ("s2", "s2_00001", "VF0100", "Toxin", "hlyA"),
        ],
        columns=["sample", "query_id", "vf_id", "category", "gene"],
    )
    path = directory / "vfdb_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def write_plasmidfinder(directory: Path) -> Path:
    """Write ``plasmidfinder_hits.tsv``: one row per replicon hit."""
    frame = pd.DataFrame(
        [
            ("s1", "enterobacteriaceae", "IncFIB(AP001918)", 100.0, "contig1"),
            ("s1", "enterobacteriaceae", "IncX1", 95.5, "contig2"),
            ("s2", "enterobacteriaceae", "IncFIB(AP001918)", 88.0, "contig9"),
        ],
        columns=["sample", "database", "plasmid", "identity", "contig_name"],
    )
    path = directory / "plasmidfinder_hits.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


#: Bins are named after the samples they were assembled from, so the taxonomy
#: tdata shares the project's sample space.
_LINEAGES = {
    "s1": (
        "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis"
    ),
    "s2": (
        "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides uniformis"
    ),
    "s3": (
        "d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Oscillospirales;"
        "f__Ruminococcaceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii"
    ),
}


def write_gtdbtk(directory: Path, *, filename: str = "gtdbtk.bac120.summary.tsv") -> Path:
    """Write GTDB-Tk's ``classify_wf`` summary table."""
    frame = pd.DataFrame(
        [
            {
                "user_genome": sample,
                "classification": lineage,
                "closest_genome_reference": "GCF_000009925.1",
                "classification_method": "ANI/Placement",
                "msa_percent": "92.31",
                "note": "N/A",
                "warnings": "N/A",
            }
            for sample, lineage in _LINEAGES.items()
        ]
    )
    path = directory / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)
    return path


def write_bakta(directory: Path) -> Path:
    """Write ``bakta_merged.tsv``: one row per annotated feature, per bin."""
    rows = [
        ("s1", "CDS"),
        ("s1", "CDS"),
        ("s1", "CDS"),
        ("s1", "tRNA"),
        ("s2", "CDS"),
        ("s2", "CDS"),
        ("s2", "rRNA"),
        ("s3", "CDS"),
    ]
    frame = pd.DataFrame(rows, columns=["bin", "type"])
    frame["locus_tag"] = [f"L{i:04d}" for i in range(len(frame))]
    path = directory / "bakta_merged.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


#: Tool key -> the fixture writer for it, for tests that parametrise over tools.
WRITERS = {
    "card": write_card,
    "dbcan": write_dbcan,
    "emapper": write_emapper,
    "vfdb": write_vfdb,
    "plasmidfinder": write_plasmidfinder,
    "gtdbtk": write_gtdbtk,
    "bakta": write_bakta,
}


def write_all(directory: Path) -> None:
    """Write every workflow's output into one shared results directory."""
    for writer in WRITERS.values():
        writer(directory)


@pytest.fixture
def results(tmp_path: Path) -> Path:
    """A results directory holding all seven tools' output."""
    directory = tmp_path / "study1"
    directory.mkdir()
    write_all(directory)
    return directory


@pytest.fixture
def thetaverse_logs(caplog: pytest.LogCaptureFixture) -> Iterator[pytest.LogCaptureFixture]:
    """``caplog``, but able to see the ThetaVerse logger.

    :func:`thetaverse.core.logging.configure` sets ``propagate = False`` on the
    ``thetaverse`` logger, and any earlier test that called it leaves that in
    place for the rest of the session. Re-enabling propagation for the duration
    of the test is what lets ``caplog`` — a root handler — observe the records.
    """
    logger = logging.getLogger("thetaverse")
    previous = logger.propagate
    logger.propagate = True
    caplog.set_level(logging.INFO, logger="thetaverse")
    try:
        yield caplog
    finally:
        logger.propagate = previous


def metadata_frame() -> pd.DataFrame:
    """A study-level sample table covering every fixture sample."""
    return pd.DataFrame(
        {"treatment": ["control", "antibiotic", "control"], "day": [0, 7, 7]},
        index=pd.Index(list(SAMPLES), name="sample"),
    )


# --------------------------------------------------------------------------- #
# 1. A directory with several tools' output
# --------------------------------------------------------------------------- #


def test_reads_several_tools_into_one_project(tmp_path: Path) -> None:
    """Each tool that wrote output becomes a ThetaData under its canonical name."""
    directory = tmp_path / "study"
    directory.mkdir()
    write_card(directory)
    write_dbcan(directory)
    write_gtdbtk(directory)

    mtdata = read_mtdata(directory)

    assert isinstance(mtdata, MuThetaData)
    assert sorted(mtdata.tdata_names) == ["arg", "cazyme", "taxonomy"]
    assert mtdata.name == "study"


def test_read_mtdata_can_register_native_sparse_assays(tmp_path: Path) -> None:
    """The project reader can promote every discovered assay to CSR storage."""
    directory = tmp_path / "study"
    directory.mkdir()
    write_card(directory)
    write_dbcan(directory)

    mtdata = read_mtdata(directory, sparse=True)

    assert all(isinstance(tdata, SparseThetaData) for tdata in mtdata.assays.values())
    assert mtdata.provenance[-1].parameters["storage"] == "csr"
    assert mtdata["arg"].is_sparse
    assert mtdata["arg"].X.loc["s1", "tetM"] == 2.0


def test_read_mtdata_keeps_non_assay_mag_outputs_as_project_tables(tmp_path: Path) -> None:
    """MAG reports retain their row semantics instead of gaining dummy samples."""
    directory = tmp_path / "post-mag"
    directory.mkdir()
    quality = pd.DataFrame(
        {
            "genome": ["MAG1", "MAG2"],
            "completeness": [92.0, 61.0],
            "contamination": [1.5, 4.0],
            "genome_size": [1_200_000, 900_000],
        }
    )
    quality.to_csv(directory / "mag_quality.tsv", sep="\t", index=False)
    ani = pd.DataFrame(
        {
            "query": ["MAG1", "MAG2"],
            "reference": ["MAG2", "MAG1"],
            "ani": [99.2, 98.1],
            "matches": [100, 80],
            "fragments": [110, 90],
        }
    )
    ani.to_csv(directory / "ani.tsv", sep="\t", index=False)
    assignments = pd.DataFrame(
        {"mag_id": ["MAG1", "MAG2"], "reactors": ["R1,R2", "R2"], "count": [2, 1]}
    )
    assignments.to_csv(directory / "mag_assignments.tsv", sep="\t", index=False)

    mtdata = read_mtdata(
        directory,
        tools=["mag_quality", "ani", "mag_assignments"],
        sparse=True,
    )

    assert mtdata.tdata_names == []
    assert mtdata.table_names == ["mag_quality", "ani", "mag_assignments"]
    pd.testing.assert_frame_equal(
        mtdata.get_table("mag_quality"), read_mag_quality(directory / "mag_quality.tsv")
    )
    pd.testing.assert_frame_equal(mtdata.get_table("ani"), read_ani_table(directory / "ani.tsv"))
    pd.testing.assert_frame_equal(
        mtdata.get_table("mag_assignments"),
        read_mag_assignments(directory / "mag_assignments.tsv"),
        check_dtype=False,
    )
    assert mtdata.get_table("ani")["ani"].tolist() == [99.2, 98.1]
    assert mtdata.get_table("mag_assignments")["count"].tolist() == [2, 1]
    assert mtdata.samples == []
    assert mtdata.provenance[-1].parameters["assays"] == []
    assert mtdata.provenance[-1].parameters["tables"] == [
        "mag_quality",
        "ani",
        "mag_assignments",
    ]


#: Original annotation tools exercised by the shared ``results`` fixture.
_CORE_ANNOTATION_TOOLS = (
    "card",
    "dbcan",
    "emapper",
    "vfdb",
    "plasmidfinder",
    "gtdbtk",
    "bakta",
)


def test_all_seven_tools_are_found(results: Path) -> None:
    """A directory holding every workflow's output yields all seven assays."""
    mtdata = read_mtdata(results, tools=list(_CORE_ANNOTATION_TOOLS))

    expected = [TOOL_TDATA_NAMES[t] for t in _CORE_ANNOTATION_TOOLS]
    assert sorted(mtdata.tdata_names) == sorted(expected)
    # Full registry includes strain readers beyond the original seven.
    assert set(_CORE_ANNOTATION_TOOLS) <= set(available_tools())
    assert set(TOOL_TDATA_NAMES) == set(available_tools())


def test_assay_contents_come_from_the_right_tool(results: Path) -> None:
    """With every tool in one directory, no reader picks up another's file.

    The per-tool readers fall back to bare ``*_hits.tsv`` globs, so this is the
    test that would fail if the scan handed a directory to the reader instead of
    a tool-specific file.
    """
    mtdata = read_mtdata(results)

    assert set(mtdata["arg"].var_names) == {"tetM", "acrB"}
    assert set(mtdata["cazyme"].var_names) == {"GH13", "GT2", "PL1"}
    assert set(mtdata["vf"].var_names) == {"Adherence", "Toxin"}
    assert set(mtdata["plasmid"].var_names) == {"IncFIB(AP001918)", "IncX1"}
    assert set(mtdata["gene"].var_names) == {"CDS", "tRNA", "rRNA"}
    assert "J" in set(mtdata["cog"].var_names)
    assert "Bacteroidota" in set(mtdata["taxonomy"].var_names)


def test_counts_are_the_readers_own(results: Path) -> None:
    """Values match what the per-tool reader produces on its own."""
    mtdata = read_mtdata(results)

    assert mtdata["arg"].X.loc["s1", "tetM"] == 2.0
    assert mtdata["arg"].X.loc["s2", "tetM"] == 0.0
    assert mtdata["cazyme"].X.loc["s1", "GH13"] == 2.0
    assert mtdata["vf"].X.loc["s1", "Adherence"] == 2.0
    assert mtdata["gene"].X.loc["s1", "CDS"] == 3.0


def test_assays_carry_their_own_provenance(results: Path) -> None:
    """The reader's provenance survives registration on the MuThetaData."""
    mtdata = read_mtdata(results, tools=["card"])

    assert "io.read_card" in mtdata["arg"].provenance.operations()


def test_mtdata_discovers_humann_profiles_as_separate_assays(tmp_path: Path) -> None:
    """HUMAnN profile kinds enter a project without collapsing their units."""
    results = tmp_path / "humann"
    results.mkdir()
    frame = pd.DataFrame(
        {
            "# Pathway": ["PWY-1", "PWY-2", "UNMAPPED"],
            "s1": [0.4, 0.6, 0.0],
            "s2": [0.2, 0.8, 0.0],
        }
    )
    frame.to_csv(results / "cohort_pathabundance.tsv", sep="\t", index=False)

    mtdata = read_mtdata(results, tools=["humann_pathabundance"], sparse=True)

    assert mtdata.tdata_names == ["humann_pathabundance"]
    assay = mtdata["humann_pathabundance"]
    assert isinstance(assay, SparseThetaData)
    assert assay.assay_type == "pathway"
    assert assay.X.loc["s2", "PWY-2"] == 0.8
    assert "abundance" in assay.layers


def test_mtdata_combines_per_sample_humann_directory(tmp_path: Path) -> None:
    """A directory candidate preserves all per-sample HUMAnN files."""
    results = tmp_path / "humann"
    results.mkdir()
    for sample, values in (("s1", [0.4, 0.6]), ("s2", [0.2, 0.8])):
        frame = pd.DataFrame({"# Pathway": ["PWY-1", "PWY-2"], "Abundance": values})
        frame.to_csv(results / f"{sample}_pathabundance.tsv", sep="\t", index=False)

    mtdata = read_mtdata(results, tools=["humann_pathabundance"])

    assay = mtdata["humann_pathabundance"]
    assert assay.obs_names.tolist() == ["s1", "s2"]
    assert assay.X.loc["s1", "PWY-1"] == 0.4
    assert assay.X.loc["s2", "PWY-2"] == 0.8


# --------------------------------------------------------------------------- #
# 2. Absent tools are skipped
# --------------------------------------------------------------------------- #


def test_absent_tools_are_skipped(tmp_path: Path) -> None:
    """A study that ran two of the seven workflows loads without error."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)
    write_vfdb(directory)

    mtdata = read_mtdata(directory)

    assert sorted(mtdata.tdata_names) == ["arg", "vf"]
    assert "cazyme" not in mtdata
    assert "taxonomy" not in mtdata


def test_skipped_tools_are_logged(
    tmp_path: Path, thetaverse_logs: pytest.LogCaptureFixture
) -> None:
    """A skipped tool leaves a log line rather than passing silently."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)

    read_mtdata(directory)

    assert any("no dbcan output" in record.getMessage() for record in thetaverse_logs.records)


def test_present_but_malformed_output_is_not_skipped(tmp_path: Path) -> None:
    """A corrupt file is an error; only *absence* is skipped."""
    directory = tmp_path / "broken"
    directory.mkdir()
    (directory / "card_hits.tsv").write_text("nonsense\theader\n", encoding="utf-8")

    with pytest.raises(ParserError):
        read_mtdata(directory)


# --------------------------------------------------------------------------- #
# 3. strict=True
# --------------------------------------------------------------------------- #


def test_strict_raises_for_a_missing_tool(tmp_path: Path) -> None:
    """With strict=True a workflow that produced nothing is an error."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)

    with pytest.raises(FileNotFoundError) as excinfo:
        read_mtdata(directory, strict=True)

    assert "dbcan" in str(excinfo.value)


def test_strict_succeeds_when_every_requested_tool_is_present(tmp_path: Path) -> None:
    """strict=True only demands the tools that were actually requested."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)
    write_vfdb(directory)

    mtdata = read_mtdata(directory, tools=["card", "vfdb"], strict=True)

    assert sorted(mtdata.tdata_names) == ["arg", "vf"]


def test_strict_on_a_full_directory_reads_everything(results: Path) -> None:
    """Nothing is missing for the core annotation tools, so strict=True is fine."""
    mtdata = read_mtdata(results, tools=list(_CORE_ANNOTATION_TOOLS), strict=True)

    assert len(mtdata) == len(_CORE_ANNOTATION_TOOLS)


# --------------------------------------------------------------------------- #
# 4. Sample metadata
# --------------------------------------------------------------------------- #


def test_sample_metadata_is_synced_only_onto_sample_assays(results: Path) -> None:
    """MAG identifiers matching sample names do not imply shared covariates."""
    meta = metadata_frame()

    mtdata = read_mtdata(results, sample_metadata=meta)

    assert list(mtdata.sample_metadata.columns) == ["treatment", "day"]
    for name in mtdata.tdata_names:
        obs = mtdata[name].obs
        if mtdata[name].entity_type == "MAG":
            assert "treatment" not in obs.columns
            assert "day" not in obs.columns
            continue
        assert "treatment" in obs.columns, name
        assert "day" in obs.columns, name
        for sample in obs.index:
            assert obs.loc[sample, "treatment"] == meta.loc[sample, "treatment"]


def test_sample_metadata_alignment_survives_a_partial_assay(results: Path) -> None:
    """A ThetaData missing a sample is not given that sample's covariates."""
    mtdata = read_mtdata(results, sample_metadata=metadata_frame())

    # s3 has no CARD hits, so the arg tdata has no s3 row at all.
    assert "s3" not in mtdata["arg"].obs_names
    # Bakta rows are MAGs even when the fixture labels resemble sample IDs.
    assert mtdata["gene"].entity_type == "MAG"
    assert "treatment" not in mtdata["gene"].obs.columns
    assert mtdata.sample_metadata.loc["s3", "treatment"] == "control"


def test_without_metadata_no_covariates_are_added(results: Path) -> None:
    """Omitting sample_metadata leaves the mtdata table empty."""
    mtdata = read_mtdata(results)

    assert mtdata.sample_metadata.empty
    assert "treatment" not in mtdata["arg"].obs.columns


def test_metadata_is_synced_even_onto_an_empty_mtdata(tmp_path: Path) -> None:
    """No assays to broadcast onto, but the mtdata table is still attached."""
    directory = tmp_path / "empty"
    directory.mkdir()

    mtdata = read_mtdata(directory, sample_metadata=metadata_frame())

    assert len(mtdata) == 0
    assert list(mtdata.sample_metadata.index) == list(SAMPLES)


# --------------------------------------------------------------------------- #
# 5. The tools= filter
# --------------------------------------------------------------------------- #


def test_tools_filter_restricts_the_scan(results: Path) -> None:
    """Only the requested tools are read, even though all seven are present."""
    mtdata = read_mtdata(results, tools=["card", "gtdbtk"])

    assert sorted(mtdata.tdata_names) == ["arg", "taxonomy"]


def test_tools_filter_ignores_the_order_given(results: Path) -> None:
    """Assays are read in registry order however the caller lists them."""
    mtdata = read_mtdata(results, tools=["gtdbtk", "card"])

    assert mtdata.tdata_names == ["arg", "taxonomy"]


def test_tools_filter_deduplicates(results: Path) -> None:
    """A repeated tool is read once, not twice into the same tdata name."""
    mtdata = read_mtdata(results, tools=["card", "card"])

    assert mtdata.tdata_names == ["arg"]


def test_tools_filter_may_select_an_absent_tool(tmp_path: Path) -> None:
    """Requesting a tool that did not run still skips it when strict is false."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)

    mtdata = read_mtdata(directory, tools=["card", "bakta"])

    assert mtdata.tdata_names == ["arg"]


def test_unknown_tool_raises(results: Path) -> None:
    """A typo shrinks the mtdata silently unless it is rejected."""
    with pytest.raises(ValidationError) as excinfo:
        read_mtdata(results, tools=["card", "kraken"])

    assert "kraken" in str(excinfo.value)


def test_a_bare_string_is_rejected(results: Path) -> None:
    """``tools="card"`` would iterate characters; it is refused instead."""
    with pytest.raises(ValidationError):
        read_mtdata(results, tools="card")  # type: ignore[arg-type]


def test_empty_tools_selection_reads_nothing(results: Path) -> None:
    """An empty selection is honoured rather than treated as "all"."""
    mtdata = read_mtdata(results, tools=[])

    assert mtdata.tdata_names == []


# --------------------------------------------------------------------------- #
# 6. Empty and missing directories
# --------------------------------------------------------------------------- #


def test_empty_directory_yields_an_empty_mtdata(tmp_path: Path) -> None:
    """Documented choice: an empty directory is not an error, it is 0 assays."""
    directory = tmp_path / "nothing"
    directory.mkdir()

    mtdata = read_mtdata(directory)

    assert isinstance(mtdata, MuThetaData)
    assert mtdata.tdata_names == []
    assert len(mtdata) == 0
    assert mtdata.samples == []
    assert mtdata.name == "nothing"


def test_directory_of_unrelated_files_yields_an_empty_mtdata(tmp_path: Path) -> None:
    """Files that belong to no supported tool are ignored, not guessed at."""
    directory = tmp_path / "unrelated"
    directory.mkdir()
    (directory / "notes.txt").write_text("nothing to see\n", encoding="utf-8")
    (directory / "kraken_report.tsv").write_text("a\tb\n1\t2\n", encoding="utf-8")

    mtdata = read_mtdata(directory)

    assert mtdata.tdata_names == []


def test_card_mechanism_filename_is_not_misdetected_as_ani(tmp_path: Path) -> None:
    """ANI discovery must not match the ``ani`` substring in ``mechanism``."""
    directory = tmp_path / "false-positive"
    directory.mkdir()
    (directory / "card_mechanism_counts.tsv").write_text(
        "sample\tmechanism\tcount\ns1\tantibiotic target protection\t1\n",
        encoding="utf-8",
    )

    mtdata = read_mtdata(directory, tools=["ani"])

    assert mtdata.tdata_names == []


def test_empty_directory_warns(tmp_path: Path, thetaverse_logs: pytest.LogCaptureFixture) -> None:
    """The empty result is loud enough to notice."""
    directory = tmp_path / "nothing"
    directory.mkdir()

    read_mtdata(directory)

    warnings = [r for r in thetaverse_logs.records if r.levelno == logging.WARNING]
    assert any("no recognised tool output" in r.getMessage() for r in warnings)


def test_empty_directory_raises_under_strict(tmp_path: Path) -> None:
    """strict=True is how a caller turns "nothing found" into an error."""
    directory = tmp_path / "nothing"
    directory.mkdir()

    with pytest.raises(FileNotFoundError):
        read_mtdata(directory, strict=True)


def test_missing_directory_always_raises(tmp_path: Path) -> None:
    """A wrong path is an error whatever strict says."""
    missing = tmp_path / "does_not_exist"

    with pytest.raises(FileNotFoundError):
        read_mtdata(missing)
    with pytest.raises(FileNotFoundError):
        read_mtdata(missing, strict=False)


def test_a_file_instead_of_a_directory_raises(tmp_path: Path) -> None:
    """read_mtdata scans directories; a single file belongs to a per-tool reader."""
    path = tmp_path / "card_hits.tsv"
    write_card(tmp_path)

    with pytest.raises(FileNotFoundError) as excinfo:
        read_mtdata(path)

    assert "directory" in str(excinfo.value)


# --------------------------------------------------------------------------- #
# 7. Layout, naming and provenance
# --------------------------------------------------------------------------- #


def test_output_in_a_subdirectory_is_found(tmp_path: Path) -> None:
    """Per-tool subdirectories are the layout the workflows produce by default."""
    directory = tmp_path / "study"
    (directory / "card").mkdir(parents=True)
    (directory / "gtdbtk" / "classify").mkdir(parents=True)
    write_card(directory / "card")
    write_gtdbtk(directory / "gtdbtk" / "classify")

    mtdata = read_mtdata(directory)

    assert sorted(mtdata.tdata_names) == ["arg", "taxonomy"]


def test_explicit_name_overrides_the_directory_name(results: Path) -> None:
    """``name`` labels the mtdata; the directory name is only the default."""
    mtdata = read_mtdata(results, name="cohort-A")

    assert mtdata.name == "cohort-A"


def test_provenance_records_the_scan(results: Path) -> None:
    """The mtdata log says what was looked for, what was found and what wasn't."""
    mtdata = read_mtdata(results, tools=["card", "dbcan"])

    records = [r for r in mtdata.provenance if r.operation == "io.read_mtdata"]
    assert len(records) == 1
    parameters = records[0].to_dict()["parameters"]
    assert parameters["directory"] == str(results)
    assert parameters["tools_requested"] == ["card", "dbcan"]
    assert parameters["tools_found"] == ["card", "dbcan"]
    assert parameters["tools_missing"] == []
    assert parameters["strict"] is False


def test_provenance_records_missing_tools(tmp_path: Path) -> None:
    """A skipped tool is named in the record, not merely absent from it."""
    directory = tmp_path / "partial"
    directory.mkdir()
    write_card(directory)

    mtdata = read_mtdata(directory)

    record = next(r for r in mtdata.provenance if r.operation == "io.read_mtdata")
    parameters = record.to_dict()["parameters"]
    assert parameters["tools_found"] == ["card"]
    assert "dbcan" in parameters["tools_missing"]
    assert "gtdbtk" in parameters["tools_missing"]


def test_full_provenance_spans_project_and_assays(results: Path) -> None:
    """Reader-level and mtdata-level records end up in one table."""
    mtdata = read_mtdata(results, tools=["card"])

    operations = set(mtdata.full_provenance()["operation"])
    assert {"io.read_mtdata", "io.read_card"} <= operations


# --------------------------------------------------------------------------- #
# 8. Count-matrix inputs (a workflow that wrote only its summaries)
# --------------------------------------------------------------------------- #


def test_wide_count_matrices_are_read_when_hits_are_absent(tmp_path: Path) -> None:
    """A study keeping only the pivoted matrices still loads."""
    directory = tmp_path / "counts_only"
    directory.mkdir()
    # ``build_matrix(...).to_csv(path, sep="\t")``: the sample names land in an
    # unnamed leading column, which is how the readers tell wide from long.
    pd.DataFrame([[2, 1], [0, 1]], index=["s1", "s2"], columns=["tetM", "acrB"]).to_csv(
        directory / "card_gene_counts.tsv", sep="\t"
    )
    pd.DataFrame([[2, 1], [0, 1]], index=["s1", "s2"], columns=["GH13", "GT2"]).to_csv(
        directory / "dbcan_family_counts.tsv", sep="\t"
    )

    mtdata = read_mtdata(directory)

    assert sorted(mtdata.tdata_names) == ["arg", "cazyme"]
    assert mtdata["arg"].X.loc["s1", "tetM"] == 2.0
    assert mtdata["cazyme"].X.loc["s2", "GT2"] == 1.0


def test_hits_are_preferred_over_count_matrices(tmp_path: Path) -> None:
    """The richest table wins when a workflow wrote both."""
    directory = tmp_path / "both"
    directory.mkdir()
    write_card(directory)
    # A deliberately contradictory matrix: if it were read, tetM would be 99.
    pd.DataFrame([[99, 99]], index=["s1"], columns=["tetM", "acrB"]).to_csv(
        directory / "card_gene_counts.tsv", sep="\t"
    )

    mtdata = read_mtdata(directory)

    assert mtdata["arg"].X.loc["s1", "tetM"] == 2.0
