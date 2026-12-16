"""Public reader registry for annotation-tool output.

Built-in tools register at import time. Third-party packages can call
:func:`register_reader` or declare an entry point under
``thetaverse.readers`` (see :mod:`thetaverse.core.plugins`).
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Any, Literal

from ..core.registry import Registry

__all__ = [
    "ReaderCandidate",
    "ReaderSpec",
    "READERS",
    "register_reader",
    "get_reader",
    "list_readers",
    "unregister_reader",
    "ensure_builtin_readers",
]


@dataclass(frozen=True)
class ReaderCandidate:
    """One file shape a tool may have written, and how to read it."""

    pattern: str
    kwargs: Mapping[str, Any] = field(default_factory=dict)
    directory: bool = False


@dataclass(frozen=True)
class ReaderSpec:
    """How to find, read and register one tool's output on a MuThetaData.

    ``output_kind="assay"`` (the default) requires the callable to return a
    :class:`~thetaverse.core.ThetaData` and registers it under
    ``MuThetaData.assays``. ``output_kind="table"`` requires a pandas
    :class:`~pandas.DataFrame` and registers it under ``MuThetaData.tables``;
    this is the right contract for pairwise or per-genome reports without a
    sample axis.
    """

    name: str
    tdata: str
    reader: Callable[..., Any]
    candidates: tuple[ReaderCandidate, ...]
    assay_type: str | None = None
    description: str = ""
    output_kind: Literal["assay", "table"] = "assay"

    def __post_init__(self) -> None:
        """Reject registry entries whose result cannot be placed safely."""
        if self.output_kind not in {"assay", "table"}:
            raise ValueError(
                f"ReaderSpec.output_kind must be 'assay' or 'table', got {self.output_kind!r}"
            )


READERS: Registry[ReaderSpec] = Registry("reader")

_BUILTINS_LOADED = False


def register_reader(
    spec: ReaderSpec,
    *,
    overwrite: bool = False,
) -> ReaderSpec:
    """Register a project-level reader under ``spec.name``."""
    return READERS.register(spec.name, spec, overwrite=overwrite)


def get_reader(name: str) -> ReaderSpec:
    """Return a registered reader spec."""
    ensure_builtin_readers()
    return READERS.require(name)


def list_readers() -> list[str]:
    """Return registered reader names in registration order."""
    ensure_builtin_readers()
    return READERS.names()


def unregister_reader(name: str) -> None:
    """Remove a reader (mainly for tests)."""
    if name in READERS:
        del READERS[name]


def ensure_builtin_readers() -> None:
    """Idempotently register the built-in annotation readers."""
    global _BUILTINS_LOADED
    if _BUILTINS_LOADED and READERS:
        return
    _register_builtins()
    _BUILTINS_LOADED = True
    # Third-party plugins after builtins so they can overwrite with overwrite=.
    try:
        from ..core.plugins import READER_GROUP, load_entry_points

        load_entry_points(READER_GROUP)
    except Exception:  # pragma: no cover - never block import
        pass


def _register_builtins() -> None:
    # Local imports keep the registry module light for architecture tests.
    from ..arg._card import read_card
    from ..arg._vfdb import read_vfdb
    from ..enzyme._dbcan import read_dbcan
    from ..enzyme._emapper import read_emapper
    from ..enzyme._humann import read_humann
    from ..mag._bakta import read_bakta
    from ..mag._mags import (
        read_ani_table,
        read_gene_tpm,
        read_mag_assignments,
        read_mag_quality,
    )
    from ..mag._profiling import read_coverm
    from ..plasmid._plasmidfinder import read_plasmidfinder
    from ..strain._strain_io import read_instrain, read_strainscan
    from ..taxonomy._gtdbtk import read_gtdbtk
    from ..taxonomy._metaphlan import read_metaphlan

    def _read_gene_tpm_tdata(path, **kwargs):
        return read_gene_tpm(path, as_tdata=True, **kwargs)

    def _read_mag_quality_table(path, **kwargs):
        """Read the canonical MAG quality table without inventing a sample axis."""
        return read_mag_quality(path, **{k: v for k, v in kwargs.items() if k in {"sep"}})

    def _read_ani_table(path, **kwargs):
        """Read pairwise ANI rows as a project table, preserving missingness."""
        return read_ani_table(path, **{k: v for k, v in kwargs.items() if k in {"sep"}})

    def _read_assignments_table(path, **kwargs):
        """Read MAG membership rows without turning genomes into fake features."""
        return read_mag_assignments(path, **{k: v for k, v in kwargs.items() if k in {"sep"}})

    builtins: list[ReaderSpec] = [
        ReaderSpec(
            name="card",
            tdata="arg",
            assay_type="arg",
            reader=read_card,
            description="CARD/RGI resistance gene tables",
            candidates=(
                ReaderCandidate("*card_hits.tsv"),
                ReaderCandidate("*card_gene_counts.tsv"),
                ReaderCandidate("*card_drug_class_counts.tsv", {"level": "drug_class"}),
                ReaderCandidate("*card_counts.tsv", {"level": "drug_class"}),
                ReaderCandidate("*card_mechanism_counts.tsv", {"level": "mechanism"}),
            ),
        ),
        ReaderSpec(
            name="dbcan",
            tdata="cazyme",
            assay_type="cazyme",
            reader=read_dbcan,
            description="dbCAN CAZyme tables",
            candidates=(
                ReaderCandidate("*dbcan_hits.tsv"),
                ReaderCandidate("*dbcan_family_counts.tsv"),
                ReaderCandidate("*dbcan_family_counts_long.tsv"),
                ReaderCandidate("*dbcan_counts.tsv"),
                ReaderCandidate("*dbcan_class_counts.tsv", {"level": "class"}),
                ReaderCandidate("*dbcan_class_counts_long.tsv", {"level": "class"}),
            ),
        ),
        ReaderSpec(
            name="emapper",
            tdata="cog",
            assay_type="cog",
            reader=read_emapper,
            description="eggNOG-mapper COG tables",
            candidates=(
                ReaderCandidate("*eggnog_hits.tsv"),
                ReaderCandidate("*eggnog_cog_counts.tsv"),
                ReaderCandidate("*eggnog_cog_counts_long.tsv"),
                ReaderCandidate("*eggnog_counts.tsv"),
            ),
        ),
        ReaderSpec(
            name="vfdb",
            tdata="vf",
            assay_type="vf",
            reader=read_vfdb,
            description="VFDB virulence factor tables",
            candidates=(
                ReaderCandidate("*vfdb_hits.tsv"),
                ReaderCandidate("*vfdb_category_counts.tsv"),
                ReaderCandidate("*vfdb_category_counts_long.tsv"),
                ReaderCandidate("*vfdb_counts.tsv"),
                ReaderCandidate("*.vfdb.m8", {"table": "raw"}, directory=True),
            ),
        ),
        ReaderSpec(
            name="plasmidfinder",
            tdata="plasmid",
            assay_type="plasmid",
            reader=read_plasmidfinder,
            description="PlasmidFinder replicon tables",
            candidates=(
                ReaderCandidate("*plasmidfinder_hits.tsv"),
                ReaderCandidate("*plasmidfinder_plasmid_counts.tsv"),
                ReaderCandidate("*plasmidfinder_plasmid_counts_long.tsv"),
                ReaderCandidate("*plasmidfinder_counts.tsv"),
            ),
        ),
        ReaderSpec(
            name="gtdbtk",
            tdata="taxonomy",
            assay_type="taxonomy",
            reader=read_gtdbtk,
            description="GTDB-Tk classify summaries",
            candidates=(
                ReaderCandidate("gtdbtk.bac120.summary.tsv"),
                ReaderCandidate("gtdbtk.ar53.summary.tsv"),
                ReaderCandidate("gtdbtk.*.summary.tsv"),
                ReaderCandidate("classify/gtdbtk.*.summary.tsv"),
                ReaderCandidate("**/gtdbtk.*.summary.tsv"),
                ReaderCandidate("*gtdbtk*summary*.tsv"),
                ReaderCandidate("*gtdbtk*normalized*.tsv"),
            ),
        ),
        ReaderSpec(
            name="bakta",
            tdata="gene",
            assay_type="gene",
            reader=read_bakta,
            description="Bakta merged feature tables",
            candidates=(
                ReaderCandidate("*bakta_merged.tsv"),
                ReaderCandidate("*bakta*merged*.tsv"),
            ),
        ),
        ReaderSpec(
            name="instrain",
            tdata="instrain",
            assay_type="strain",
            reader=read_instrain,
            description="inStrain genome profile / compare tables",
            candidates=(
                ReaderCandidate("*genome_info*.tsv"),
                ReaderCandidate("*instrain*profile*.tsv"),
                ReaderCandidate("*comparisonsTable*.tsv", {"kind": "compare"}),
                ReaderCandidate("*instrain*compare*.tsv", {"kind": "compare"}),
            ),
        ),
        ReaderSpec(
            name="strainscan",
            tdata="strainscan",
            assay_type="strain",
            reader=read_strainscan,
            description="StrainScan abundance tables",
            candidates=(
                ReaderCandidate("*strainscan*.tsv"),
                ReaderCandidate("*strain*abundance*.tsv"),
            ),
        ),
        ReaderSpec(
            name="metaphlan",
            tdata="metaphlan",
            assay_type="strain",
            reader=read_metaphlan,
            description="MetaPhlAn profile (SGB/strain level by default)",
            candidates=(
                ReaderCandidate("*metaphlan*.tsv"),
                ReaderCandidate("*_profile.tsv"),
            ),
        ),
        ReaderSpec(
            name="coverm",
            tdata="coverm",
            assay_type="coverage",
            reader=read_coverm,
            description="CoverM contig/genome coverage tables",
            candidates=(
                ReaderCandidate("*coverm*"),
                ReaderCandidate("*relative_abundance*"),
            ),
        ),
        # post-MAG intermediates (project-discoverable)
        ReaderSpec(
            name="mag_quality",
            tdata="mag_quality",
            reader=_read_mag_quality_table,
            output_kind="table",
            description="MAG quality table (completeness/contamination)",
            candidates=(
                ReaderCandidate("*mag_quality*.tsv"),
                ReaderCandidate("quality_report.tsv"),
                ReaderCandidate("*quality*.tsv"),
            ),
        ),
        ReaderSpec(
            name="ani",
            tdata="ani",
            reader=_read_ani_table,
            output_kind="table",
            description="FastANI / pyfastani pairwise hits",
            candidates=(
                ReaderCandidate("*ani.tsv"),
                ReaderCandidate("*ani_*.tsv"),
                ReaderCandidate("*fastani*"),
                ReaderCandidate("*pyfastani*"),
            ),
        ),
        ReaderSpec(
            name="mag_assignments",
            tdata="mag_assignments",
            reader=_read_assignments_table,
            output_kind="table",
            description="MAG reactor / cohort assignment table",
            candidates=(
                ReaderCandidate("mag_assignments.tsv"),
                ReaderCandidate("*assignment*.tsv"),
            ),
        ),
        ReaderSpec(
            name="gene_tpm",
            tdata="gene_tpm",
            assay_type="feature",
            reader=_read_gene_tpm_tdata,
            description="Gene × sample TPM matrix",
            candidates=(
                ReaderCandidate("gene_tpm.tsv"),
                ReaderCandidate("*gene*tpm*.tsv"),
                ReaderCandidate("summary_ID_tpm.tsv"),
            ),
        ),
        ReaderSpec(
            name="humann_genefamilies",
            tdata="humann_genefamilies",
            assay_type="gene",
            reader=read_humann,
            description="HUMAnN gene-family abundance profiles",
            candidates=(
                ReaderCandidate(
                    "**/*genefamilies.tsv*",
                    {"table": "genefamilies"},
                    directory=True,
                ),
                ReaderCandidate("**/*genefamilies.tsv*", {"table": "genefamilies"}),
            ),
        ),
        ReaderSpec(
            name="humann_pathabundance",
            tdata="humann_pathabundance",
            assay_type="pathway",
            reader=read_humann,
            description="HUMAnN pathway abundance profiles",
            candidates=(
                ReaderCandidate(
                    "**/*pathabundance.tsv*",
                    {"table": "pathabundance"},
                    directory=True,
                ),
                ReaderCandidate("**/*pathabundance.tsv*", {"table": "pathabundance"}),
            ),
        ),
        ReaderSpec(
            name="humann_pathcoverage",
            tdata="humann_pathcoverage",
            assay_type="pathway",
            reader=read_humann,
            description="HUMAnN pathway coverage profiles",
            candidates=(
                ReaderCandidate(
                    "**/*pathcoverage.tsv*",
                    {"table": "pathcoverage"},
                    directory=True,
                ),
                ReaderCandidate("**/*pathcoverage.tsv*", {"table": "pathcoverage"}),
            ),
        ),
    ]
    for spec in builtins:
        READERS.register(spec.name, spec, overwrite=True)
