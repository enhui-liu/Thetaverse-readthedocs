"""Stable column contracts for intermediate post-MAG tables.

Readers in :mod:`thetaverse.io` normalize tool- or pipeline-specific dumps
onto these names. Pure analysis transforms (:mod:`thetaverse.diversity` and friends) should prefer these
contracts so examples never invent ad-hoc column aliases.
"""

from __future__ import annotations

from typing import Final

__all__ = [
    "ANI_COLUMNS",
    "QUALITY_COLUMNS",
    "ASSIGNMENT_COLUMNS",
    "KEGG_HIT_COLUMNS",
    "GENE_TPM_INDEX",
    "STANDALONE_READERS",
    "MTDATA_DISCOVERABLE_READERS",
]

#: pyfastani / FastANI-style pairwise hits (after :func:`thetaverse.mag.read_ani_table`).
ANI_COLUMNS: Final[tuple[str, ...]] = (
    "query",
    "reference",
    "ani",
    "matches",
    "fragments",
)

#: CheckM / CheckM2-style MAG quality (after :func:`thetaverse.mag.read_mag_quality`).
QUALITY_COLUMNS: Final[tuple[str, ...]] = (
    "genome",
    "completeness",
    "contamination",
    "genome_size",
)

#: Reactor / cohort membership of MAGs (after :func:`thetaverse.mag.read_mag_assignments`).
ASSIGNMENT_COLUMNS: Final[tuple[str, ...]] = (
    "mag_id",
    "reactors",
    "count",
)

#: Minimal KEGG/diamond-like hit table used with transport matching.
KEGG_HIT_COLUMNS: Final[tuple[str, ...]] = (
    "qseqid",
    "pident",
    "qcovhsp",
    "evalue",
    "ko",
)

#: Index name for gene × sample TPM matrices.
GENE_TPM_INDEX: Final[str] = "Gene"

# ---------------------------------------------------------------------------
# Reader surface rule (criterion 2)
# ---------------------------------------------------------------------------
#
# * MTDATA_DISCOVERABLE_READERS — registered in :data:`READERS` and found by
#   :func:`read_mtdata` via filename candidates.
# * STANDALONE_READERS — public ``io.read_*`` APIs that are *not* auto-discovered
#   by :func:`read_mtdata` (single-file or non-project layouts).
#
# Every name in MTDATA_DISCOVERABLE_READERS must have a matching public
# ``read_*`` (or alias) exported from :mod:`thetaverse.io`.

MTDATA_DISCOVERABLE_READERS: Final[frozenset[str]] = frozenset(
    {
        "bakta",
        "card",
        "coverm",
        "dbcan",
        "emapper",
        "gtdbtk",
        "instrain",
        "metaphlan",
        "plasmidfinder",
        "strainscan",
        "vfdb",
        # post-MAG intermediates
        "mag_quality",
        "ani",
        "mag_assignments",
        "gene_tpm",
        "humann_genefamilies",
        "humann_pathabundance",
        "humann_pathcoverage",
    }
)

STANDALONE_READERS: Final[frozenset[str]] = frozenset(
    {
        "abricate",
        "amrfinderplus",
        "deeparg",
        "fargene",
        "arg_reports",
        "kofamscan",
        "genomad",
        "kegg_hits",
        "abundance_table",
        "sample_metadata",
        "feature_metadata",
        "biom",
        "qza",
        "newick",
        "h5ad",
        "h5mu",
    }
)
