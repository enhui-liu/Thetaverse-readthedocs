"""Multi-assay integration — the task home for cross-assay analysis.

Everything a multi-omics workflow needs in one place: reading and
persisting :class:`~thetaverse.core.MuThetaData` collections, cross-assay
correlation and association, merging and aligning assays on their shared
samples, sample-axis pseudobulk aggregation, table-level summaries, Mantel /
Procrustes concordance tests, and multimodal plots.

The cross-assay tools live here physically: :mod:`~thetaverse.integrate._integrate`
(cohort merging and batch alignment), :mod:`~thetaverse.integrate._cross`
(Mantel / Procrustes association), :mod:`~thetaverse.integrate._muthetadata`
(project-level summaries and pairwise association) and
:mod:`~thetaverse.integrate._aggregate` (sample aggregation / pseudobulk).
The multi-assay readers stay in ``thetaverse.io`` and the multimodal plots in
``thetaverse.pl``; both are re-exported lazily so a multi-assay workflow
still reads top-to-bottom.
The canonical path stays ``thetaverse.io`` (read tool outputs) →
``thetaverse.pp`` (filtering / transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting).
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._aggregate import SAMPLE_AGGREGATION_METHODS
from ._aggregate import aggregate_samples as _aggregate_samples
from ._builder import build_project, canonical_id, normalize_gene_coordinates
from ._cross import correlate_tdata, mantel, procrustes
from ._integrate import batch_summary, correct_batch_effect, merge_tdata, shared_features
from ._muthetadata import associate_all, mtdata_common_samples, mtdata_summary
from ._project_merge import merge_projects
from ._relations import mag_feature_context, query_relations, trace_entity

aggregate_samples = accepts_anndata(_aggregate_samples)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.io — multi-assay reading and persistence
    "load_mtdata": "io",
    "read_mtdata": "io",
    "save_mtdata": "io",
    # thetaverse.pl — multimodal plots
    "multimodal": "pl",
}

__all__ = [
    "SAMPLE_AGGREGATION_METHODS",
    "aggregate_samples",
    "associate_all",
    "batch_summary",
    "build_project",
    "canonical_id",
    "correct_batch_effect",
    "correlate_tdata",
    "load_mtdata",
    "mag_feature_context",
    "mantel",
    "merge_projects",
    "merge_tdata",
    "mtdata_common_samples",
    "mtdata_summary",
    "multimodal",
    "normalize_gene_coordinates",
    "procrustes",
    "query_relations",
    "read_mtdata",
    "save_mtdata",
    "shared_features",
    "trace_entity",
]


def __getattr__(name: str) -> Any:
    """Resolve curated cross-layer names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
