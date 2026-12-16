"""Enzymes & functional annotation — the task home for annotation readers and tools.

Everything a functional-annotation workflow needs in one place: readers for
dbCAN (CAZymes), KofamScan and KEGG hits, eggNOG-mapper and HUMAnN outputs,
functional-profile construction, category abundances and enrichment tests,
and the corresponding functional plots.

The readers and tools physically live here: ``enzyme._dbcan``,
``enzyme._emapper``, ``enzyme._humann``, ``enzyme._kofamscan`` and
``enzyme._kegg`` read tool outputs; ``enzyme._functional_profile`` and
``enzyme._enrichment`` aggregate and test them. Only the functional plots
remain in the generic ``thetaverse.pl`` layer and are re-exported lazily.
The canonical path stays ``thetaverse.io`` (generic machinery) →
``thetaverse.pp`` (filtering / transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting); this
task home collects the function-relevant subset so an annotation workflow
reads top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._dbcan import read_dbcan
from ._emapper import read_emapper
from ._emapper_native import read_emapper_annotations, read_emapper_genes
from ._enrichment import category_abundance as _category_abundance
from ._enrichment import enrichment as _enrichment
from ._functional_profile import functional_profile as _functional_profile
from ._humann import read_humann
from ._kegg import read_kegg_hits
from ._kofamscan import read_kofamscan
from ._modules import module_step_coverage
from ._projection import project_annotations

category_abundance = accepts_anndata(_category_abundance)
enrichment = accepts_anndata(_enrichment)
functional_profile = accepts_anndata(_functional_profile)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — functional plots
    "dbcan": "pl",
    "eggnog": "pl",
    "plot_functional_profile": "pl",
}

__all__ = [
    "category_abundance",
    "dbcan",
    "eggnog",
    "enrichment",
    "functional_profile",
    "module_step_coverage",
    "plot_functional_profile",
    "project_annotations",
    "read_dbcan",
    "read_emapper",
    "read_emapper_annotations",
    "read_emapper_genes",
    "read_humann",
    "read_kegg_hits",
    "read_kofamscan",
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
