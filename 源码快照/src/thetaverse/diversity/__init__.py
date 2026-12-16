"""Diversity analysis — the task home for alpha/beta diversity and its tests.

Everything a diversity workflow needs in one place: alpha- and beta-diversity
metrics (:func:`alpha_diversity`, :func:`beta_diversity`, :func:`core_metrics`
plus the plain metric functions :func:`shannon`, :func:`simpson`,
:func:`chao1`, :func:`observed_features` and :func:`pielou_evenness`),
group-significance tests on those diversities
(:func:`alpha_group_significance`, :func:`beta_group_significance`),
rarefaction (:func:`rarefaction_curve`, :func:`beta_rarefaction`), and
core-microbiome / top-feature profiling (:func:`core_microbiome`,
:func:`top_features`). The distance-based multivariate tests
:func:`permanova`, :func:`anosim` and :func:`permdisp` round out the
distance-matrix toolbox.

All tools are defined in this package's own submodules; only the curated
plotting views (:func:`plot_alpha_diversity`, :func:`plot_rarefaction`,
:func:`plot_beta_rarefaction`) remain lazy re-exports from
:mod:`thetaverse.pl`, resolved on first access.

AnnData inputs are accepted on the single-assay entry points (via
:func:`~thetaverse.core._bridge.accepts_anndata`) and return AnnData when that
was the input type.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._alpha_stats import ALPHA_GROUP_METHODS
from ._alpha_stats import alpha_group_significance as _alpha_group_significance
from ._beta_rarefaction import BetaRarefactionResult
from ._beta_rarefaction import beta_rarefaction as _beta_rarefaction
from ._beta_stats import BETA_GROUP_METHODS
from ._beta_stats import beta_group_significance as _beta_group_significance
from ._community import core_microbiome as _core_microbiome
from ._community import rarefaction_curve as _rarefaction_curve
from ._community import top_features as _top_features
from ._diversity import (
    ALPHA_METRICS,
    BETA_METRICS,
    chao1,
    observed_features,
    pielou_evenness,
    shannon,
    simpson,
)
from ._diversity import alpha_diversity as _alpha_diversity
from ._diversity import beta_diversity as _beta_diversity
from ._diversity import core_metrics as _core_metrics
from ._stats import anosim as _anosim
from ._stats import permanova as _permanova
from ._stats import permdisp as _permdisp

alpha_diversity = accepts_anndata(_alpha_diversity)
alpha_group_significance = accepts_anndata(_alpha_group_significance)
beta_group_significance = accepts_anndata(_beta_group_significance)
beta_diversity = accepts_anndata(_beta_diversity)
core_metrics = accepts_anndata(_core_metrics)
permanova = accepts_anndata(_permanova)
anosim = accepts_anndata(_anosim)
permdisp = accepts_anndata(_permdisp)
core_microbiome = accepts_anndata(_core_microbiome)
top_features = accepts_anndata(_top_features)
rarefaction_curve = accepts_anndata(_rarefaction_curve)
beta_rarefaction = accepts_anndata(_beta_rarefaction)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — curated diversity plotting views
    "plot_alpha_diversity": "pl",
    "plot_beta_rarefaction": "pl",
    "plot_rarefaction": "pl",
    "rarefaction": "pl",
}

__all__ = [
    "ALPHA_GROUP_METHODS",
    "ALPHA_METRICS",
    "BETA_GROUP_METHODS",
    "BETA_METRICS",
    "BetaRarefactionResult",
    "alpha_diversity",
    "alpha_group_significance",
    "anosim",
    "beta_diversity",
    "beta_group_significance",
    "beta_rarefaction",
    "chao1",
    "core_metrics",
    "core_microbiome",
    "observed_features",
    "permanova",
    "permdisp",
    "pielou_evenness",
    "plot_alpha_diversity",
    "plot_beta_rarefaction",
    "plot_rarefaction",
    "rarefaction",
    "rarefaction_curve",
    "shannon",
    "simpson",
    "top_features",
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
