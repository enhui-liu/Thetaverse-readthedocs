"""Plotting namespace for ThetaVerse.

Submodules are imported on first attribute access, so that
``import thetaverse.pl`` itself costs nothing and pulling in one plotting
module does not drag in optional tree, interactive or statistical plotting
backends on behalf of the others.

The per-tool modules (``card``, ``dbcan``, ``eggnog``, ``vfdb``,
``gtdb_subtree``, ``bakta_circular``) render results for a specific annotation
tool. The generic builders live in ``common`` and ``base_plot``; the
task-oriented, analysis-aware plots live in ``advanced`` and share themes,
palettes and publication export helpers.
``downstream`` plots dual-accept AnnData like ``pp`` and the task namespaces.

The static publication backend requires the ``plot`` extra; install it with
``pip install 'thetaverse[plot]'``. Core ecology and evidence sections can
instead use the optional lazy interactive backend from ``thetaverse[interactive]``.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

_SUBMODULES = frozenset(
    {
        "bakta_circular",
        "base_plot",
        "bio_logic",
        "card",
        "common",
        "dbcan",
        "downstream",
        "ecology",
        "eggnog",
        "functional",
        "genome",
        "gtdb_subtree",
        "interactive",
        "multimodal",
        "multivariate",
        "publication",
        "qc",
        "specialized",
        "vfdb",
        "advanced",
        "_spec",
        "_theme",
        "_palette",
    }
)

#: Convenience aliases onto :mod:`thetaverse.pl.downstream` (tdata / AnnData).
_DOWNSTREAM_ALIASES = {
    "alpha_diversity": "plot_alpha_diversity",
    "alpha_group_significance": "plot_alpha_group_significance",
    "beta_group_significance": "plot_beta_group_significance",
    "core_metrics": "plot_core_metrics",
    "core_metrics_phylogenetic": "plot_core_metrics_phylogenetic",
    "ordination": "plot_ordination",
    "ordination_biplot": "plot_ordination_biplot",
    "pca_variance_ratio": "plot_pca_variance_ratio",
    "pca_loadings": "plot_pca_loadings",
    "umap": "plot_umap",
    "volcano": "plot_volcano",
    "ancom": "plot_ancom",
    "ancombc": "plot_ancombc",
    "structural_zeros": "plot_structural_zeros",
    "dirmult_ttest": "plot_dirmult_ttest",
    "dirmult_lme": "plot_dirmult_lme",
    "hurdle_components": "plot_hurdle_components",
    "cooccurrence_network": "plot_cooccurrence_network",
    "ranked_features": "plot_ranked_features",
    "abundance_bar": "plot_abundance_bar",
    "distance_heatmap": "plot_distance_heatmap",
    "rarefaction": "plot_rarefaction",
    "beta_rarefaction": "plot_beta_rarefaction",
    "composition": "plot_composition",
    "sample_proportion": "plot_sample_proportion",
    "taxa_barplot": "plot_taxa_barplot",
    "dotplot": "plot_feature_dotplot",
    "qc_summary": "plot_qc_summary",
    "heatmap": "plot_feature_heatmap",
    "feature_scores": "plot_feature_scores",
    "classifier_coefficients": "plot_classifier_coefficients",
    "classifier_permutation_importance": "plot_classifier_permutation_importance",
    "functional_profile": "plot_functional_profile",
    "enrichment_dotplot": "plot_enrichment_dotplot",
    "cross_cohort_performance": "plot_cross_cohort_performance",
    "mag_quality": "plot_mag_quality",
    "mimag_quality": "plot_mimag_quality",
    "longitudinal_volatility": "plot_longitudinal_volatility",
    "longitudinal_effects": "plot_longitudinal_effects",
}
_ADVANCED_FUNCTIONS = frozenset(
    {
        "plot_composition",
        "plot_sample_proportion",
        "plot_taxa_barplot",
        "plot_feature_dotplot",
        "plot_feature_heatmap",
        "plot_feature_scores",
        "plot_classifier_coefficients",
        "plot_classifier_permutation_importance",
        "plot_functional_profile",
        "plot_enrichment_dotplot",
        "plot_association_summary",
        "plot_qc_summary",
        "plot_cross_cohort_performance",
        "plot_mag_quality",
        "plot_mimag_quality",
        "plot_longitudinal_volatility",
        "plot_longitudinal_effects",
    }
)

__all__ = sorted(
    _SUBMODULES
    | set(_DOWNSTREAM_ALIASES)
    | {
        "plot_ordination",
        "plot_ordination_biplot",
        "plot_pca_variance_ratio",
        "plot_pca_loadings",
        "plot_umap",
        "plot_alpha_diversity",
        "plot_alpha_group_significance",
        "plot_beta_group_significance",
        "plot_core_metrics",
        "plot_core_metrics_phylogenetic",
        "plot_ancom",
        "plot_ancombc",
        "plot_structural_zeros",
        "plot_dirmult_ttest",
        "plot_dirmult_lme",
        "plot_ranked_features",
        "plot_hurdle_components",
        "plot_cooccurrence_network",
        "plot_rarefaction",
        "plot_beta_rarefaction",
        "plot_composition",
        "plot_sample_proportion",
        "plot_taxa_barplot",
        "plot_feature_dotplot",
        "plot_feature_heatmap",
        "plot_feature_scores",
        "plot_classifier_coefficients",
        "plot_classifier_permutation_importance",
        "plot_functional_profile",
        "plot_enrichment_dotplot",
        "plot_association_summary",
        "plot_qc_summary",
        "plot_cross_cohort_performance",
        "plot_mag_quality",
        "plot_mimag_quality",
        "plot_longitudinal_volatility",
        "plot_longitudinal_effects",
        "PlotTheme",
        "THEMES",
        "get_theme",
        "set_theme",
        "theme_context",
        "style",
        "resolve_colors",
        "save_figure",
        "PALETTES",
        "get_palette",
        "list_palettes",
        "palplot",
        "phylum_colors",
        "PHYLUM_COLORS",
        "PlotSpec",
        "spec",
    }
)


def __getattr__(name: str) -> Any:
    """Import a plotting submodule or downstream alias on first access."""
    if name in _SUBMODULES:
        module = importlib.import_module(f"{__name__}.{name}")
        globals()[name] = module
        return module
    if name in _DOWNSTREAM_ALIASES:
        target = _DOWNSTREAM_ALIASES[name]
        module = importlib.import_module(
            f"{__name__}.advanced" if target in _ADVANCED_FUNCTIONS else f"{__name__}.downstream"
        )
        value = getattr(module, target)
        globals()[name] = value
        return value
    if name in {
        "plot_ordination",
        "plot_ordination_biplot",
        "plot_pca_variance_ratio",
        "plot_pca_loadings",
        "plot_umap",
        "plot_alpha_diversity",
        "plot_alpha_group_significance",
        "plot_beta_group_significance",
        "plot_core_metrics",
        "plot_core_metrics_phylogenetic",
        "plot_volcano",
        "plot_ancom",
        "plot_ancombc",
        "plot_structural_zeros",
        "plot_dirmult_ttest",
        "plot_dirmult_lme",
        "plot_hurdle_components",
        "plot_cooccurrence_network",
        "plot_ranked_features",
        "plot_abundance_bar",
        "plot_distance_heatmap",
        "plot_rarefaction",
        "plot_beta_rarefaction",
        "plot_composition",
        "plot_sample_proportion",
        "plot_taxa_barplot",
        "plot_feature_dotplot",
        "plot_feature_heatmap",
        "plot_feature_scores",
        "plot_classifier_coefficients",
        "plot_classifier_permutation_importance",
        "plot_functional_profile",
        "plot_enrichment_dotplot",
        "plot_association_summary",
        "plot_qc_summary",
        "plot_cross_cohort_performance",
        "plot_mag_quality",
        "plot_mimag_quality",
        "plot_longitudinal_volatility",
        "plot_longitudinal_effects",
    }:
        from . import advanced as _advanced
        from . import downstream as _downstream

        module = _advanced if name in _ADVANCED_FUNCTIONS else _downstream
        value = getattr(module, name)
        globals()[name] = value
        return value
    if name in {
        "PlotTheme",
        "THEMES",
        "get_theme",
        "set_theme",
        "theme_context",
        "style",
        "resolve_colors",
        "save_figure",
    }:
        from . import _theme

        value = getattr(_theme, name)
        globals()[name] = value
        return value
    if name in {
        "PALETTES",
        "PHYLUM_COLORS",
        "get_palette",
        "list_palettes",
        "palplot",
        "phylum_colors",
    }:
        from . import _palette

        value = getattr(_palette, name)
        globals()[name] = value
        return value
    if name in {"PlotSpec", "spec"}:
        from . import _spec

        value = getattr(_spec, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(__all__) | set(_DOWNSTREAM_ALIASES))


if TYPE_CHECKING:  # pragma: no cover
    # Re-declared for type checkers and IDEs, which cannot see through the
    # PEP 562 __getattr__ above. Not part of the runtime import path.
    # ruff: noqa: F401
    from . import (
        _palette,
        _theme,
        advanced,
        bakta_circular,
        base_plot,
        bio_logic,
        card,
        common,
        dbcan,
        downstream,
        ecology,
        eggnog,
        functional,
        genome,
        gtdb_subtree,
        multimodal,
        multivariate,
        publication,
        qc,
        specialized,
        vfdb,
    )
