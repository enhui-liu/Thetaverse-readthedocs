"""Community-ecology plotting section.

The section groups the plots most often used to interpret a microbial
community: composition, diversity, ordination, differential abundance and
signed co-occurrence networks.
Functions are re-exported lazily from the canonical plotting modules so there
is one implementation and one visual contract.
"""

from .advanced import (
    plot_composition,
    plot_feature_dotplot,
    plot_feature_heatmap,
    plot_sample_proportion,
)
from .downstream import (
    plot_abundance_bar,
    plot_alpha_diversity,
    plot_alpha_group_significance,
    plot_beta_group_significance,
    plot_cooccurrence_network,
    plot_core_metrics,
    plot_distance_heatmap,
    plot_ordination,
    plot_rarefaction,
    plot_umap,
    plot_volcano,
)

__all__ = [
    "plot_composition",
    "plot_sample_proportion",
    "plot_feature_dotplot",
    "plot_feature_heatmap",
    "plot_alpha_diversity",
    "plot_alpha_group_significance",
    "plot_beta_group_significance",
    "plot_core_metrics",
    "plot_ordination",
    "plot_umap",
    "plot_volcano",
    "plot_abundance_bar",
    "plot_distance_heatmap",
    "plot_rarefaction",
    "plot_cooccurrence_network",
]
