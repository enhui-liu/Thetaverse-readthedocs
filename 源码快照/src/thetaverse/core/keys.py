"""Stable result and layer key constants for ThetaVerse.

String values match the historical defaults used by ``pp`` / ``tl`` / ``pl``
so existing assays and notebooks keep working. Import these constants instead
of hard-coding magic strings in new code.

Access stored results with :mod:`thetaverse.core.getters` rather than reading
``uns`` / ``obsm`` by hand when possible.
"""

from __future__ import annotations

__all__ = [
    # layers
    "LAYER_COUNTS",
    "LAYER_RELATIVE",
    "LAYER_CLR",
    "LAYER_RCLR",
    "LAYER_RAREFIED",
    "LAYER_PRESENCE_ABSENCE",
    # obsm
    "PCOA",
    "PCA",
    "NMDS",
    "NEIGHBORS",
    "NEIGHBORS_DISTANCES",
    "NEIGHBORS_CONNECTIVITIES",
    "SPECTRAL",
    "UMAP",
    "CLUSTER",
    # common distance / obsp defaults
    "BRAYCURTIS",
    "AITCHISON",
    "JACCARD",
    # uns results
    "ALPHA_DIVERSITY",
    "CORE_METRICS",
    "CORE_METRICS_PHYLOGENETIC",
    "ALPHA_GROUP_SIGNIFICANCE",
    "BETA_GROUP_SIGNIFICANCE",
    "DIFFERENTIAL_ABUNDANCE",
    "ANCOM",
    "ANCOM_PAIRWISE_PVALUES",
    "ANCOM_PAIRWISE_QVALUES",
    "ANCOM_PERCENTILES",
    "ANCOMBC",
    "ANCOMBC_GLOBAL",
    "STRUCTURAL_ZEROS",
    "DIRMULT_TTEST",
    "DIRMULT_LME",
    "PAIRED_DIFFERENTIAL_ABUNDANCE",
    "RANK_FEATURES_GROUPS",
    "PERMANOVA",
    "ANOSIM",
    "PERMDISP",
    "ENRICHMENT",
    "CATEGORY_ABUNDANCE",
    "FUNCTIONAL_PROFILE",
    "CLASSIFICATION",
    "CLASSIFIER_MODEL",
    "CLASSIFIER_PREDICTIONS",
    "CLASSIFIER_PERMUTATION_IMPORTANCE",
    "CROSS_COHORT_CLASSIFICATION",
    "NESTED_CROSS_COHORT_CLASSIFICATION",
    "PREDEFINED_SPLIT_CLASSIFICATION",
    "PROSPECTIVE_COHORT_CLASSIFICATION",
    "FEATURE_IMPORTANCE",
    "FEATURE_SCORES",
    "FEATURE_SCORES_METADATA",
    "ASSAY_ASSOCIATION",
    "CORE_MICROBIOME",
    "TOP_FEATURES",
    "COOCCURRENCE_NETWORK",
    "HIGHLY_VARIABLE",
    "RAREFACTION",
    "RAREFACTION_ITERATIONS",
    "RAREFACTION_METADATA",
    "BETA_RAREFACTION",
    "LONGITUDINAL_DIFFERENCES",
    "LONGITUDINAL_MIXED_EFFECTS",
    "TIME_VARYING_EXPOSURE",
    "NONLINEAR_MIXED_EFFECTS",
    "GENERALIZED_MIXED_EFFECTS",
    "GENERALIZED_MIXED_EFFECTS_SCREEN",
    "POPANI",
    "CONANI",
    "PCOA_VARIANCE",
    "PCOA_EIGENVALUES",
    "PCA_VARIANCE",
    "PCOA_BIPLOT",
    "PCOA_BIPLOT_METADATA",
    # bridge
    "THETAVERSE_UNS_KEY",
    # registries of defaults (for architecture tests)
    "DEFAULT_UNS_KEYS",
    "DEFAULT_OBSM_KEYS",
    "DEFAULT_LAYER_KEYS",
]

# -- layers -----------------------------------------------------------------

LAYER_COUNTS = "counts"
LAYER_RELATIVE = "relative"
LAYER_CLR = "clr"
LAYER_RCLR = "rclr"
LAYER_RAREFIED = "rarefied"
LAYER_PRESENCE_ABSENCE = "presence_absence"

# -- obsm -------------------------------------------------------------------

PCOA = "pcoa"
PCA = "pca"
NMDS = "nmds"
NEIGHBORS = "neighbors"
NEIGHBORS_DISTANCES = "neighbors_distances"
NEIGHBORS_CONNECTIVITIES = "neighbors_connectivities"
SPECTRAL = "spectral"
UMAP = "umap"
CLUSTER = "cluster"

# -- common distance metrics stored in obsp ---------------------------------

BRAYCURTIS = "braycurtis"
AITCHISON = "aitchison"
JACCARD = "jaccard"

# -- uns result tables ------------------------------------------------------

ALPHA_DIVERSITY = "alpha_diversity"
CORE_METRICS = "core_metrics"
CORE_METRICS_PHYLOGENETIC = "core_metrics_phylogenetic"
ALPHA_GROUP_SIGNIFICANCE = "alpha_group_significance"
BETA_GROUP_SIGNIFICANCE = "beta_group_significance"
DIFFERENTIAL_ABUNDANCE = "differential_abundance"
ANCOM = "ancom"
ANCOM_PAIRWISE_PVALUES = "ancom_pairwise_pvalues"
ANCOM_PAIRWISE_QVALUES = "ancom_pairwise_qvalues"
ANCOM_PERCENTILES = "ancom_percentiles"
ANCOMBC = "ancombc"
ANCOMBC_GLOBAL = "ancombc_global"
STRUCTURAL_ZEROS = "structural_zeros"
DIRMULT_TTEST = "dirmult_ttest"
DIRMULT_LME = "dirmult_lme"
PAIRED_DIFFERENTIAL_ABUNDANCE = "paired_differential_abundance"
RANK_FEATURES_GROUPS = "rank_features_groups"
PERMANOVA = "permanova"
ANOSIM = "anosim"
PERMDISP = "permdisp"
ENRICHMENT = "enrichment"
CATEGORY_ABUNDANCE = "category_abundance"
FUNCTIONAL_PROFILE = "functional_profile"
CLASSIFICATION = "classification"
CLASSIFIER_MODEL = "classifier_model"
CLASSIFIER_PREDICTIONS = "classifier_predictions"
CLASSIFIER_PERMUTATION_IMPORTANCE = "classifier_permutation_importance"
CROSS_COHORT_CLASSIFICATION = "cross_cohort_classification"
NESTED_CROSS_COHORT_CLASSIFICATION = "nested_cross_cohort_classification"
PREDEFINED_SPLIT_CLASSIFICATION = "predefined_split_classification"
PROSPECTIVE_COHORT_CLASSIFICATION = "prospective_cohort_classification"
FEATURE_IMPORTANCE = "feature_importance"
FEATURE_SCORES = "feature_scores"
FEATURE_SCORES_METADATA = "feature_scores_metadata"
ASSAY_ASSOCIATION = "assay_association"
CORE_MICROBIOME = "core_microbiome"
TOP_FEATURES = "top_features"
COOCCURRENCE_NETWORK = "cooccurrence_network"
HIGHLY_VARIABLE = "highly_variable"
RAREFACTION = "rarefaction"
RAREFACTION_ITERATIONS = "rarefaction_iterations"
RAREFACTION_METADATA = "rarefaction_metadata"
BETA_RAREFACTION = "beta_rarefaction"
LONGITUDINAL_DIFFERENCES = "longitudinal_differences"
LONGITUDINAL_MIXED_EFFECTS = "longitudinal_mixed_effects"
TIME_VARYING_EXPOSURE = "time_varying_exposure_effects"
NONLINEAR_MIXED_EFFECTS = "nonlinear_mixed_effects"
GENERALIZED_MIXED_EFFECTS = "generalized_mixed_effects"
GENERALIZED_MIXED_EFFECTS_SCREEN = "generalized_mixed_effects_screen"
POPANI = "popANI"
CONANI = "conANI"

PCOA_VARIANCE = "pcoa_variance"
PCOA_EIGENVALUES = "pcoa_eigenvalues"
PCA_VARIANCE = "pca_variance"
PCOA_BIPLOT = "pcoa_biplot"
PCOA_BIPLOT_METADATA = "pcoa_biplot_metadata"

# Must match thetaverse.io.THETAVERSE_UNS_KEY / io._anndata
THETAVERSE_UNS_KEY = "thetaverse"

DEFAULT_LAYER_KEYS: frozenset[str] = frozenset(
    {
        LAYER_COUNTS,
        LAYER_RELATIVE,
        LAYER_CLR,
        LAYER_RCLR,
        LAYER_RAREFIED,
        LAYER_PRESENCE_ABSENCE,
    }
)
DEFAULT_OBSM_KEYS: frozenset[str] = frozenset({PCOA, PCA, NMDS, SPECTRAL, UMAP})
DEFAULT_UNS_KEYS: frozenset[str] = frozenset(
    {
        ALPHA_DIVERSITY,
        CORE_METRICS,
        CORE_METRICS_PHYLOGENETIC,
        ALPHA_GROUP_SIGNIFICANCE,
        BETA_GROUP_SIGNIFICANCE,
        DIFFERENTIAL_ABUNDANCE,
        ANCOM,
        ANCOMBC,
        ANCOMBC_GLOBAL,
        STRUCTURAL_ZEROS,
        DIRMULT_TTEST,
        DIRMULT_LME,
        PAIRED_DIFFERENTIAL_ABUNDANCE,
        RANK_FEATURES_GROUPS,
        PERMANOVA,
        ANOSIM,
        PERMDISP,
        ENRICHMENT,
        CATEGORY_ABUNDANCE,
        FUNCTIONAL_PROFILE,
        CLASSIFICATION,
        CLASSIFIER_MODEL,
        CLASSIFIER_PREDICTIONS,
        CLASSIFIER_PERMUTATION_IMPORTANCE,
        CROSS_COHORT_CLASSIFICATION,
        NESTED_CROSS_COHORT_CLASSIFICATION,
        PREDEFINED_SPLIT_CLASSIFICATION,
        PROSPECTIVE_COHORT_CLASSIFICATION,
        FEATURE_IMPORTANCE,
        FEATURE_SCORES,
        FEATURE_SCORES_METADATA,
        ASSAY_ASSOCIATION,
        CORE_MICROBIOME,
        TOP_FEATURES,
        COOCCURRENCE_NETWORK,
        HIGHLY_VARIABLE,
        RAREFACTION,
        RAREFACTION_ITERATIONS,
        RAREFACTION_METADATA,
        BETA_RAREFACTION,
        LONGITUDINAL_DIFFERENCES,
        LONGITUDINAL_MIXED_EFFECTS,
        TIME_VARYING_EXPOSURE,
        NONLINEAR_MIXED_EFFECTS,
        GENERALIZED_MIXED_EFFECTS,
        GENERALIZED_MIXED_EFFECTS_SCREEN,
        POPANI,
        CONANI,
        PCOA_VARIANCE,
        PCOA_EIGENVALUES,
        PCA_VARIANCE,
        PCOA_BIPLOT_METADATA,
        UMAP,
        NEIGHBORS,
        CLUSTER,
    }
)
