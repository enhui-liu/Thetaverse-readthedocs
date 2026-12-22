# Plotting

{mod}`thetaverse.pl` — figures from a `ThetaData` (or AnnData). Importing the
namespace is cheap; matplotlib loads when a static figure is drawn
(`thetaverse[plot]`) and Plotly loads only when the optional interactive
backend is selected (`thetaverse[interactive]`). Guide:
{doc}`../usage/visualization`.

## `ThetaData` and result plots

Most read `obs`, `obsm` and `uns` on a `ThetaData` (or AnnData); result-table
plots document their accepted analysis object below:

`plot_ordination` accepts two or three distinct zero-based `components`, plus
`ellipse="sd"` or `ellipse="confidence"` with a categorical `color` column
and `show_centroids=True`. Three components create a true 3D projection and
generalise the overlays to covariance ellipsoids in both matplotlib and
Plotly. These are descriptive geometry around persisted coordinates; they do
not replace PERMANOVA/PERMDISP or other inferential tests.

`plot_ordination_biplot` overlays the persisted feature scores produced by
{func}`thetaverse.ordination.pcoa_biplot` on that same two- or three-dimensional
sample space. Feature vectors are selected by projected norm and labelled
from their exact `var` rows; the Matplotlib and Plotly backends share the
selection and scale. The arrows are descriptive projections, not differential
abundance, significance or causal effects.

`plot_rarefaction` selects one stored metric and renders either the historical
per-sample curves or group means. `error="sd"` and
`error="confidence"` expose repeated-draw uncertainty for sample curves and
the sample distribution for group curves. Matplotlib and Plotly share the
same validated summaries, metric selection and interval level; neither
backend recomputes rarefaction from the feature table.

`plot_beta_rarefaction` renders three persisted evidence panels from
{func}`thetaverse.diversity.beta_rarefaction`: Procrustes-aligned jackknifed PCoA
coordinates with SD or empirical confidence uncertainty, the complete trial
distance-correlation matrix, and first-trial UPGMA/NJ cluster support.
Matplotlib and Plotly share one validation helper and never rerun sampling.

```{eval-rst}
.. autosummary::
   :toctree: reference/pl
   :nosignatures:

   thetaverse.pl.plot_alpha_diversity
   thetaverse.pl.plot_alpha_group_significance
   thetaverse.pl.plot_beta_group_significance
   thetaverse.pl.plot_core_metrics
   thetaverse.pl.plot_core_metrics_phylogenetic
   thetaverse.pl.plot_ordination
   thetaverse.pl.plot_ordination_biplot
   thetaverse.pl.plot_pca_variance_ratio
   thetaverse.pl.plot_pca_loadings
   thetaverse.pl.plot_umap
   thetaverse.pl.plot_rarefaction
   thetaverse.pl.plot_beta_rarefaction
   thetaverse.pl.alpha_diversity
   thetaverse.pl.alpha_group_significance
   thetaverse.pl.beta_group_significance
   thetaverse.pl.core_metrics
   thetaverse.pl.core_metrics_phylogenetic
   thetaverse.pl.ordination
   thetaverse.pl.ordination_biplot
   thetaverse.pl.pca_variance_ratio
   thetaverse.pl.pca_loadings
   thetaverse.pl.umap
   thetaverse.pl.volcano
   thetaverse.pl.plot_ancom
   thetaverse.pl.ancom
   thetaverse.pl.plot_ancombc
   thetaverse.pl.ancombc
   thetaverse.pl.plot_structural_zeros
   thetaverse.pl.structural_zeros
   thetaverse.pl.plot_dirmult_ttest
   thetaverse.pl.dirmult_ttest
   thetaverse.pl.plot_dirmult_lme
   thetaverse.pl.dirmult_lme
   thetaverse.pl.plot_hurdle_components
   thetaverse.pl.hurdle_components
   thetaverse.pl.plot_cooccurrence_network
   thetaverse.pl.cooccurrence_network
   thetaverse.pl.plot_ranked_features
   thetaverse.pl.ranked_features
   thetaverse.pl.abundance_bar
   thetaverse.pl.distance_heatmap
   thetaverse.pl.rarefaction
   thetaverse.pl.beta_rarefaction
   thetaverse.pl.plot_composition
   thetaverse.pl.plot_sample_proportion
   thetaverse.pl.plot_taxa_barplot
   thetaverse.pl.plot_feature_dotplot
   thetaverse.pl.plot_feature_heatmap
   thetaverse.pl.plot_feature_scores
   thetaverse.pl.plot_classifier_coefficients
   thetaverse.pl.plot_classifier_permutation_importance
   thetaverse.pl.plot_functional_profile
   thetaverse.pl.plot_enrichment_dotplot
   thetaverse.pl.plot_association_summary
   thetaverse.pl.plot_qc_summary
   thetaverse.pl.plot_cross_cohort_performance
   thetaverse.pl.plot_mag_quality
   thetaverse.pl.plot_mimag_quality
   thetaverse.pl.plot_longitudinal_volatility
   thetaverse.pl.plot_longitudinal_effects
   thetaverse.pl.composition
   thetaverse.pl.sample_proportion
   thetaverse.pl.taxa_barplot
   thetaverse.pl.dotplot
   thetaverse.pl.heatmap
   thetaverse.pl.feature_scores
   thetaverse.pl.classifier_coefficients
   thetaverse.pl.classifier_permutation_importance
   thetaverse.pl.functional_profile
   thetaverse.pl.enrichment_dotplot
   thetaverse.pl.qc_summary
   thetaverse.pl.cross_cohort_performance
   thetaverse.pl.mag_quality
   thetaverse.pl.mimag_quality
   thetaverse.pl.longitudinal_volatility
   thetaverse.pl.longitudinal_effects
   thetaverse.pl.PlotTheme
   thetaverse.pl.THEMES
   thetaverse.pl.PlotSpec
   thetaverse.pl.spec
   thetaverse.pl.get_theme
   thetaverse.pl.set_theme
   thetaverse.pl.theme_context
   thetaverse.pl.style
   thetaverse.pl.resolve_colors
   thetaverse.pl.save_figure
   thetaverse.pl.get_palette
   thetaverse.pl.list_palettes
   thetaverse.pl.palplot
   thetaverse.pl.PALETTES
   thetaverse.pl.PHYLUM_COLORS
```

`thetaverse.pl.phylum_colors` maps taxonomic labels to colours and is described
in the {doc}`../usage/visualization` guide.

`ordination` is an alias of `plot_ordination`, `ordination_biplot` is an alias
of `plot_ordination_biplot`, and `pca_variance_ratio` reads the
persisted `*_variance` series, and `pca_loadings` reads the aligned
`varm[f"{key}_loadings"]` table without recomputing PCA. `umap` is a convenience alias for
`plot_umap` targeting `obsm["umap"]`; the other short names alias the matching
`plot_*` functions. `plot_cross_cohort_performance` reads either the
result returned by {func}`thetaverse.ml.cross_cohort_classify` or its `folds`
DataFrame, and also accepts the one-test result from
{func}`thetaverse.ml.predefined_split_classify`, rather than a `ThetaData`
matrix.
`plot_alpha_diversity` can annotate grouped box plots with the matching global
test from {func}`thetaverse.diversity.alpha_group_significance`; pass
`significance_key=None` to suppress that title annotation.
`plot_core_metrics` consumes the manifest produced by
{func}`thetaverse.diversity.core_metrics` and lays out one alpha panel plus one PCoA
panel per selected beta distance. It never infers result keys from unrelated
objects, so the figure remains reproducible when a `PlotSpec` is saved and
rendered later. Pass `group_key` for alpha box plots and optional `color` for
the PCoA panels.
`plot_core_metrics_phylogenetic` is the named tree-aware counterpart. It
consumes the manifest produced by
{func}`thetaverse.phylogeny.core_metrics_phylogenetic`, including Faith's PD and
weighted/unweighted UniFrac PCoAs, without rerunning the rarefaction or tree
metric calculations. The same manifest contract is available through the
`core_metrics_phylogenetic` Plotly section.
`plot_mag_quality` accepts normalized CheckM/CheckM2 quality evidence (or a
DataFrame with the same columns), keeps every MAG visible, and adds explicit
completeness/contamination marker-screen tiers. The screen is deliberately
not a full MIMAG-quality certification; additional genome-quality evidence is
required for that claim.
`plot_longitudinal_volatility` reads one numeric observation metric or feature,
retains every subject as a thin trajectory, and overlays group mean/median
lines with SEM, IQR or no uncertainty band. Group identity uses colour, marker
and line style; undefined one-observation uncertainty is not drawn as zero.
`plot_functional_profile` accepts a pathway assay produced by
{func}`thetaverse.enzyme.functional_profile`. It shows sample or group means,
normalizes by sample when requested, keeps a deterministic pathway order and
adds the audited source-feature count to each label when available.
`plot_longitudinal_effects` accepts a
{class}`thetaverse.longitudinal.LinearMixedEffectsResult` (including the
explicit result of
{func}`thetaverse.longitudinal.time_varying_exposure_effects`), its persisted
mapping, or the
ThetaData/AnnData that stores it. Every fixed term is retained by default;
confidence intervals cross a zero reference and marker fill/shape distinguishes
the declared p-value classes without relying on colour alone.
The same renderer accepts the mapping returned by
{func}`thetaverse.longitudinal.generalized_mixed_effects`, so binary/count repeated-
measures screens can move directly into the publication-safe forest section;
population and conditional fitted values remain available from the result for
custom residual or calibration plots.
`plot_classifier_coefficients` reads the SHA-256-checked JSON artifact from
{func}`thetaverse.ml.fit_classifier`, supports binary and multiclass Logistic
coefficients plus RandomForest/GradientBoosting importances and linear-SVM
absolute pairwise coefficients, and labels them as
model-scale interpretive effects rather than causal or differential-abundance
estimates.
`plot_classifier_permutation_importance` renders the model-agnostic score
decrease table from {func}`thetaverse.ml.classifier_permutation_importance`.
Error bars show repeat variation and the zero reference keeps negative
importances visible; this section therefore supports nonlinear SVM artifacts whose
nonlinear state has no feature coefficient vector.
`plot_volcano` can render either the standard differential-abundance table or
the paired table by passing `key="paired_differential_abundance"`; both share
the same audited fold-change/q-value contract.
`plot_hurdle_components` renders the two auditable components from a
`method="hurdle_glm"` result: presence log-odds and conditional positive-count
effects. Features with failed component fits remain in the exported table and
are counted as omitted in the figure title; the plot never presents them as
successful evidence.
`plot_cooccurrence_network` consumes the mapping stored by
{func}`thetaverse.network.cooccurrence_network_tdata`. Signed edges use line style
as well as colour, while Zi/Pi roles use marker shape; the deterministic
circular layout is intentionally independent of NetworkX and the complete
edge/node tables remain available in `uns` for export.
`plot_ranked_features` reads the tidy table from
{func}`thetaverse.ml.rank_features_groups`, draws signed top-N scores for one
group or all groups, and prints q-values beside bars. Group labels, colour and
hatch are redundant encodings so the ranking remains readable in grayscale.
`plot_ancom` reads the W-statistic table from {func}`thetaverse.differential.ancom` and
uses both hatch and colour to mark significant features. Raw and adjusted
pairwise matrices remain available in `uns` for inspection rather than being
hidden by the bar chart.
`plot_ancombc` reads the normalized feature/covariate table from
{func}`thetaverse.differential.ancombc`, showing bias-corrected log2 fold changes against
FDR q-values. Formula terms use colour and marker shape, while significant rows
receive a contrasting outline and threshold line; the complete table remains
available through `get_ancombc`.
`plot_structural_zeros` renders the feature-by-group boolean calls from
{func}`thetaverse.differential.structural_zeros` as a labelled heatmap, retaining
negative results instead
of treating an empty call set as missing. `plot_dirmult_ttest` renders the
posterior-draw CLR log2 fold changes and confidence intervals from
{func}`thetaverse.differential.dirmult_ttest`; filled versus open markers encode
corrected significance.
`plot_dirmult_lme` renders feature/covariate effects from
{func}`thetaverse.longitudinal.dirmult_lme`, using marker shape for covariates and
confidence intervals for the mixed-effects evidence.

## Per-tool modules

Loaded on first access.

| Module | Purpose |
| --- | --- |
| {mod}`thetaverse.pl.downstream` | `ThetaData` / AnnData plots used above |
| {mod}`thetaverse.pl.advanced` | Task-oriented composition, dot, association and QC plots |
| {mod}`thetaverse.pl.ecology` | Community composition, diversity, ordination and prevalence |
| {mod}`thetaverse.pl.functional` | Pathway profiles, feature heatmaps and functional enrichment dot plots |
| {mod}`thetaverse.pl.genome` | Bakta circular/functional plots and GTDB-Tk subtrees |
| {mod}`thetaverse.pl.multimodal` | Cross-assay association and paired-analysis views |
| {mod}`thetaverse.pl.qc` | Library-size and detected-feature QC views |
| {mod}`thetaverse.pl.publication` | Themes, palettes and vector export helpers |
| {mod}`thetaverse.pl._theme` | Shared themes, palettes and publication export |
| {mod}`thetaverse.pl._spec` | Serializable plot specifications |
| {mod}`thetaverse.pl.interactive` | Optional lazy Plotly backend for interactive ecology and evidence figures |
| {mod}`thetaverse.pl.bakta_circular` | Functional profiles from Bakta |
| {mod}`thetaverse.pl.base_plot` | Theme, palettes, tree/figure styling |
| {mod}`thetaverse.pl.bio_logic` | KEGG mapping and column reshaping |
| {mod}`thetaverse.pl.card` | CARD adapters |
| {mod}`thetaverse.pl.common` | Bar, heatmap, stacked, cluster |
| {mod}`thetaverse.pl.dbcan` | dbCAN and multivariate helpers |
| {mod}`thetaverse.pl.eggnog` | eggNOG / emapper adapters |
| {mod}`thetaverse.pl.gtdb_subtree` | GTDB-Tk subtree rendering |
| {mod}`thetaverse.pl.multivariate` | PCA, PCoA, NMDS helpers |
| {mod}`thetaverse.pl.specialized` | Sankey and related views |
| {mod}`thetaverse.pl.vfdb` | VFDB adapters |

```{eval-rst}
.. autosummary::
   :toctree: reference/pl
   :nosignatures:

   thetaverse.pl.downstream
   thetaverse.pl.advanced
   thetaverse.pl.ecology
   thetaverse.pl.functional
   thetaverse.pl.genome
   thetaverse.pl.multimodal
   thetaverse.pl.publication
   thetaverse.pl.qc
   thetaverse.pl.interactive
   thetaverse.pl.bakta_circular
   thetaverse.pl.base_plot
   thetaverse.pl.bio_logic
   thetaverse.pl.card
   thetaverse.pl.common
   thetaverse.pl.dbcan
   thetaverse.pl.eggnog
   thetaverse.pl.gtdb_subtree
   thetaverse.pl.multivariate
   thetaverse.pl.specialized
   thetaverse.pl.vfdb
```
