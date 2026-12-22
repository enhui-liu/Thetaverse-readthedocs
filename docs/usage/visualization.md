# Visualization grammar

Figures are another view of the same object. A composition bar, a PCoA or an
alpha-group test should replay from the slots the analysis namespaces already
filled — not a
second, disconnected plotting script.

Analysis results are written to `obs`, `obsm`, `varm`, `obsp` and `uns`;
plotting functions read those slots, apply a shared theme, and return a
matplotlib `Axes`. The same plot can later be rendered by an interactive
backend without changing the analysis code.

The page runs on the bundled synthetic tables. Files written by the examples
land in a `figures` folder next to the notebook.

```python
import thetaverse as tv
import numpy as np
import pandas as pd
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
DATA = ROOT / "docs" / "tutorials" / "data"
Path("figures").mkdir(exist_ok=True)

assert "sc" in tv.pl.list_palettes()
assert len(tv.pl.get_palette("sc", n=12)) == 12
print(tv.pl.list_palettes())
```

## Palettes and themes

Publication figures keep colour-blind Okabe–Ito (eight hues plus hatch).
For many-taxon stacked bars, pass a named palette or the notebook theme,
using public scientific palettes:

```python
tv.pl.palplot("sc")
```

Use `palette="sc"` or `theme="notebook"` on composition plots; `tv.pl.style("notebook")`
writes matplotlib rcParams when the plot extra is installed. `tv.pl.palplot("sc")`
previews a strip. `theme="nature"` uses Paul Tol's bright/muted family.
`phylum_colors` maps common GTDB/NCBI phylum labels (including
Firmicutes/Bacillota synonyms) and greys `Other` / `Unclassified`.

## A high-level composition plot

```python
tdata = tv.datasets.toy_taxonomy()
tdata = tv.pp.relative_abundance(tdata)

ax = tv.pl.composition(tdata, group_key="group", top_n=10, layer="relative")
```

`composition` (implemented by `plot_composition`) ranks features globally, pools the remainder as `Other`, and
uses one mean bar per group when `group_key` is supplied (`layout="group"`,
the default). Use `layout="sample"` or `tv.pl.sample_proportion` for
per-sample stacked bars ordered by group, with separators
between groups. Default grouped mean bars stay unchanged so publication
hashes do not move. Use `tv.pl.abundance_bar` when the figure should
not normalise to relative abundance.

```python
ax = tv.pl.sample_proportion(tdata, group_key="group", top_n=10, layer="relative")
ax = tv.pl.plot_composition(
    tdata, group_key="group", layout="sample", palette="sc", top_n=10
)
```

For rank-level taxonomy summaries, use `taxa_barplot` to collapse features
at an explicit rank before ranking and plotting. A rank column in `tdata.var`
is preferred; lineage strings in `tdata.var["taxonomy"]` (or another
`taxonomy_key`) are parsed when the rank is absent:

```python
ax = tv.pl.taxa_barplot(
    tdata,
    rank="phylum",
    group_key="group",
    top_n=12,
    layer="relative",
)
```

Grouped bars are means of the already collapsed taxon abundances. Missing
lineages are shown as `Unclassified`, and the remainder is retained as
`Other`; no taxonomy is inferred from feature names. Pass `layout="sample"`
to keep one bar per sample (ordered by `group_key`) or `palette="phylum"`
for GTDB/NCBI phylum colours. The same scientific collapse is used by the
Plotly backend, so the saved spec can be replayed as a self-contained
interactive figure without selecting a different Top-N set:

```python
figure = tv.pl.spec(
    "taxa_barplot", rank="phylum", group_key="group", top_n=12
).render(tdata, backend="plotly")
tv.pl.interactive.write_figure(figure, "figures/taxa-barplot.html")
```

## Inspect a complete diversity profile

`diversity.core_metrics` keeps its generated keys in a manifest, so one overview
section can render the exact alpha and beta results from the same rarefied
analysis:

```python
core = tv.diversity.core_metrics(
    tv.datasets.toy_taxonomy(),
    alpha_metrics=["observed", "shannon", "pielou"],
    beta_metrics=["braycurtis", "jaccard"],
    seed=7,
)
axes = tv.pl.core_metrics(core, group_key="group")
tv.pl.spec("core_metrics", group_key="group").to_json("figures/core-metrics.plot.json")
```

The panel count and PCoA keys come from `core.uns["core_metrics"]`; a
rank-deficient distance is retained as a zero-padded, explicitly labelled
ordination rather than silently omitted.

For a rooted phylogeny, the named `core_metrics_phylogenetic` section consumes
the corresponding tree-aware manifest and keeps the two UniFrac ordinations
visibly separate. The toy table ships without a tree, so a rooted caterpillar
tree is built over its feature names. Tip labels are quoted because the
lineage names contain the Newick terminator, and the branch lengths are
placeholders, not estimates:

```python
def rooted_tree(names):
    tree = f"'{names[0]}':1"
    for name in names[1:-1]:
        tree = f"({tree},'{name}':1):1"
    return f"({tree},'{names[-1]}':1):1;"


phylo_input = tv.datasets.toy_taxonomy(n_features=6)
phylo = tv.phylogeny.core_metrics_phylogenetic(
    phylo_input,
    rooted_tree(list(phylo_input.var_names)),
    sampling_depth="min",
    seed=7,
)
axes = tv.pl.core_metrics_phylogenetic(phylo, group_key="group")
tv.pl.spec("core_metrics_phylogenetic", group_key="group").to_json(
    "figures/core-metrics-phylogenetic.plot.json"
)
```

The same PlotSpec can be replayed with `backend="plotly"` when the interactive
extra is installed. It consumes stored coordinates and never recomputes a
tree or substitutes an ordinary distance.

## Inspect alpha-rarefaction uncertainty

`diversity.rarefaction_curve` stores both its summary and every repeated draw. Select
one metric explicitly when several were computed, then draw each sample or a
group mean with standard-deviation or empirical central intervals. The curves
are computed on the raw counts, not on a normalised table:

```python
raw = tv.datasets.toy_taxonomy()
tv.diversity.rarefaction_curve(
    raw,
    metric=["observed", "shannon"],
    n_depths=10,
    n_iter=20,
    seed=7,
)
ax = tv.pl.rarefaction(
    raw,
    metric="observed",
    group_key="group",
    summary="group",
    error="confidence",
)
figure = tv.pl.spec(
    "rarefaction",
    metric="observed",
    group_key="group",
    summary="group",
    error="confidence",
).render(raw, backend="plotly")
tv.pl.interactive.write_figure(figure, "figures/rarefaction.html")
```

The default analysis is without replacement. Curves end when a sample no
longer reaches the requested depth, and grouped bands summarize the samples
still eligible at each point. Both renderers read the same stored values; the
figure never substitutes a multinomial approximation or silently rounds a
relative-abundance table.

## Compare beta-diversity group evidence

After `diversity.beta_group_significance`, render the global and pairwise evidence as
an effect-stem section. Horizontal position preserves effect direction, line
style and marker shape distinguish corrected significance, and q-values remain
printed beside every comparison:

```python
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.diversity.beta_group_significance(
    tdata, group_key="group", distance_key="braycurtis", permutations=999
)
ax = tv.pl.beta_group_significance(tdata)
tv.pl.spec("beta_group_significance", alpha=0.05).to_json(
    "figures/beta-group-significance.plot.json"
)
```

When a PERMANOVA interaction was tested, the saved result's `tested_term` is
included in the title and the same `PlotSpec` can be replayed from a persisted
ThetaData object.

## Compare alpha-diversity group evidence

The alpha-group section exposes the global Kruskal-Wallis/ANOVA result and the
corresponding pairwise tests from `diversity.alpha_group_significance`. Global
eta-squared and pairwise rank-biserial (or mean-difference) effects are kept
explicit in the row labels when their scales differ:

```python
tv.diversity.alpha_group_significance(tdata, group_key="group", metric="shannon")
ax = tv.pl.alpha_group_significance(tdata, order="qvalue")
tv.pl.spec("alpha_group_significance", alpha=0.05).to_json(
    "figures/alpha-group-significance.plot.json"
)
```

As with the beta section, marker shape, line style, fill and printed q-values
remain available when the figure is printed without colour.

## Prevalence and abundance together

The dot plot exposes two quantities at once: dot size is the fraction of
samples in a group where a feature is detected, while colour is the mean
abundance.

```python
tv.pl.dotplot(tdata, group_key="group", top_n=20, layer="relative")
```

This is often a better first view than a long table of means because rare,
high-abundance features and common, low-abundance features are distinguishable.

## Choose the ordination dimensionality

After `tv.ordination.pca` (or `tv.ordination.pcoa`), inspect the stored variance series before
deciding how many axes to carry into a downstream model or figure:

```python
tv.ordination.pca(tdata, n_components=8)
ax = tv.pl.pca_variance_ratio(tdata, n_pcs=8)
```

Bars show each component's contribution and the diamond line shows cumulative
variance. The values come directly from `uns["pca_variance"]` (or the matching
ordination key), so the plot cannot silently recompute a different embedding.

To explain what a component means biologically, rank its feature loadings from
the aligned `varm` result produced by the same PCA run:

```python
ax = tv.pl.pca_loadings(
    tdata,
    component="PC1",
    n_top=20,
    label_key="genus",  # optional column in tdata.var
)
```

Bars are selected by absolute loading but retain their sign and a zero line.
Features excluded by `use_highly_variable=True` remain missing in `varm` and
are omitted explicitly; no hidden imputation or second PCA is performed. The
section is also available as `tv.pl.spec("pca_loadings", ...)` and through the
Plotly backend.

For a categorical sample annotation, the ordination section can also expose
group spread and centroids without changing the stored coordinates:

```python
tv.ordination.pcoa(tdata, n_components=3)
ax = tv.pl.ordination(
    tdata,
    key="pcoa",
    color="group",
    ellipse="confidence",
    ellipse_level=0.95,
    show_centroids=True,
)
```

`"sd"` draws one bivariate standard-deviation ellipse; `"confidence"` is a
normal-theory visual guide at the requested level, not a permutation test or a
claim that groups are normally distributed. At least three finite,
non-collinear samples are required per group for an ellipse. Numeric colour
columns and missing group labels are rejected when an overlay is requested.
The same options are preserved by a JSON `PlotSpec` and the optional Plotly
backend.

Pass three distinct components for an Emperor-style 3D view. Matplotlib emits
a static 3D projection, while Plotly produces a rotatable figure from the same
specification:

```python
view = tv.pl.spec(
    "ordination",
    key="pcoa",
    components=(0, 1, 2),
    color="group",
    ellipse="confidence",
    show_centroids=True,
)
figure = view.render(tdata, backend="plotly")
tv.pl.interactive.write_figure(figure, "figures/ordination-3d.html")
```

In three dimensions the group envelopes are covariance ellipsoids and require
at least four finite, non-coplanar samples per group. Their confidence radius
is a normal-theory geometric guide; apparent 3D separation still does not
replace PERMANOVA or PERMDISP.

To connect the same PCoA geometry back to the measured taxa or features, first
derive feature scores from the exact relative-frequency table used to compute
the distance matrix:

```python
relative = tv.pp.relative_abundance(tv.datasets.toy_taxonomy())
tv.diversity.beta_diversity(relative, metric="braycurtis")
tv.ordination.pcoa(relative, distance_key="braycurtis", n_components=3)
tv.ordination.pcoa_biplot(relative)

ax = tv.pl.ordination_biplot(
    relative,
    color="group",
    top_n=10,
    label_key="genus",  # optional column in relative.var
)
figure = tv.pl.spec(
    "ordination_biplot",
    components=(0, 1, 2),
    color="group",
    top_n=10,
).render(relative, backend="plotly")
tv.pl.interactive.write_figure(figure, "figures/ordination-biplot.html")
```

`ordination.pcoa_biplot` fails closed on counts, reordered samples, missing PCoA
eigenvalues or non-closed compositions; it never performs hidden
normalization. The feature vectors are stored in aligned
`varm["pcoa_biplot"]`, and both rendering backends choose the same strongest
projected vectors from that evidence. Arrow direction and length describe the
projection only: they are not a differential-abundance, significance or
causal result.

## Inspect beta-rarefaction stability

After {func}`~thetaverse.diversity.beta_rarefaction`, show sampling sensitivity as a
single replayable three-panel section:

```python
tv.diversity.beta_rarefaction(
    raw, sampling_depth=500, metric="braycurtis", iterations=10, seed=7
)
view = tv.pl.spec(
    "beta_rarefaction",
    color="group",
    error="confidence",
    max_clusters=20,
)
axes = view.render(raw)
interactive = view.render(raw, backend="plotly")
tv.pl.interactive.write_figure(interactive, "figures/beta-rarefaction.html")
```

The left panel uses aligned mean PCoA coordinates and component-wise repeated-
trial uncertainty; the centre panel contains all pairwise trial distance
correlations; the right panel reports support for the first trial's internal
UPGMA clades or NJ splits. Grey/blank correlation cells mean the statistic was
undefined for constant distances. The plot reads stored evidence only and
does not rerun rarefaction, PCoA or clustering.

## Explain marker, taxon and pathway scores

After `tv.ml.score_features`, the feature-set score section keeps the score
formula visible while showing the distribution for every sample. Explicit
control sets are rendered as target-minus-control scores around a zero line;
group colours, marker shapes and hatches are redundant encodings, so the
comparison remains readable when printed without colour:

```python
markers = list(tdata.var_names)
tv.ml.score_features(
    tdata,
    {"marker_set": markers[:5], "second_set": markers[5:10]},
    control_sets={"marker_set": markers[10:15], "second_set": markers[15:20]},
    layer="relative",
)
ax = tv.pl.feature_scores(tdata, group_key="group")
```

`feature_scores` reads the sample-indexed `uns["feature_scores"]` table and
rejects misaligned or non-finite results rather than silently reordering them.
Use `tv.pl.spec("feature_scores", group_key="group")` to save and replay the
same rendering contract in a report.

## Explain a portable classifier

Portable Logistic models retain their selected features and signed coefficients;
linear SVM models retain pairwise coefficients, while RBF, polynomial and
sigmoid SVM models retain support-vector state (and therefore have no coefficient
plot). RandomForest and
GradientBoosting models retain validated tree arrays and
feature importances in the
JSON-safe `uns["classifier_model"]` artifact. Plot the strongest model effects
without loading estimator code:

```python
tv.ml.fit_classifier(tdata, group_key="group", scale=True)
ax = tv.pl.classifier_coefficients(tdata, top_n=15)
```

The section verifies the artifact hash before rendering. Positive/negative contributions are encoded by sign and hatch as well as colour.
For multiclass Logistic models, pass `class_name` to inspect one class explicitly.
RandomForest and GradientBoosting bars show non-negative mean-decrease-in-
impurity importances; linear SVM bars show mean absolute pairwise
coefficients.

For nonlinear models, use the model-agnostic permutation section. It reruns
the same portable prediction for each feature shuffle and reports the mean
decrease in accuracy (or balanced accuracy) with repeat standard deviations:

```python
tv.ml.classifier_permutation_importance(
    tdata,
    group_key="group",
    scoring="balanced_accuracy",
    n_repeats=10,
    seed=7,
)
ax = tv.pl.classifier_permutation_importance(tdata, top_n=15)
tv.pl.spec("classifier_permutation_importance", top_n=15).to_json(
    "figures/classifier-permutation.plot.json"
)
```

Positive bars mean that shuffling harmed the observed score; negative bars
are retained as an honest indication that a shuffle improved this finite
sample. The computation never mutates the source assay and works for RBF,
polynomial and sigmoid SVM, linear SVM, Logistic and tree artifacts.

## Show ranked group markers

After `tv.ml.rank_features_groups`, the ranking section draws the strongest
per-group scores and prints each feature's FDR. Use `group` to focus on one
contrast; omitting it keeps all groups visible with redundant labels, colour
and hatch encodings:

```python
tv.ml.rank_features_groups(tdata, group_key="group", n_top_features=20)
ax = tv.pl.ranked_features(tdata, group="group_0", top_n=10)
```

Feature heatmaps and enrichment dot plots use the same contract for functional
profiles (KEGG/COG/ARG/CAZyme) and differential results. The dot plot takes a
long-form table with one term, one effect and one adjusted p-value per row:

```python
tv.pl.heatmap(tdata, group_key="group", top_n=30, layer="relative")

enrichment_table = pd.DataFrame(
    {
        "pathway": [
            "carbon fixation",
            "nitrogen metabolism",
            "amino acid metabolism",
            "fermentation",
            "transport",
        ],
        "effect": [1.8, -1.2, 0.4, 2.1, -0.3],
        "qvalue": [0.001, 0.02, 0.5, 0.0005, 0.8],
        "n_in_set": [4, 3, 2, 5, 1],
    }
)
tv.pl.enrichment_dotplot(enrichment_table, term="pathway", effect="effect", pvalue="qvalue")
```

## Inspect a hurdle differential screen

The two-part count model keeps detection and positive abundance as separate
pieces of evidence. Render both coefficients together after a hurdle fit; the
figure title reports how many successful rows are shown and how many failed or
incomplete fits were omitted from the plotted evidence. A zero-heavy count
table is generated for this screen:

```python
rng = np.random.default_rng(11)
samples = [f"S{i:02d}" for i in range(24)]
features = [f"taxon_{i:03d}" for i in range(80)]
counts = pd.DataFrame(
    rng.negative_binomial(6, 0.25, size=(24, 80)).astype(float),
    index=samples,
    columns=features,
)
counts.iloc[:12, :8] *= 5
counts[rng.random(counts.shape) < 0.3] = 0.0
zero_heavy = tv.ThetaData(
    counts,
    obs=pd.DataFrame({"group": ["case"] * 12 + ["ctrl"] * 12}, index=samples),
    assay_type="taxonomy",
    entity_type="Sample",
    measurement_type="read_count",
    unit="reads",
)
zero_heavy = tv.pp.relative_abundance(zero_heavy)
tv.differential.differential_abundance(
    zero_heavy,
    group_key="group",
    method="hurdle_glm",
    layer="counts",
)
axes = tv.pl.hurdle_components(zero_heavy, top_n=12)
```

Filled circles mark features below the requested FDR threshold and `X` markers
mark the remaining successful fits. Orange/blue indicate the sign of each
component effect, while the full result table in `uns["differential_abundance"]`
retains every `fit_status` for audit and export.
The same rendering can be saved and replayed as
`tv.pl.spec("hurdle_components", top_n=12)`.

For a profile created by {func}`~thetaverse.enzyme.functional_profile`, the
dedicated pathway section keeps the functional meaning visible instead of
presenting categories as anonymous features:

```python
ko_counts = tv.ThetaData(
    rng.integers(10, 200, size=(12, 6)).astype(float),
    obs=pd.DataFrame({"group": ["case"] * 6 + ["ctrl"] * 6}, index=samples[:12]),
    obs_names=samples[:12],
    var_names=[f"K0000{i}" for i in range(1, 7)],
    assay_type="ko",
    entity_type="Sample",
    measurement_type="gene_count",
    unit="copies",
)
ko_to_pathway = {
    "K00001": "carbon fixation",
    "K00002": "carbon fixation",
    "K00003": "carbon fixation",
    "K00004": "nitrogen metabolism",
    "K00005": "nitrogen metabolism",
    "K00006": "amino acid metabolism",
}
pathways = tv.enzyme.functional_profile(ko_counts, ko_to_pathway, inplace=False)
ax = tv.pl.functional_profile(pathways, group_key="group", top_n=20)
```

The heatmap uses group means when `group_key` is supplied, stable first-seen
group ordering, optional per-sample normalization, and `(n=...)` labels from
`var["n_source_features"]`. Use `tv.pl.spec("functional_profile", ...)` to
save the same rendering contract for a report or later backend.

The `pl` sections also include individual-sample abundance bars, distance
heatmaps and cross-assay association matrices. Long-form enrichment and
association inputs are checked for required finite numeric columns before
rendering.

## Screen MAG quality with CheckM/CheckM2 evidence

Use the normalized MAG-quality reader to make completeness and contamination
auditable in one panel. Every genome remains on the chart, including low-
quality bins; marker shape and colour redundantly encode the screen tier.

```python
quality = tv.mag.read_mag_quality(DATA / "mag" / "mag_quality.tsv")
screen = tv.mag.summarize_mag_quality(quality)
print(screen[["genome", "quality_score", "quality_tier"]].to_string(index=False))
ax = tv.pl.mag_quality(quality, label_top=5)
```

For a worked example, see the
[CheckM2 upstream repository](https://github.com/chklovski/CheckM2).

The default high screen is ≥90% completeness and ≤5% contamination; the
medium screen is ≥50% and ≤10%. These are configurable marker thresholds, not
a full MIMAG-quality certification. Completeness/contamination alone cannot
establish rRNA/tRNA, strain-heterogeneity or other required evidence. The
serializable equivalent is `tv.pl.spec("mag_quality", label_top=5)`.

When those marker columns are available, use the dedicated MIMAG evidence
section. The bundled table carries completeness and contamination only, so the
marker columns are added here for the two genomes that were assessed:

```python
markers = quality.assign(
    rrna_5s=[1, 1, 0, np.nan, np.nan, np.nan],
    rrna_16s=[1, 1, 0, np.nan, np.nan, np.nan],
    rrna_23s=[1, 0, 1, np.nan, np.nan, np.nan],
    trna_count=[18, 22, 5, np.nan, np.nan, np.nan],
    strain_heterogeneity=[0.4, 1.1, 6.2, np.nan, np.nan, np.nan],
)
evidence = tv.mag.summarize_mimag_quality(
    markers,
    rrna_5s_col="rrna_5s",
    rrna_16s_col="rrna_16s",
    rrna_23s_col="rrna_23s",
    trna_count_col="trna_count",
    strain_heterogeneity_col="strain_heterogeneity",
)
ax = tv.pl.mimag_quality(evidence)
```

The plot uses the explicit `high-quality-evidence`, `medium-screen` and
`low-screen` tiers. Missing marker values stay visible as
`insufficient_evidence`; the title and annotation deliberately avoid calling the
output a MIMAG certification.

## Preserve every subject in a longitudinal view

The repeated-measures views need subjects and visit times. Eight participants
with three visits each are laid over a 24-sample table, and the plotted metric
is the stored Shannon diversity:

```python
longitudinal = tv.datasets.toy_taxonomy(n_samples=24, n_features=30)
longitudinal.obs["participant_id"] = [f"P{i % 8:02d}" for i in range(24)]
longitudinal.obs["day"] = [0] * 8 + [7] * 8 + [14] * 8
longitudinal.obs["treatment"] = ["control", "treated"] * 12
tv.diversity.alpha_diversity(longitudinal, metric=["shannon"])
longitudinal.obs["detected"] = (
    longitudinal.obs["alpha_diversity_shannon"]
    > longitudinal.obs["alpha_diversity_shannon"].median()
).astype(int)

ax = tv.pl.longitudinal_volatility(
    longitudinal,
    subject="participant_id",
    time="day",
    metric="alpha_diversity_shannon",
    group="treatment",
    aggregate="mean",
    uncertainty="sem",
)
```

Thin spaghetti lines retain the individual trajectories; stronger group lines
use marker and line-style identity in addition to colour. `uncertainty="iqr"`
provides a robust median-compatible band, while `None` disables it. A state
with only one observation has no SEM band instead of a fabricated zero-width
interval. The serialisable form is
`tv.pl.spec("longitudinal_volatility", subject=..., time=..., metric=...)`.

## Inspect every longitudinal model effect

```python
model = tv.longitudinal.linear_mixed_effects(
    longitudinal,
    subject="participant_id",
    time="day",
    metric="alpha_diversity_shannon",
    covariates=("treatment",),
)
ax = tv.pl.longitudinal_effects(model)
```

The forest plot keeps every non-intercept term by default, shows its confidence
interval against zero and pairs colour/fill with circle/diamond marker identity
for the declared significance threshold. It also accepts the persisted
ThetaData/AnnData result directly. Use
`tv.pl.spec("longitudinal_effects", include_intercept=True)` for a serialisable
rendering request.

The same forest renderer accepts the auditable result from
`tv.longitudinal.generalized_mixed_effects` (binomial detection or Poisson count
screening), including its fixed-effect intervals and convergence-aware title:

```python
model = tv.longitudinal.generalized_mixed_effects(
    longitudinal,
    subject="participant_id",
    time="day",
    metric="detected",
    family="binomial",
)
ax = tv.pl.longitudinal_effects(model)
```

The generalized model's fitted values and random-intercept scales remain in
`model.observations` and `model.variance_components` for custom diagnostic
figures; do not treat a non-converged fit as interpretable evidence.

It also accepts `tv.longitudinal.time_varying_exposure_effects`; the resulting
`exposure_within` and `exposure_between` terms are labelled directly in the
forest plot, while the observation table remains available for trajectory or
residual diagnostics.

The same forest section accepts `tv.longitudinal.nonlinear_mixed_effects`, labelling the
selected trajectory-family parameters (`baseline`, `amplitude`, `rate`, or
their sigmoidal equivalents) with their local confidence intervals:

```python
trajectory = tv.longitudinal.nonlinear_mixed_effects(
    longitudinal, subject="participant_id", time="day",
    metric="alpha_diversity_shannon", family="saturating",
)
ax = tv.pl.longitudinal_effects(trajectory)
```

For a feature-wise screen, the same forest section accepts the returned
`GeneralizedMixedEffectsScreenResult`; pass `max_terms` or filter its
`(feature, term)` coefficient table first when rendering a large assay. The
screen's `feature_summary` is the authoritative place to inspect failed and
non-converged features.

## Cross-cohort prediction without a flattering average

Plot the result returned by `cross_cohort_classify` directly. The published
five-study cohort table ships with the tutorials and carries the outcome and
the study label in its sample metadata:

```python
cohort = tv.io.read_abundance_table(
    DATA / "mmuphin_crc_features.tsv",
    sample_metadata=DATA / "mmuphin_crc_samples.tsv",
)
print(cohort.shape, cohort.obs["study_id"].value_counts().to_dict())
result = tv.ml.cross_cohort_classify(
    cohort,
    group_key="study_condition",
    cohort_key="study_id",
    positive_class="CRC",
    seed=7,
)
print(result["folds"][["held_out_cohort", "n_test", "score", "baseline"]])
ax = tv.pl.cross_cohort_performance(result, target=0.70)
```

The lollipop chart retains every held-out cohort and separately marks chance,
the target, macro mean and weakest fold. A circle denotes a cohort at or above
the target; an `X` denotes one below it, so colour is not the only status cue.
The function also accepts `result["folds"]` and is serialisable as
`tv.pl.spec("cross_cohort_performance", target=0.70)`.
The same visualizer accepts a `predefined_split_classify` result directly and
renders the declared train-to-test label, held-out score, baseline, target and
test-sample count without inventing cohort folds.

## Themes and publication output

Themes are process-wide only when explicitly selected; a context manager keeps
notebooks reproducible:

```python
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.neighbors(tdata, distance_key="braycurtis", n_neighbors=10)
tv.ordination.umap(tdata, distance_key="braycurtis", n_neighbors=10, seed=7)

with tv.pl.theme_context("publication"):
    ax = tv.pl.ordination(tdata, color="group", save="figures/pcoa.svg")
    # After ordination.umap(...), the plotting shortcut targets obsm["umap"].
    ax = tv.pl.umap(tdata, color="group", save="figures/umap.svg")
print(sorted(path.name for path in Path("figures").glob("*.svg")))
```

Available built-ins are `publication`, `presentation` and `colorblind`.
`tv.pl.save_figure` validates common publication formats (`png`, `pdf`, `svg`)
and applies tight bounding boxes.

Categorical ordinations use both colour and marker shape, rarefaction groups
use colour and line style, and stacked composition/abundance bars use colour
and hatch patterns. Continuous heatmaps and dot plots retain labelled colour
bars and can be exported with their complete underlying table. These
choices follow WCAG's rule that colour must not be the sole carrier of
information; they do not turn a matplotlib figure into a WCAG-certified web
page.

## Serializable plot specifications

A `PlotSpec` records the plot kind and parameters independently of the
matplotlib object. Save it beside a report or configuration file and render it
again later:

```python
plot = tv.pl.spec("ordination", color="group", key="pcoa")
plot.to_json("figures/pcoa.plot.json")
plot.render(tdata)
```

Specs are deliberately small and JSON-compatible, so the same definition can be
replayed by a notebook, report or command-line job. The optional Plotly
backend is available for the core ecology, functional-profile, classifier and evidence sections listed in
`tv.pl.interactive.SUPPORTED_KINDS`:

```python
print(tv.pl.interactive.SUPPORTED_KINDS)
interactive = tv.pl.spec("ordination", color="group", key="pcoa")
figure = interactive.render(tdata, backend="plotly")
tv.pl.interactive.write_figure(figure, "figures/pcoa.html")
```

HTML output is self-contained (Plotly.js is embedded), so it can be opened
offline or attached to a review bundle. JSON output is useful when a web
application owns the final layout; PNG/PDF/SVG/WebP export uses the optional
Kaleido dependency. Unsupported sections fail explicitly instead of silently
falling back to a different figure, while all scientific selections (result
keys, grouping columns, metrics and thresholds) remain the same as in the
matplotlib spec. Taxonomic composition is part
of this backend-neutral set rather than a matplotlib-only special case.

## Plot sections

The public plotting surface is organised by scientific task:

| Section | Examples |
| --- | --- |
| `pl.ecology` | composition, diversity, ordination, prevalence |
| `pl.functional` | ARG/CAZyme bubbles, enrichment, pathway profiles and pathway heatmaps |
| `pl.genome` | taxonomy trees, ANI/quality, circular genomes |
| `pl.multimodal` | cross-assay heatmaps, associations, paired ordinations |
| `pl.qc` | library size, missingness, outliers and batch diagnostics |
| `pl.publication` | themes, panels, legends and vector export |

The current release exposes the first task-oriented functions through
`thetaverse.pl.ecology`, `thetaverse.pl.qc`, `thetaverse.pl.multimodal` and
`thetaverse.pl.publication` sections; per-tool adapters remain available and reuse the
shared plotting primitives.

For a reproducible figure, the same `PlotSpec` contract serialises kind and
parameters to JSON and replays them against any compatible backend:

```python
tv.pl.spec("dotplot", group_key="group", top_n=20).to_json(
    "figures/dotplot.plot.json"
)
```

## Scientific safeguards

Before plotting, validate the matrix and choose the layer deliberately. Count
and relative-abundance layers are appropriate for composition plots; a CLR
layer is not. High-level plots should show sample counts, effect sizes and
multiple-testing information where those results are available. Every report
should retain the plot parameters and the provenance of the data used to draw
it.
