# Analysis

Downstream microbial analysis lives here: diversity, composition, differential
abundance, and asking whether two tables from the same samples agree. The
functions are the usual community and compositional tests, written onto
`ThetaData` so a notebook stays one object. They are not a new statistical
school.

Application-layer entry (after species / function / MAG tables exist):
{doc}`applications/community`. This page is the function-level contract.

The analysis verbs live in three task namespaces:
{mod}`thetaverse.diversity` (alpha / beta diversity, rarefaction, group
tests), {mod}`thetaverse.ordination` (PCA / PCoA / NMDS, neighbour graphs,
embeddings, clustering) and {mod}`thetaverse.differential` (differential
abundance models and screens). They compute from `tdata.X` and write results
onto the same object. The core is numpy / scipy; scikit-bio, ANCOM-BC,
scikit-learn, graph backends, and UMAP are optional extras. `ordination.umap`
and `ordination.cluster` consume
explicit matrices already stored in `obsp`, preserving the selected sample
geometry.

The examples run on the bundled synthetic count table (24 samples, 60
lineage-named features, groups `case` and `ctrl`). The reader declares the
values as read counts, which rarefaction verifies before subsampling.

```python
import thetaverse as tv
import numpy as np
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
DATA = ROOT / "docs" / "tutorials" / "data"

tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv",
    sample_metadata=DATA / "samples.tsv",
    assay_type="taxonomy",
    measurement_type="read_count",
    unit="reads",  # declare integer counts so rarefaction can verify them
)
print(tdata)
```

```python
tv.diversity.alpha_diversity(
    tdata,
    metric=["shannon", "simpson", "observed"],
    chunk_size=4096,  # optional bounded sample-axis execution
)
tv.diversity.alpha_group_significance(tdata, group_key="group", metric="shannon")
tv.diversity.beta_diversity(tdata, metric="braycurtis")
# For a very wide assay, accumulate distances over feature blocks while
# retaining the same sample-by-sample geometry.
tv.diversity.beta_diversity(tdata, metric="braycurtis", chunk_size=4096)
tv.diversity.rarefaction_curve(tdata, n_depths=10, n_iter=20, chunk_size=4096)
tv.ordination.neighbors(tdata, distance_key="braycurtis", n_neighbors=15)
tv.ordination.spectral_embedding(tdata, connectivity_key="neighbors_connectivities")
tv.ordination.umap(tdata, distance_key="braycurtis", n_neighbors=15, seed=7)
tv.ordination.cluster(tdata, connectivity_key="neighbors_connectivities", method="leiden")
tv.ordination.pcoa(tdata)
tv.diversity.permanova(tdata, group_key="group")
```

```python
# ``chunk_size`` also works for backed dense tables and native CSR assays;
# output rows stay aligned to the original sample order.

# Reproducible first-pass community profile (returns a new ThetaData by default).
core = tv.diversity.core_metrics(
    tdata,
    sampling_depth="min",
    alpha_metrics=["observed", "shannon", "pielou"],
    beta_metrics=["braycurtis", "jaccard"],
    seed=7,
    chunk_size=4096,          # observation windows for rarefaction/alpha
    feature_chunk_size=4096,  # feature blocks for beta distances
)
tv.pl.core_metrics(core, group_key="group")
```

The bundled table ships without a phylogeny, so a rooted tree is built over its
feature names. Tip labels are quoted because the lineage names contain the
Newick terminator, and the branch lengths are placeholders, not estimates.

```python
def rooted_tree(names):
    tree = f"'{names[0]}':1"
    for name in names[1:-1]:
        tree = f"({tree},'{name}':1):1"
    return f"({tree},'{names[-1]}':1):1;"


phylo_core = tv.phylogeny.core_metrics_phylogenetic(
    tdata, rooted_tree(list(tdata.var_names)), sampling_depth="min", chunk_size=4096
)
print(phylo_core.shape, sorted(phylo_core.obsp))
tv.diversity.permdisp(tdata, group_key="group")  # check unequal within-group spread
```

The adjusted and repeated-measures models below need design columns. The
bundled table carries `group`, `batch` and `site` only, so the remaining
columns are generated here and are not study data.

```python
rng = np.random.default_rng(0)
tdata.obs["age"] = rng.integers(20, 65, tdata.n_obs)

tv.diversity.beta_group_significance(
    tdata,
    group_key="group",
    distance_key="braycurtis",
    method="permanova",
    strata_key="batch",  # optional within-batch label permutations
    covariates=("age",),  # optional additive nuisance metadata
)
# The equivalent explicit additive formula is:
# tv.diversity.permanova(tdata, group_key="group", formula="group ~ age + batch")
# To test whether the group effect changes with one metadata variable, use the
# explicit interaction boundary (main effects are included automatically):
# tv.diversity.permanova(tdata, group_key="group", interaction="time")
```

```python
hits = tv.differential.differential_abundance(tdata, group_key="group", method="wilcoxon")
print(hits.shape)

# scikit-bio ANCOM: explicit zero handling and retained pairwise evidence.
ancom_hits = tv.differential.ancom(tdata, group_key="group", pseudocount="auto")
tv.pl.ancom(tdata, top_n=20)

# Bias-corrected ANCOM-BC (requires ``thetaverse[composition]`` / scikit-bio >= 0.7.1).
# The formula uses columns in tdata.obs; grouping adds an optional global test.
ancombc_hits = tv.differential.ancombc(
    tdata,
    formula="group",
    pseudocount="auto",
)
print(ancombc_hits.shape)
# Pass grouping="group" when that column has at least three levels.

# Keep the original zero pattern visible before pseudocounting.
structural = tv.differential.structural_zeros(tdata, group_key="group")
tv.pl.structural_zeros(tdata, top_n=20)
```

```python
levels = sorted(tdata.obs["group"].unique())

# Posterior-draw Dirichlet-multinomial contrast (requires composition extra).
dirmult = tv.differential.dirmult_ttest(
    tdata,
    group_key="group",
    treatment=levels[0],
    reference=levels[1],
    draws=128,
    seed=7,
)
tv.pl.dirmult_ttest(tdata, top_n=20)
```

```python
# Repeated samples: mixed-effects Dirichlet-multinomial model. Eight subjects
# with three visits each are laid over the 24 samples.
tdata.obs["subject"] = [f"P{i % 8:02d}" for i in range(tdata.n_obs)]
tdata.obs["time"] = [0] * 8 + [7] * 8 + [14] * 8
tdata.obs["treatment"] = ["control", "treated"] * 12
lme = tv.longitudinal.dirmult_lme(
    tdata,
    formula="time + treatment",
    group_key="subject",
    draws=128,
    seed=7,
)
tv.pl.dirmult_lme(tdata, top_n=20)
print(lme.shape)
```

```python
# Donor-level count-preserving pseudobulk; source tdata is unchanged.
tdata.obs["donor"] = tdata.obs["subject"]
pseudobulk = tv.integrate.aggregate_samples(tdata, by="donor", agg="sum")
print(pseudobulk.shape)

# Per-group feature ranking against the rest (or an explicit reference).
ranked = tv.ml.rank_features_groups(
    tdata, group_key="group", reference="rest", n_top_features=20,
    chunk_size=4096,
)
print(ranked.shape)

# Score explicit marker/pathway sets; controls are never sampled implicitly.
# The sets are named by position here because this table holds taxa.
markers = list(tdata.var_names)
scores = tv.ml.score_features(
    tdata,
    {"set_a": markers[:5], "set_b": markers[5:10]},
    control_sets={"set_a": markers[10:15], "set_b": markers[15:20]},
)
print(scores.round(4).head())
```

```python
# Explicit compositional contrast (zeros get a documented CLR pseudocount).
clr_hits = tv.differential.differential_abundance(
    tdata, group_key="group", method="clr_welch", pseudocount="auto"
)
print(clr_hits.shape)

# Adjust the group contrast for sample metadata (numeric or categorical).
clr_adjusted = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="clr_ols",
    covariates=("batch",),
    pseudocount="auto",
)
print(clr_adjusted.shape)

# Count-aware exploratory model (requires the optional statsmodels extra).
nb_hits = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="nb_glm",
    covariates=("batch",),
    dispersion=1.0,
)
print(nb_hits.shape)
```

```python
# Two-part detection/positive-count screen for zero-heavy tables.
hurdle_hits = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="hurdle_glm",
    covariates=("batch",),
    dispersion=1.0,
)
print(hurdle_hits.shape)

# Formal hurdle positive component conditional on count > 0.
truncated_hurdle_hits = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="hurdle_ztnb",
    covariates=("batch",),
    dispersion=1.0,
)
print(truncated_hurdle_hits.shape)
```

```python
# Repeated-measures contrast (one sample per subject and visit). Twelve
# subjects each contribute one "before" and one "after" sample.
tdata.obs["subject_id"] = [f"S{i % 12:02d}" for i in range(tdata.n_obs)]
tdata.obs["visit"] = ["before"] * 12 + ["after"] * 12
paired_hits = tv.differential.paired_differential_abundance(
    tdata,
    group_key="visit",
    subject_key="subject_id",
    group_a="before",
    group_b="after",
)
print(paired_hits.shape)

# Optional count-aware repeated-measures screen (requires [longitudinal]).
# Relative abundance keeps the raw counts in layers["counts"].
paired = tv.pp.relative_abundance(tdata)
paired_nb_hits = tv.differential.paired_differential_abundance(
    paired,
    group_key="visit",
    subject_key="subject_id",
    method="nb_gee",
    layer="counts",
    dispersion=1.0,
)
print(paired_nb_hits.shape)
```

```python
# Taxonomy-aware signed co-occurrence graph with auditable Zi/Pi roles.
ranks = tv.taxonomy.split_taxonomy(tdata.var_names)
tdata.var["phylum"] = ranks["phylum"].to_numpy()
network = tv.network.cooccurrence_network_tdata(
    tdata,
    taxonomy_key="phylum",
    rank="p",
    max_features=200,  # explicit bound for a very wide table
)
print(sorted(network))
tv.pl.cooccurrence_network(tdata, label_top=20)
```

```python
# Feature-wise community summaries can stream wide assays by feature blocks.
core_table = tv.diversity.core_microbiome(tdata, prevalence=0.5, chunk_size=4096)
top_table = tv.diversity.top_features(tdata, n=50, by="mean", chunk_size=4096)
print(core_table.shape, top_table.shape)
print(top_table.head())
```

## Where results land

After `tv.pp.highly_variable_features`, call `tv.ordination.pca(...,
use_highly_variable=True)` to keep the reduced feature space explicit. PCA
loadings are indexed by the selected features, while the original table and
its full `var` annotation remain available when `subset=False`.

| Call | Slot |
| --- | --- |
| {func}`~thetaverse.diversity.alpha_diversity` | `obs` columns + `uns` summary |
| {func}`~thetaverse.diversity.core_metrics` | new rarefied object with `uns["core_metrics"]`, alpha table, beta `obsp` matrices and PCoA `obsm` coordinates |
| {func}`~thetaverse.phylogeny.core_metrics_phylogenetic` | tree-aware rarefied object with Faith's PD, weighted/unweighted UniFrac, both PCoAs and a serialisable manifest |
| {func}`~thetaverse.diversity.beta_rarefaction` | repeated beta-distance/PCoA evidence, mean distance, aligned-coordinate uncertainty, trial correlations and base-tree support |
| {func}`~thetaverse.diversity.alpha_group_significance` | `uns["alpha_group_significance"]` tidy global/pairwise table |
| {func}`~thetaverse.diversity.beta_group_significance` | `uns["beta_group_significance"]` tidy global/pairwise distance-test table |
| {func}`~thetaverse.diversity.beta_diversity` | `obsp[metric]` |
| {func}`~thetaverse.ordination.pcoa` / `pca` / `nmds` | `obsm` + `uns` variance; PCA also writes aligned `varm` loadings |
| {func}`~thetaverse.ordination.neighbors` | `obsp["neighbors_distances"]` + `obsp["neighbors_connectivities"]` + `uns["neighbors"]` |
| {func}`~thetaverse.ordination.spectral_embedding` | `obsm["spectral"]` + `uns["spectral_eigenvalues"]` |
| {func}`~thetaverse.ordination.umap` | `obsm["umap"]` + `obsp["umap_connectivities"]` + `uns["umap"]` |
| {func}`~thetaverse.ordination.cluster` | `obs["cluster"]` + `uns["cluster"]` |
| {func}`~thetaverse.integrate.aggregate_samples` | new grouped `ThetaData` / `SparseThetaData` with membership evidence in `obs` |
| {func}`~thetaverse.differential.differential_abundance` | `uns` table |
| {func}`~thetaverse.ml.rank_features_groups` | `uns["rank_features_groups"]` tidy table |
| {func}`~thetaverse.differential.paired_differential_abundance` | `uns` table + complete-pair evidence |
| {func}`~thetaverse.diversity.permanova` | `uns` |
| {func}`~thetaverse.diversity.permdisp` | `uns` |
| {func}`~thetaverse.longitudinal.first_differences` | `uns["longitudinal_differences"]` + returned tidy table |
| {func}`~thetaverse.longitudinal.linear_mixed_effects` | `uns["longitudinal_mixed_effects"]` + typed result |
| {func}`~thetaverse.enzyme.functional_profile` | a new `ThetaData` with `assay_type="pathway"` |
| {func}`~thetaverse.network.cooccurrence_network_tdata` | `uns["cooccurrence_network"]`: collapsed abundances, correlation/p-value matrices, signed edges, Zi/Pi roles and thresholds |

For very wide dense feature tables, pass `chunk_size` to `ordination.pca` to compute
the same ordination in bounded feature blocks. The two-pass path retains only
an `n_obs × n_obs` Gram matrix, one feature block and the final loadings; the
default `chunk_size=None` continues to use the ordinary SVD implementation.

## Phylogeny-aware diversity

Install `thetaverse[ordination]` for scikit-bio, then provide a rooted Newick
tree whose tip labels overlap the feature axis. The semantic preflight catches
unrooted trees, invalid branch lengths and insufficient feature overlap before
the optional backend runs. A three-feature count table is built so that its
feature names are the tip labels:

```python
rng = np.random.default_rng(0)
phylo = tv.ThetaData(
    rng.integers(50, 500, size=(8, 3)).astype(float),
    obs_names=[f"S{i:02d}" for i in range(8)],
    var_names=["f1", "f2", "f3"],
    assay_type="taxonomy",
    entity_type="Sample",
    measurement_type="read_count",
    unit="reads",
)
tree = "((f1:1,f2:1):1,f3:1);"
tv.phylogeny.faith_pd(phylo, tree)
tv.phylogeny.unifrac(phylo, tree, weighted=True)
phylo_core = tv.phylogeny.core_metrics_phylogenetic(
    phylo,
    tree,
    sampling_depth="min",
    seed=7,
)
print(phylo_core.shape, sorted(phylo_core.obsp))
```

Faith's PD is written to `obs`/`uns`; UniFrac is written to `obsp` under
`weighted_unifrac` or `unweighted_unifrac` (or an explicit `key_added`). Both
functions require non-negative abundances and preserve the full sample axis.
When `tdata` is a `SparseThetaData`, the feature table remains CSR and only
the one-row (Faith's PD) or two-row (UniFrac) shared-tip slice is materialised
for scikit-bio.

Prefer getters over string keys: {func}`~thetaverse.core.get_alpha_diversity`,
{func}`~thetaverse.core.get_ordination`,
{func}`~thetaverse.core.get_differential_abundance`,
{func}`~thetaverse.core.get_permdisp`,
{func}`~thetaverse.core.get_beta_group_significance`.

```python
print(tv.get_alpha_diversity(tdata).round(3).head())
print(tv.get_ordination(tdata).round(3).head())
print(tv.get_permdisp(tdata))
```

## Audit sequencing-depth sufficiency

Use repeated alpha rarefaction on the raw integer-count assay before choosing
a common depth. Ordinary rarefaction is without replacement; the multinomial
bootstrap is available only through an explicit flag:

```python
tv.diversity.rarefaction_curve(
    tdata,
    depths=[100, 500, 1_000, 5_000],
    metric=["observed", "shannon", "pielou"],
    n_iter=20,
    confidence_level=0.95,
    seed=7,
)
tv.pl.rarefaction(
    tdata,
    metric="observed",
    group_key="group",
    summary="group",
    error="confidence",
)
```

`uns["rarefaction_iterations"]` contains every sample/depth/metric draw;
`uns["rarefaction"]` is its plotting-ready summary and
`uns["rarefaction_metadata"]` records the hypergeometric sampling mode and
the number of eligible samples at each depth. Samples below an explicit depth
are absent only at that depth. This diagnostic helps choose sequencing depth;
it does not make rarefied data appropriate for differential-abundance models.

To inspect whether beta-diversity geometry and clustering are stable at one
candidate depth, run the matching repeated beta analysis:

```python
tv.diversity.beta_rarefaction(
    tdata,
    sampling_depth=5_000,
    metric="braycurtis",
    iterations=10,
    clustering_method="upgma",  # or real optional "nj"
    correlation_method="spearman",
    seed=7,
)
tv.pl.beta_rarefaction(
    tdata,
    color="group",
    error="confidence",
)
```

For phylogenetic stability, pass a rooted tree whose tip names match the
feature IDs. The ordinary beta-diversity result can remain non-phylogenetic;
the rarefaction metric is an explicit separate choice:

```python
tv.diversity.beta_rarefaction(
    tdata,
    sampling_depth=5_000,
    metric="weighted_unifrac",  # or "unweighted_unifrac"
    tree=rooted_tree(list(tdata.var_names)),
    iterations=10,
    seed=7,
)
```

The reference tree is trial one; the remaining trials determine its internal
clade or split support. All trial distances and Procrustes-aligned coordinates
remain in `uns`, while `obsp["beta_rarefaction_mean_distance"]` and
`obsm["beta_rarefaction_pcoa"]` provide labelled summaries. This is a
stability diagnostic, not a hypothesis test or evidence that rarefaction is
appropriate for differential-abundance modelling.

## Build an auditable functional profile

Genes, orthologs, families and pathway calls often arrive as a feature table
plus a separate annotation file. Use {func}`~thetaverse.enzyme.functional_profile`
to make that many-to-one step explicit and reusable. The mapping must assign
each source feature to one category; unmapped features fail by default so a
partial annotation cannot silently change the abundance scale. A small
ortholog count table stands in for the gene table:

```python
rng = np.random.default_rng(0)
ko_counts = tv.ThetaData(
    rng.integers(10, 200, size=(6, 5)).astype(float),
    obs_names=[f"S{i:02d}" for i in range(6)],
    var_names=["K00001", "K00002", "K00003", "K00004", "K00005"],
    assay_type="ko",
    entity_type="Sample",
    measurement_type="gene_count",
    unit="copies",
)
ko_to_pathway = {
    "K00001": "carbon fixation",
    "K00002": "carbon fixation",
    "K00003": "nitrogen metabolism",
}
pathways = tv.enzyme.functional_profile(
    ko_counts,
    ko_to_pathway,
    unmapped="drop",       # choose deliberately; "error" is the default
    min_features=2,
    chunk_size=4096,
    inplace=False,
)
print(pathways.shape, pathways.var_names.tolist())
print(pathways.var[["n_source_features", "source_features"]])
```

`taxonomy.collapse_features` and `enzyme.category_abundance` expose the same explicit
`chunk_size` boundary for taxonomy or annotation columns. The collapsed assay
keeps its source-feature counts and constant annotations, and a category-level
differential test still applies FDR after all categories have been assembled.

For very wide tables, the independent two-sample tests and Kruskal--Wallis
screen can process feature blocks explicitly:

```python
hits = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="wilcoxon",
    chunk_size=4096,
    inplace=False,
)
print(hits.shape)
```

The block size changes memory usage, not the group-wide FDR correction. CLR and
fitted-model methods reject this option because their transformations or
design matrices have a different axis contract.

The returned samples-by-category table keeps `n_source_features` and the
comma-separated `source_features` in `var`, records the mapping policy in
`uns["functional_profile"]`, and appends provenance. It is an ordinary
`ThetaData`, so relative abundance, differential abundance, ordination and
the existing `pl.functional` dotplot/heatmap functions can be applied without
another data model. Use `unmapped="unassigned"` when retaining the missing
annotation mass is scientifically preferable.

## Longitudinal change without losing the interval

For repeated measurements, identify the subject and numeric state columns and
choose exactly one observation metric or feature. The design below reuses the
eight participants and three visits created for the mixed model above:

```python
tdata.obs["participant_id"] = tdata.obs["subject"]
tdata.obs["day"] = tdata.obs["time"]
changes = tv.longitudinal.first_differences(
    tdata,
    subject="participant_id",
    time="day",
    metric="alpha_diversity_shannon",
    group="treatment",
)
changes
```

The row named by the later sample contains `difference`, `interval` and
`rate = difference / interval`. Set `baseline=0` to compare every non-baseline
sample with that subject's exact day-zero sample. The default sequential mode
does not pretend that a 1-day and a 30-day change are interchangeable.
Technical replicates at the same subject/state currently require an explicit
upstream resolution; ThetaVerse will not pick one randomly.

## Covariate-adjusted longitudinal effects

Install `thetaverse[longitudinal]`, then fit a random subject intercept with
optional fixed covariates:

```python
model = tv.longitudinal.linear_mixed_effects(
    tdata,
    subject="participant_id",
    time="day",
    metric="alpha_diversity_shannon",
    covariates=("treatment", "site"),
    interaction="time",
    reference_levels={"treatment": "control"},
)
model.coefficients
model.variance_components
model.observations[["observed", "population_fitted", "conditional_fitted", "residual"]]
```

`interaction="time"` adds each time-by-covariate interaction without creating
all covariate-by-covariate combinations; `"all"` gives the full
factorial and `"none"` is additive. Numeric covariates are continuous unless
listed in `categorical`. A time random slope is opt-in with
`random_slope=True`. Missing values, rank deficiency and non-convergence fail
instead of yielding a polished but invalid table. This is a Gaussian
association model, not causal inference or missing-data imputation.

For repeated exposure measurements, use the explicit within--between model:

```python
tdata.obs["antibiotic_dose"] = rng.uniform(0, 1, tdata.n_obs).round(2)
exposure_model = tv.longitudinal.time_varying_exposure_effects(
    tdata,
    subject="participant_id",
    time="day",
    exposure="antibiotic_dose",
    metric="alpha_diversity_shannon",
)
exposure_model.coefficients.loc[["exposure_within", "exposure_between"]]
exposure_model.observations[["exposure", "exposure_within", "exposure_between"]]
```

`exposure_within` is the deviation from each subject's mean and
`exposure_between` is that mean. Missing values, invariant subjects and
rank-deficient designs are explicit failures by default; set
`allow_time_invariant=True` only when retaining invariant subjects is intended.
The stored result records the decomposition and is associational, not causal.

For saturating or sigmoidal trajectories, choose one of the named nonlinear
families and inspect the fitted population/conditional curves:

```python
trajectory = tv.longitudinal.nonlinear_mixed_effects(
    tdata,
    subject="participant_id",
    time="day",
    metric="alpha_diversity_shannon",
    family="saturating",
)
trajectory.coefficients
trajectory.observations[["observed", "population_fitted", "conditional_fitted"]]
```

Only the four documented families are accepted. The fit is an approximate
associational trajectory model with empirical-Bayes random intercepts; the
stored diagnostics must show convergence before interpreting intervals.

For a feature-wise repeated-measures screen, use the generalized model
boundary. It fits the same subject random intercept independently for each
selected feature and keeps the status of every fit:

```python
screen = tv.longitudinal.generalized_mixed_effects_screen(
    tdata,
    subject="participant_id",
    time="day",
    features=tdata.var_names[:50],
    family="poisson",
)
screen.feature_summary
screen.coefficients.sort_values("q_value").head()
```

The screen's global `q_value` correction only includes converged feature-term
fits; `within_feature_q_value` remains available for the individual-model
correction. A failed feature is recorded rather than converted into a zero or
an apparent non-significant hit. Request the corresponding single-feature
model when observation-level fitted values are needed.

## Multi-table association

On a {class}`~thetaverse.core.MuThetaData`:

```python
mtdata = tv.datasets.toy_mtdata()
tv.integrate.correlate_tdata(mtdata, "taxonomy", "arg")
tv.integrate.mantel(mtdata, left="taxonomy", right="arg")
```

When those modalities are CSR-backed `SparseThetaData`, Mantel and the
on-demand beta-distance step stay sparse across the feature axis for the
non-CLR metrics. Only the final sample-by-sample distance matrix is dense;
use `integrate.merge_tdata(..., sparse=True)` first when the cohorts also need to be
joined.

## What this layer is not

Shannon, PERMANOVA and ANCOM are not the product — they already exist. The
product is that those tests write onto the same `tdata` / `mtdata` as the
rest of the notebook, with the choices (depth, pseudocount, failed fits)
still visible.

Differential abundance here is exploratory (Wilcoxon / Kruskal / CLR-Welch /
CLR-OLS / Negative-Binomial GLM). `clr_welch` applies a centred log-ratio transform with an explicit
pseudocount and reports a `clr_mean_difference`. `clr_ols` adds an ordinary
least-squares design with optional numeric or treatment-coded categorical
covariates and reports the adjusted `clr_group_coefficient`; it does not model
sampling counts, overdispersion or repeated measures. `nb_glm` instead fits a
Negative-Binomial GLM to preserved integer counts with a log library-size
offset and fixed dispersion, while recording per-feature fit status. It does
not provide bias correction, zero inflation or repeated-measures inference.
Reviewers will still ask
for MaAsLin 3 or ALDEx2 for those designs; export the table
({func}`~thetaverse.io.to_anndata` or a TSV) and run those tools, or call
them from R. The explicit `differential.ancombc` boundary covers the scikit-bio
ANCOM-BC implementation, but ThetaVerse does not pretend to replace the
broader R stack.

Full lists: {doc}`../api/diversity`, {doc}`../api/ordination`,
{doc}`../api/differential`. Tutorials: {doc}`../tutorials/diversity`,
{doc}`../tutorials/ordination`, {doc}`../tutorials/differential`.
