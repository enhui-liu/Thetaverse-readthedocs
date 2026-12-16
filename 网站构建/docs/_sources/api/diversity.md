# Diversity task

{mod}`thetaverse.diversity` — everything a community-diversity task needs in
one place: alpha and beta diversity, rarefaction and the core-metrics
pipeline, prevalence / abundance screening, and group-significance tests on
explicit distance matrices.

This package is the physical home of the diversity tools listed below. Only
the plotting names in the Plots section remain curated views over
{mod}`thetaverse.pl`. Results write onto the object (`obs` / `obsm` / `varm` /
`obsp` / `uns`). Guide: {doc}`../usage/analysis`.

## When to use this namespace

Use `thetaverse.diversity` when the observation unit is a biological sample and
the question concerns within-sample richness or evenness, between-sample
dissimilarity, sampling-depth sensitivity, or group location and dispersion.
It is not the entry point for MAG rows treated as replicate samples.

## Minimal example

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy(seed=7)
tv.diversity.alpha_diversity(tdata, metric=["observed", "shannon"])
tdata = tv.pp.relative_abundance(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
result = tv.diversity.permanova(
    tdata, group_key="group", permutations=99, seed=7
)
print(result[["test_statistic", "r_squared", "pvalue"]])
```

## Inputs, outputs and limits

- **Inputs.** A `ThetaData`, `SparseThetaData` or supported AnnData object with
  explicit sample rows, a measurement layer and a grouping column for group
  tests. Rarefaction requires integer counts.
- **Outputs.** Alpha metrics in `obs`, distances in `obsp`, ordinations in
  `obsm`, test tables in `uns`, and provenance entries for each operation.
- **Limits.** A distance test does not establish causation. PERMANOVA and
  PERMDISP answer different questions; report both when dispersion could
  explain apparent group separation.

## Alpha diversity

```{eval-rst}
.. autosummary::
   :toctree: reference/diversity
   :nosignatures:

   thetaverse.diversity.alpha_diversity
   thetaverse.diversity.shannon
   thetaverse.diversity.simpson
   thetaverse.diversity.chao1
   thetaverse.diversity.observed_features
   thetaverse.diversity.pielou_evenness
   thetaverse.diversity.ALPHA_METRICS
```

All built-in alpha metrics consume `SparseThetaData` without materialising the
feature table. `alpha_diversity(..., chunk_size=...)` provides the same
bounded observation-axis contract for dense and CSR assays. Each block is
validated and reduced before the next one is read, so only the small
per-metric result vectors are retained and output rows stay in the original
sample order. The default `None` path is unchanged; non-finite and negative
abundances fail closed in both paths.

## Beta diversity

```{eval-rst}
.. autosummary::
   :toctree: reference/diversity
   :nosignatures:

   thetaverse.diversity.beta_diversity
   thetaverse.diversity.BETA_METRICS
```

The common beta distances — including Aitchison — also consume
`SparseThetaData` without materialising the feature table. Pairwise beta
results remain dense because they are intrinsically sample-by-sample
matrices.

`beta_diversity(..., use_highly_variable=True)` applies the same explicit
boolean feature annotation before computing distances. This is useful when the
PCA and graph workflows should share one recorded feature space.

`beta_diversity(..., chunk_size=...)` is the bounded feature-axis variant. It
accumulates the exact Bray-Curtis, Jaccard, Euclidean, Aitchison, Canberra or
cosine distance over feature blocks, while retaining only the unavoidable
sample-by-sample result matrix. Dense backed blocks are read one block at a
time and native CSR blocks remain sparse; the block size is retained in
provenance.

## Rarefaction and core metrics

```{eval-rst}
.. autosummary::
   :toctree: reference/diversity
   :nosignatures:

   thetaverse.diversity.core_metrics
   thetaverse.diversity.rarefaction_curve
   thetaverse.diversity.beta_rarefaction
   thetaverse.diversity.BetaRarefactionResult
   thetaverse.diversity.core_microbiome
   thetaverse.diversity.top_features
```

`core_metrics` is the reproducible composite path for a first-pass community
profile. It rarefies integer counts to a common depth (without replacement by
default; set ``with_replacement=True`` for multinomial sampling), computes the
requested alpha metrics, computes each requested beta distance and runs PCoA
for every distance. The resulting
`ThetaData` keeps the rarefied layer and all derived objects, while
`uns["core_metrics"]` records the effective depth, dropped samples, metric
selections and generated keys. This is intentionally a transparent pipeline:
group significance and alternative rarefaction strategies remain separate
explicit calls. The phylogenetic composite path
(`core_metrics_phylogenetic`), Faith's PD, UniFrac and the tree helpers
(`load_tree`, `align_tree_tips`) live in {mod}`thetaverse.phylogeny`; see
{doc}`phylogeny`.
For large assays, ``chunk_size`` forwards an observation-axis window to the
rarefaction and alpha-diversity stages, while ``feature_chunk_size`` forwards a
feature-axis accumulator to each beta-diversity distance. Both values are
retained in the composite manifest and provenance; the unavoidable sample
distance matrix and PCoA outputs remain explicit.
If a requested distance is rank-deficient (including an all-zero
presence/absence distance), its PCoA panel is retained with zero-padded axes
and an explicit `ordination_status` in the manifest; this preserves a valid
but uninformative result instead of silently dropping the metric.

`rarefaction_curve` is the repeated alpha-rarefaction boundary. It accepts one
or several built-in alpha metrics and uses multivariate-hypergeometric
sampling without replacement by default; `with_replacement=True` is the
explicit multinomial bootstrap alternative. Fractional abundances are
rejected rather than rounded. The sample/depth/metric summaries live in
`uns["rarefaction"]`, every iteration in
`uns["rarefaction_iterations"]`, and sampling mode, seed, eligible sample
counts and interval level in `uns["rarefaction_metadata"]`. Explicit depths
may extend to the deepest library, so shallow sample curves stop honestly
instead of being extrapolated.
For large cohorts, a positive ``chunk_size`` validates and prepares dense,
backed or native CSR samples in observation windows; the selected size is
recorded in ``uns["rarefaction_metadata"]`` and provenance while the summary
and per-iteration evidence retain their existing schema.

`beta_rarefaction` is the fixed-depth stability counterpart. Every trial
uses strict integer-count rarefaction without replacement by default, then
computes the requested beta distance and PCoA. Trial coordinates are aligned
to the first trial by orthogonal Procrustes rotation without rescaling. The
result retains every distance and coordinate trial, the mean distance,
component-wise uncertainty, the trial distance-correlation matrix and support
for the first trial's UPGMA clades. Set `metric="weighted_unifrac"` or
`"unweighted_unifrac"` with a rooted Newick/scikit-bio `tree` to include
phylogenetic beta diversity; the optional `ordination` extra is required and
the tree tips must match feature IDs. `clustering_method="nj"` uses the real
optional scikit-bio neighbor-joining backend; it is never substituted
silently. Constant-distance correlations remain explicit `NaN` values rather
than fabricated agreement, and all repeated-trial evidence is exposed as
ordinary labelled objects.

`core_microbiome` and `top_features` also accept a positive feature-axis
``chunk_size``. Grouped prevalence and mean, sum, prevalence, variance and max
ranking statistics are reduced block by block for dense/backed and native CSR
assays; the returned feature labels and tie ordering match the default path.

## Group significance

Curated sample-level inference rejects explicitly declared MAG/gene rows.
Undeclared legacy objects remain compatible; independence still requires a
valid sampling design. Zero permutations produce an uncomputed NaN p-value.
The S3 numerical references cover the documented fixtures, not all biological
distributions or all vegan correction policies. See the local S3 design cards.

```{eval-rst}
.. autosummary::
   :toctree: reference/diversity
   :nosignatures:

   thetaverse.diversity.alpha_group_significance
   thetaverse.diversity.beta_group_significance
   thetaverse.diversity.permanova
   thetaverse.diversity.anosim
   thetaverse.diversity.permdisp
   thetaverse.diversity.ALPHA_GROUP_METHODS
   thetaverse.diversity.BETA_GROUP_METHODS
```

`alpha_group_significance` is the group test for a selected
alpha-diversity metric. It reports a global Kruskal-Wallis test (or one-way
ANOVA), optional pairwise Mann-Whitney/t-tests, independent Benjamini-Hochberg
correction, group summaries and effect sizes. It computes the metric through
`alpha_diversity`, so the same non-negative and sparse-input contracts apply.

`beta_group_significance` provides the matching distance-based boundary. It
runs global and optional pairwise PERMANOVA, ANOSIM or PERMDISP tests on an
explicit `obsp` distance matrix, applies Benjamini-Hochberg correction across
pairwise contrasts, and records effect sizes and the selected PERMDISP centre.
An optional `strata_key` restricts permutations to exchangeability blocks. For
PERMANOVA, `covariates=("age", "batch")` fits an additive nuisance design
before testing the group term; numeric columns remain continuous and
categorical columns use deterministic treatment coding. The equivalent simple
formula is `formula="group ~ age + batch"`. The partial model uses Gower sums
of squares and Freedman--Lane residual permutations, and records design rank,
degrees of freedom, total/group/covariate sums of squares and both total and
partial R². Use the explicit single-column `interaction="time"` boundary to
test a `group × time` term; its two main effects are included automatically,
and the result records separate main-effect and interaction sums of squares.
Arbitrary formula expressions remain rejected, and ANOSIM/PERMDISP remain
unadjusted diagnostics.
All three low-level distance tests share the same fail-closed checks for a
labelled square matrix, matching sample IDs, finite non-negative symmetric
values and a zero diagonal.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/diversity
   :nosignatures:

   thetaverse.diversity.plot_alpha_diversity
   thetaverse.diversity.plot_beta_rarefaction
   thetaverse.diversity.plot_rarefaction
   thetaverse.diversity.rarefaction
```
