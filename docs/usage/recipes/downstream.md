# Downstream analysis

The path from a feature abundance table to an interpretable result. This works
whatever produced the table — a taxonomic profiler, a gene catalogue, an ARG
screen — because nothing here knows which tool the features came from. For
several tables over the same samples, start from {doc}`../objects` and
{func}`~thetaverse.integrate.correlate_tdata`.

## The data

```python
import numpy as np
import pandas as pd
import thetaverse as tv

rng = np.random.default_rng(11)
samples = [f"S{i:02d}" for i in range(24)]
features = [f"taxon_{i:03d}" for i in range(80)]

counts = pd.DataFrame(
    rng.negative_binomial(6, 0.25, size=(24, 80)).astype(float),
    index=samples, columns=features,
)
counts.iloc[:12, :8] *= 5                      # a real difference in 8 taxa
counts[rng.random(counts.shape) < 0.3] = 0.0   # realistic sparsity

obs = pd.DataFrame(
    {"group": ["case"] * 12 + ["ctrl"] * 12,
     "batch": ["b1", "b2"] * 12,
     "time": np.tile([0.0, 1.0, 2.0, 3.0], 6)},
    index=samples,
)
tdata = tv.core.ThetaData(counts, obs=obs, assay_type="taxonomy", name="gut")
print(tdata)
```

## 1. Look before you filter

```python
quality = tv.pp.quality_report(tdata)
print(quality.head())
```

`max_feature_fraction` is the share of a sample taken by its single most
abundant feature. A sample near 1.0 is dominated by one organism, which is
worth knowing before it drives an ordination.

## 2. Alpha diversity, on the counts

```python
tv.diversity.alpha_diversity(tdata, metric=["shannon", "simpson", "observed", "chao1"])
print(tdata.obs.filter(like="alpha_diversity").head())
```

Compute richness estimates before prevalence filtering. Estimators such as
Chao1 depend on features seen once or twice, so removing rare features changes
the estimate.

## 3. Filter

```python
print(f"before: {tdata.shape}")
tdata = tv.pp.filter_features(tdata, min_prevalence=0.15)
print(f"after:  {tdata.shape}")
```

Low-prevalence features often provide limited power and increase the number
of tests. Choose a filtering rule based on the study design before examining
group differences.

## 4. Normalise

```python
tdata = tv.pp.relative_abundance(tdata)
print(tdata.X.sum(axis=1).round(6).unique())   # every sample sums to 1
```

For a Euclidean-geometry method — PCA, correlation, most classifiers — use the
centred log-ratio instead:

```python
clr_assay = tv.pp.clr(tdata, layer="counts")
print(clr_assay.shape, list(clr_assay.layers))
```

```{note}
**Compositional data**

Abundances are constrained by sequencing depth: if one taxon rises, the
others must fall in relative terms whether or not they changed. That is why
a ratio transform matters, and why an apparent depletion may be an artefact
of something else being enriched.
```

## 5. Beta diversity and ordination

```python
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata, n_components=2)

variance = tdata.uns["pcoa_variance"]
print(f"PCo1 explains {variance.iloc[0]:.1%}, PCo2 {variance.iloc[1]:.1%}")
```

| Metric | Use it when |
| --- | --- |
| `braycurtis` | Default for abundances. Sensitive to abundant features. |
| `jaccard` | Presence/absence only — ignores how abundant anything is. |
| `aitchison` | Compositional. Euclidean distance between CLR vectors. |
| `euclidean` | On CLR or scaled data. Do not use on raw abundances. |

## 6. Is the difference real?

```python
permanova = tv.diversity.permanova(tdata, group_key="group", permutations=999)
print(f"pseudo-F={permanova['test_statistic']:.2f} "
      f"R2={permanova['r_squared']:.3f} p={permanova['pvalue']:.4f}")

permdisp = tv.diversity.permdisp(tdata, group_key="group", permutations=999)
print(f"dispersion F={permdisp['test_statistic']:.2f} "
      f"p={permdisp['pvalue']:.4f}")
```

For repeated or longitudinal metadata, test effect modification explicitly
without evaluating arbitrary formulas:

```python
interaction = tv.diversity.permanova(
    tdata, group_key="group", interaction="time", permutations=999
)
print(interaction["tested_term"], interaction["interaction_partial_r_squared"])
```

```{warning}
**Interpret PERMANOVA with PERMDISP**

A significant result can mean the groups differ in *spread* rather than in
centroid. `diversity.permdisp` is the companion diagnostic; a significant PERMDISP
is a caution, not an automatic correction.
```

## 7. Which features differ

```python
result = tv.differential.differential_abundance(tdata, group_key="group", method="wilcoxon")
significant = result[result["significant"]]
print(f"{len(significant)}/{len(result)} features significant at FDR < 0.05")
print(significant.head()[["feature", "qvalue", "log2_fold_change"]])
```

`wilcoxon` (Mann-Whitney) is the default because microbiome abundances are
rarely normal. `ttest`/`welch` are available, `kruskal` handles three or more
groups, `clr_welch` performs an explicit CLR transform followed by Welch's
t-test, and `clr_ols` fits a CLR response with a group indicator and optional
covariates. `nb_glm` fits a Negative-Binomial GLM to preserved integer counts
with a log library-size offset and fixed dispersion; install the optional
`longitudinal` extra from the checkout root with
`python -m pip install -e '.[longitudinal]'` for its `statsmodels` backend.
These methods remain transparent adapters, not ANCOM-BC, ALDEx2 or MaAsLin
implementations.

For a formula-aware bias-corrected model, use the explicit scikit-bio ANCOM-BC
boundary (from the checkout root, `python -m pip install -e '.[composition]'`):

```python
ancombc = tv.differential.ancombc(
    tdata,
    formula="group",
    pseudocount="auto",
)
# Add grouping="group" when that column has at least three levels to retain
# the optional global test in tdata.uns["ancombc_global"].
tv.pl.ancombc(tdata, top_n=20)
```

This result reports feature/covariate log2 fold changes, standard errors and
q-values. It is a distinct model from `differential.ancom`; backend and formula
provenance remain attached to the stored table.

For zero-heavy tables, `zinb_glm` is an explicit zero-inflated
Negative-Binomial adapter. It reports count and inflation components plus
per-feature convergence status; statsmodels estimates its dispersion, so this
is exploratory evidence rather than an ANCOM-BC substitute.

`hurdle_glm` provides a transparent two-part alternative when the scientific
question separates detection from abundance after detection. The presence
component is a binomial GLM; the positive component is a fixed-dispersion NB
GLM with a library-size offset, and their p-values are combined with Fisher's
method. Both components and a per-feature `fit_status` are retained. This is a
conditional positive-count screen, not a full zero-truncated likelihood or an
ANCOM-BC/DESeq2 replacement:

For a formal zero-truncated positive component, use
`--diff-method hurdle_ztnb`. It retains the same presence test but conditions
the positive-count likelihood on detection and records
`positive_model="zero_truncated_negative_binomial"` in the result table.

For a per-group marker table across all phenotype levels, run the separate
per-group ranking operation. It compares each group with the rest by default,
corrects FDR within group, and can be rendered directly:

```python
ranked = tv.ml.rank_features_groups(tdata, group_key="group", n_top_features=20)
ax = tv.pl.ranked_features(tdata, group="case", top_n=10)
```

## 8. Plot

```python
tv.diversity.alpha_group_significance(tdata, group_key="group", metric="shannon")
tv.diversity.beta_group_significance(
    tdata, group_key="group", distance_key="braycurtis", permutations=9
)
tv.pl.downstream.plot_ordination(tdata, color="group", save="pcoa.png")
tv.pl.downstream.plot_alpha_diversity(tdata, group_key="group", save="alpha.png")
tv.pl.downstream.plot_alpha_group_significance(
    tdata, save="alpha_group_significance.png"
)
tv.pl.downstream.plot_beta_group_significance(
    tdata, save="beta_group_significance.png"
)
tv.pl.downstream.plot_volcano(tdata, save="volcano.png")
if {"presence_coefficient", "positive_coefficient"} <= set(
    tdata.uns["differential_abundance"].columns
):
    tv.pl.downstream.plot_hurdle_components(tdata, top_n=12, save="hurdle_components.png")
tv.pl.downstream.plot_ranked_features(tdata, group="case", save="ranked.png")
tv.pl.downstream.plot_abundance_bar(tdata, top_n=12, group_key="group", save="bars.png")
```

The two group-significance figures consume the tidy tables produced by
`diversity.alpha_group_significance` and `diversity.beta_group_significance`; those
calls are opt-in so a routine tabular run does not incur additional
permutation tests.

## 9. Export

```python
tv.io.save_tdata(tdata, "results/gut", overwrite=True)
```

Every step on this page is an explicit `pp`, task-namespace or `pl` call, so the chain
above *is* the recipe: change one call to change the transform, the metric or
the test, and each step records itself in provenance. Two optional add-ons
round out a first-pass report.

A fixed-depth beta-rarefaction panel quantifies how stable the beta-diversity
result is to resampling. It operates on the filtered counts the transforms
preserved in `layers["counts"]`:

```python
tv.diversity.beta_rarefaction(
    tdata,
    sampling_depth=500,
    metric="braycurtis",
    iterations=10,
    with_replacement=False,
    layer="counts",
)
tv.pl.downstream.plot_beta_rarefaction(tdata, save="beta_rarefaction.png")
```

For phylogenetic stability, set `metric="weighted_unifrac"` or
`"unweighted_unifrac"` and pass a rooted Newick tree as `tree`; both metrics
need the `ordination` extra (scikit-bio).

When the scientific question requires the complete phylogenetic first-pass
result, {func}`~thetaverse.phylogeny.core_metrics_phylogenetic` uses one shared
rarefied layer for Faith's PD, weighted and unweighted UniFrac, and both
PCoAs, leaving the ordinary downstream transform untouched:

```python
phylo_counts = counts.iloc[:, :6].copy()
phylo_counts.columns = [f"F{i}" for i in range(6)]
phylo_tdata = tv.core.ThetaData(
    phylo_counts, obs=obs.copy(), assay_type="taxonomy", name="phylogenetic-demo"
)
phylo = tv.phylogeny.core_metrics_phylogenetic(
    phylo_tdata,
    tree="((F0:1,F1:1):1,(F2:1,(F3:1,(F4:1,F5:1):1):1):1);",
    sampling_depth="min",
    alpha_metrics=["observed", "shannon", "pielou"],
)
tv.pl.downstream.plot_core_metrics_phylogenetic(
    phylo, save="core_metrics_phylogenetic.png"
)
```

The manifest is stored under `uns["core_metrics_phylogenetic"]`. For a
per-group marker table, the `ml.rank_features_groups` + `pl.ranked_features`
pair in §7 is the explicit equivalent.

For an explicitly adjusted compositional contrast, use the covariate-aware
`clr_ols` method. It uses the preserved counts layer even when a CLR transform
is used for downstream geometry, so the same counts are never
CLR-transformed twice. For count-aware screening, use `nb_glm`.

For repeated-measures cohorts, `differential.paired_differential_abundance` provides
one subject identifier per sample and keeps the complete-pair count in its
provenance. The default paired Wilcoxon method needs no extra dependency;
the subject-clustered Negative-Binomial GEE variant requires the `longitudinal`
extra (`python -m pip install -e '.[longitudinal]'` from the checkout root) and
integer-like counts.
