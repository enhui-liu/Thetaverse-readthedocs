---
jupytext:
  formats: md:myst
  text_representation:
    extension: .md
    format_name: myst
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# Diversity and ordination

Alpha diversity summarizes each sample with one or more numbers. Beta diversity
summarizes each pair of samples with a distance. Together they support two
different questions: how diverse is a sample, and how do communities differ
across samples or groups?

This chapter uses the same synthetic count fixture as the quickstart.

```{code-cell} ipython3
:tags: [remove-cell]

%matplotlib inline
import os
from pathlib import Path

from IPython.display import display

import thetaverse as tv

cwd = Path.cwd().resolve()
ROOT = next(
    p
    for p in (cwd, *cwd.parents)
    if (p / "data" / "counts.tsv").is_file() and (p / "docs").is_dir()
)
os.chdir(ROOT)
tv.pl.style("publication")
```

## Choose the matrix before the metric

Richness estimators such as `observed` and `chao1` depend on rare features, so
compute them on unfiltered counts. Bray–Curtis should usually be computed after
normalization so sequencing depth does not dominate the distance.

```{code-cell} ipython3
from pathlib import Path

import pandas as pd
from scipy import stats

import thetaverse as tv

SEED = 0
OUT = Path("output/diversity")
OUT.mkdir(parents=True, exist_ok=True)

tdata = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
)
```

## 1. Alpha diversity on raw counts

```{code-cell} ipython3
alpha = tv.diversity.alpha_diversity(
    tdata, metric=list(tv.diversity.ALPHA_METRICS)
)
display(alpha.round(3).head())
print(tdata.obs.filter(like="alpha_diversity").columns.tolist())
```

Each metric is written to `obs` as `alpha_diversity_<metric>`, and the full
table is stored in `uns["alpha_diversity"]`.

| Metric | Interpretation |
| --- | --- |
| `observed` | Number of detected features |
| `chao1` | Richness estimate that uses singletons and doubletons |
| `shannon` | Incorporates richness and evenness |
| `simpson` | Dominance-sensitive diversity index |
| `invsimpson` | Inverse Simpson diversity |
| `pielou` | Evenness based on Shannon diversity |

## 2. Compare alpha diversity between groups

A rank-based Mann–Whitney U test is a transparent default for two groups. It
does not assume normally distributed diversity values.

```{code-cell} ipython3
case = tdata.obs.loc[tdata.obs["group"] == "case", "alpha_diversity_shannon"]
ctrl = tdata.obs.loc[tdata.obs["group"] == "ctrl", "alpha_diversity_shannon"]

result = stats.mannwhitneyu(case, ctrl, alternative="two-sided")
print(f"U={result.statistic:.1f}, p={result.pvalue:.4g}")

tv.io.write_table(alpha, OUT / "alpha_diversity.tsv")
tv.diversity.plot_alpha_diversity(tdata, metric="shannon", group_key="group")
```

## 3. Filter and normalize for beta diversity

Filtering changes the feature universe. Record the before/after dimensions and
use the same filtered universe for every comparison in a branch.

```{code-cell} ipython3
filtered = tv.pp.filter_features(tdata, min_abundance=100)
relative = tv.pp.relative_abundance(filtered)

print("before:", tdata.shape, "after:", filtered.shape)
print("layers:", sorted(relative.layers))
```

The quickstart uses `min_prevalence`; this chapter uses `min_abundance` to show
a different quality-control choice. Do not mix branches silently.

## 4. Compute distance matrices

```{code-cell} ipython3
bc = tv.diversity.beta_diversity(relative, metric="braycurtis")
jaccard = tv.diversity.beta_diversity(relative, metric="jaccard")

print(sorted(relative.obsp))
display(bc.round(3).iloc[:4, :4])
tv.io.write_table(bc, OUT / "braycurtis_distances.tsv")
```

- **Bray–Curtis** compares abundance profiles and is sensitive to abundant
  features.
- **Jaccard** uses presence/absence and ignores abundance.
- **Aitchison** applies a CLR internally and uses Euclidean geometry.
- Other available metrics include `euclidean`, `canberra`, and `cosine`; inspect
  `tv.diversity.BETA_METRICS`.

## 5. Ordination

PCoA turns a distance matrix into coordinates for visualization.

```{code-cell} ipython3
tv.ordination.pcoa(relative, n_components=2)
tv.pl.ordination(relative, color="group", save=OUT / "braycurtis_pcoa.png")

display(relative.uns["pcoa_variance"].round(3).to_frame())
```

An ordination is a visualization, not a test. Read the explained variance and
keep the distance definition with the figure.

## 6. PERMANOVA and ANOSIM

PERMANOVA compares group centroids through the distance matrix. ANOSIM compares
ranked within- and between-group distances.

```{code-cell} ipython3
pm = tv.diversity.permanova(
    relative, group_key="group", permutations=999, seed=SEED
)
an = tv.diversity.anosim(
    relative, group_key="group", permutations=999, seed=SEED
)

print(f"PERMANOVA pseudo-F={pm['test_statistic']:.2f}, "
      f"R2={pm['r_squared']:.3f}, p={pm['pvalue']:.4f}")
print(f"ANOSIM R={an['test_statistic']:.3f}, p={an['pvalue']:.4f}")
```

With 999 permutations, the smallest reachable permutation p-value is
`1 / (999 + 1) = 0.001`. The seed makes the permutation order reproducible.

> **Dispersion caveat:** PERMANOVA can be significant because groups differ in
> within-group spread rather than only in centroid location. Inspect dispersion
> and study design before interpreting the result as a community-composition
> difference. Neither test establishes mechanism or causality.

## 7. Check batch structure

The fixture contains both `group` and `batch`. A compositional difference that
tracks batch may be technical rather than biological.

```{code-cell} ipython3
pm_batch = tv.diversity.permanova(
    relative, group_key="batch", permutations=999, seed=SEED
)
disp_group = tv.diversity.permdisp(
    relative, group_key="group", permutations=999, seed=SEED
)
display(pm_batch.to_frame())
```

Report the group-by-batch structure alongside the test. If batch and biology
are confounded, a downstream correction cannot recover the missing contrast.

## Run result

The table below is generated directly from the community-level tests and the
dispersion check run on the synthetic count fixture:

```{code-cell} ipython3
test_summary = pd.DataFrame(
    [
        {
            "Test": "PERMANOVA, group",
            "Statistic": f"pseudo-F = {pm['test_statistic']:.2f}",
            "p-value": round(float(pm["pvalue"]), 3),
            "R²": round(float(pm["r_squared"]), 3),
        },
        {
            "Test": "PERMANOVA, batch",
            "Statistic": f"pseudo-F = {pm_batch['test_statistic']:.2f}",
            "p-value": round(float(pm_batch["pvalue"]), 3),
            "R²": round(float(pm_batch["r_squared"]), 3),
        },
        {
            "Test": "PERMDISP, group",
            "Statistic": f"F = {disp_group['test_statistic']:.2f}",
            "p-value": round(float(disp_group["pvalue"]), 3),
            "R²": None,
        },
        {
            "Test": "ANOSIM, group",
            "Statistic": f"R = {an['test_statistic']:.3f}",
            "p-value": round(float(an["pvalue"]), 3),
            "R²": None,
        },
    ]
)
display(test_summary)
```

For the ASV amplicon fixture, see
[Community composition and diversity from ASV counts](Community-Statistics/profile-community-from-asv-counts.ipynb),
which also checks dispersion alongside PERMANOVA. Non-significant PERMDISP
does not remove the need to inspect dispersion in every study.

## Common errors

- **Richness after filtering** — compute `observed`/`chao1` before removing rare
  features, or use an preserved raw-count layer.
- **Bray–Curtis on raw counts** — depth differences can dominate the distances.
- **Unknown metric** — inspect `ALPHA_METRICS` and `BETA_METRICS`; invalid names
  raise a validation error with the valid choices.
- **Treating PERMANOVA as mechanism** — report effect size, dispersion,
  permutations, and design limitations.

## Next

Continue to [Cohort integration](integrate.md) to combine cohorts while keeping batch
and source identities visible.
