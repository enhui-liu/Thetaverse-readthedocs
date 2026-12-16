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

# Quickstart: your first ThetaVerse analysis

Run the complete downstream path once: read a count table, check it, measure
diversity, compare groups, draw an ordination, and save the object with its
provenance. Later chapters explain each step in more detail.

```{code-cell} ipython3
:tags: [remove-cell]

%matplotlib inline
import os
from pathlib import Path

from IPython.display import display
import pandas as pd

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

## What you will build

- One `ThetaData` containing the active matrix, raw counts, diversity results,
  distances, ordination coordinates, and test tables.
- A PCoA figure coloured by sample group.
- A reusable `.tvtdata` directory that can be loaded later.

## Inputs

This chapter uses `data/counts.tsv` and `data/samples.tsv`. The fixture has 60
features and 24 samples: 12 `case` and 12 `ctrl`, with `batch` and `site`
metadata.

## Setup

Run from the `tutorials/` root. Figures require the `plot` extra.

```{code-cell} ipython3
from pathlib import Path

import thetaverse as tv

SEED = 0
OUT = Path("output/quickstart")
OUT.mkdir(parents=True, exist_ok=True)
```

## 1. Read the table

`read_abundance_table` returns a `ThetaData` oriented as samples × features.
The fixture is stored as features × samples; the reader detects and transposes
it. Sample metadata align by sample ID.

```{code-cell} ipython3
tdata = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
)

print(tdata)
display(tdata.obs["group"].value_counts().to_frame("samples"))
```

Check `tdata.shape`, `tdata.obs_names[:3]`, and `tdata.var_names[:3]` before
continuing. If the orientation is ever ambiguous, state it explicitly with
`orientation="features_are_rows"` or `orientation="samples_are_rows"`.

## 2. Curate the matrix

Compute richness on the raw table first. Then validate, filter rare features,
and convert counts to relative abundance. Preprocessing returns a new object by
default and preserves earlier matrices as layers.

```{code-cell} ipython3
tv.diversity.alpha_diversity(
    tdata, metric=["shannon", "simpson", "observed", "chao1"]
)

tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)

print(tdata.shape)
print(sorted(tdata.layers))
```

All 60 features pass the prevalence filter in this fixture. After the relative
abundance transform, `X` is the active relative-abundance matrix and
`layers["counts"]` holds the original counts.

## 3. Measure community structure

Alpha diversity is stored per sample in `obs`; beta diversity is stored as a
sample-by-sample matrix in `obsp`; PCoA coordinates are stored in `obsm`.

```{code-cell} ipython3
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata, n_components=2)

display(tdata.obs[["group", "alpha_diversity_shannon"]].head())
display(tdata.uns["pcoa_variance"].round(3).to_frame())
```

Bray–Curtis is computed here on relative abundance, so sequencing depth does
not dominate the distances.

## 4. Ask two different group questions

Differential abundance asks whether individual features differ. PERMANOVA asks
whether the community-level distance structure differs by group.

```{code-cell} ipython3
da = tv.differential.differential_abundance(
    tdata, group_key="group", method="wilcoxon"
)
display(da.head()[["feature", "pvalue", "qvalue", "log2_fold_change"]])

permanova = tv.diversity.permanova(
    tdata, group_key="group", permutations=999, seed=SEED
)
print(
    f"pseudo-F={permanova['test_statistic']:.2f}, "
    f"R2={permanova['r_squared']:.3f}, p={permanova['pvalue']:.4f}"
)
```

A significant PERMANOVA is not proof of mechanism and can reflect differences
in within-group dispersion as well as centroid location. The
[Diversity and ordination](diversity.md) shows how to keep that limitation visible.

## 5. Plot and save

```{code-cell} ipython3
tv.pl.ordination(tdata, color="group", save=OUT / "pcoa.png")

saved = tv.io.save_tdata(tdata, OUT / "analysis", overwrite=True)
print(saved)
print(tdata.provenance.operations())
```

The saved directory contains TSV matrices and a JSON manifest with `uns` and
provenance. Reload it with:

```{code-cell} ipython3
restored = tv.io.load_tdata(saved)
print(restored.shape)
print(restored.provenance.operations())
```

## Run result

The summary table below is generated directly from the `permanova` and `da`
results above (PCoA plot rendered in Step 5).

```{code-cell} ipython3
summary_table = pd.DataFrame(
    [
        {"Metric": "PERMANOVA pseudo-F", "Result": f"{permanova['test_statistic']:.2f}"},
        {"Metric": "PERMANOVA R²", "Result": f"{permanova['r_squared']:.3f}"},
        {"Metric": "PERMANOVA p-value", "Result": f"{permanova['pvalue']:.3f}"},
        {"Metric": "Features tested", "Result": str(len(da))},
        {"Metric": "Features with FDR < 0.05", "Result": str(int(da["significant"].sum()))},
    ]
)
display(summary_table)
```

These are synthetic-fixture results. They demonstrate the complete data path,
not biological validation.

## Checkpoint

You should now have:

- `output/quickstart/pcoa.png`
- `output/quickstart/analysis.tvtdata/`
- alpha columns in `obs`, a Bray–Curtis matrix in `obsp`, PCoA coordinates in
  `obsm`, and test tables in `uns`
- an ordered provenance log covering the read, transforms, analyses, and save

## Next

Continue to [Data model and objects](objects.md) to learn what each slot means,
or open [Data import and export](io.md) if your table has a different
orientation or format.
