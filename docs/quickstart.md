# Quickstart: your first ThetaVerse analysis

Run the complete downstream path once: read a count table, check it, measure
diversity, compare groups, draw an ordination, and save the object with its
provenance. Later chapters explain each step in more detail.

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

```python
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

```python
tdata = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
)

print(tdata)
print(tdata.obs["group"].value_counts())
```

Check `tdata.shape`, `tdata.obs_names[:3]`, and `tdata.var_names[:3]` before
continuing. If the orientation is ever ambiguous, state it explicitly with
`orientation="features_are_rows"` or `orientation="samples_are_rows"`.

## 2. Curate the matrix

Compute richness on the raw table first. Then validate, filter rare features,
and convert counts to relative abundance. Preprocessing returns a new object by
default and preserves earlier matrices as layers.

```python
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

```python
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata, n_components=2)

print(tdata.obs[["group", "alpha_diversity_shannon"]].head())
print(tdata.uns["pcoa_variance"].round(3))
```

Bray–Curtis is computed here on relative abundance, so sequencing depth does
not dominate the distances.

## 4. Ask two different group questions

Differential abundance asks whether individual features differ. PERMANOVA asks
whether the community-level distance structure differs by group.

```python
da = tv.differential.differential_abundance(
    tdata, group_key="group", method="wilcoxon"
)
print(da.head()[["feature", "pvalue", "qvalue", "log2_fold_change"]])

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

```python
tv.pl.ordination(tdata, color="group", save=OUT / "pcoa.png")

saved = tv.io.save_tdata(tdata, OUT / "analysis", overwrite=True)
print(saved)
print(tdata.provenance.operations())
```

The saved directory contains TSV matrices and a JSON manifest with `uns` and
provenance. Reload it with:

```python
restored = tv.io.load_tdata(saved)
print(restored.shape)
print(restored.provenance.operations())
```

## Run result

The code above produces the following PCoA from the bundled 24-sample fixture.
PCoA 1 explains 70.2% of the variation and PCoA 2 explains 5.1%.

```{image} _static/examples/quickstart-pcoa.png
:alt: Bray–Curtis PCoA of the synthetic count fixture coloured by group
:width: 100%
```

| Metric | Result |
| --- | ---: |
| PERMANOVA pseudo-F | 49.47 |
| PERMANOVA R² | 0.692 |
| PERMANOVA p-value | 0.001 |
| Features tested | 60 |
| Features with FDR < 0.05 | 60 |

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
