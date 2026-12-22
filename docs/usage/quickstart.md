# Community quickstart

This guide answers three related questions on one bundled taxonomy table:

1. Do the groups differ in overall community composition?
2. Is that difference accompanied by unequal within-group dispersion?
3. Which individual features differ after multiple-testing correction?

The example uses 20 synthetic samples, 40 features and two balanced groups. A
group signal is planted in the data so the workflow can be checked end to end.
It is not evidence about a real cohort.

## Prepare one analysis table

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy(seed=7)

# Measure richness before prevalence filtering changes the retained features.
tv.diversity.alpha_diversity(tdata, metric=["observed", "shannon"])

tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)
print(tdata.shape)
print(sorted(tdata.layers))
```

`relative_abundance` scales each sample to sum to one and keeps the input counts
in `layers["counts"]`. Record the filtering threshold because it changes the
feature universe and therefore the multiplicity of the later feature screen.

## Test composition and dispersion

```python
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
ax = tv.pl.ordination(tdata, color="group")

location = tv.diversity.permanova(
    tdata, group_key="group", permutations=999, seed=7
)
dispersion = tv.diversity.permdisp(
    tdata, group_key="group", permutations=999, seed=7
)
print(location[["test_statistic", "r_squared", "pvalue"]])
print(dispersion[["test_statistic", "pvalue"]])
```

PERMANOVA tests a location effect in the chosen distance space. PERMDISP tests
whether group spreads differ. A significant PERMANOVA together with a
significant PERMDISP does not justify a simple claim that one group is shifted;
the result may be driven by unequal dispersion. With 999 permutations, the
smallest permutation p-value is `1 / 1000 = 0.001`.

The PCoA figure is a visual companion to these tests, not a substitute for them.

## Screen features with correction

```python
features = tv.differential.differential_abundance(
    tdata,
    group_key="group",
    method="wilcoxon",
)
print(features[["feature", "pvalue", "qvalue", "log2_fold_change"]].head())
print("tested features:", len(features))
print("q < 0.05:", int((features["qvalue"] < 0.05).sum()))
```

The Wilcoxon screen compares relative abundances with a rank-based test. It does
not model count depth, zero inflation or compositionality. Use the
[analysis guide](analysis.ipynb) to choose a count model or composition-aware
method when those assumptions matter. The `qvalue` column is the BH-corrected
value across the tested features; report the number tested and the threshold,
not only the smallest p-value.

## Save the evidence

```python
tv.io.save_tdata(tdata, "results/taxonomy", overwrite=True)
ax.figure.savefig("results/ordination.png", dpi=200, bbox_inches="tight")
tv.pl.spec("ordination", color="group").to_json("results/ordination.plot.json")
```

The saved `ThetaData` contains the counts layer, relative-abundance matrix,
alpha results, distance matrix, PCoA coordinates, test outputs and provenance.
The `PlotSpec` records the figure parameters independently of the PNG.

## Continue

| Goal | Guide |
| --- | --- |
| Load your own counts or tool output | {doc}`io` |
| Compare statistical methods | {doc}`analysis`, {doc}`recipes/downstream` |
| Add another assay | {doc}`objects` |
| Follow a complete notebook | {doc}`../tutorials/quickstart` |
| Check claiming limits | {doc}`evidence` |
