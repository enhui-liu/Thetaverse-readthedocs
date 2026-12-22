# Measure diversity and compare samples

The [tutorials index](../tutorials/index.md) routes to the MAG-first path and
other task guides. This page is the shortest community-profile walkthrough for
readers whose input is already a sample-by-feature count table.

You will load a bundled count table, compute within-sample diversity, compare
samples with Bray–Curtis PCoA and save one figure. The data are synthetic and
contain a planted group difference, so the example is a software check, not
biological evidence.

Install the `plot` extra first; see {doc}`../install`.

## Load and measure

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy(seed=7)
print(tdata.shape)

# Observed richness is measured before prevalence filtering.
tv.diversity.alpha_diversity(tdata, metric=["observed", "shannon"])

# Prepare a relative-abundance table for distance-based analysis.
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
ax = tv.pl.ordination(tdata, color="group", save="ordination.png")
```

`ThetaData` stores samples as rows and features as columns. Sample metadata is
in `obs`, feature metadata in `var`, and alternative matrices in `layers`.
Preprocessing returns a new object and keeps the input counts in
`layers["counts"]`; analysis writes results to named slots on the returned
object.

## Read the result

```python
alpha = tv.get_alpha_diversity(tdata)
coordinates = tv.get_ordination(tdata)
print(alpha.head())
print(coordinates.head())
print(f"PC1 explains {tdata.uns['pcoa_variance'].iloc[0]:.1%} of the variation")
```

The ordination is a visual summary of sample dissimilarity. It does not test
whether groups differ, and apparent separation can reflect dispersion as well
as location. The next page adds PERMANOVA, PERMDISP and differential abundance
with multiple-testing correction.

## Use your own data

Replace the toy loader with the reader that matches your file or tool output:

```python
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
DATA = next(
    folder / "docs" / "tutorials" / "data"
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)

tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv",
    sample_metadata=DATA / "samples.tsv",
    assay_type="taxonomy",
)
print(tdata.shape, list(tdata.obs.columns))
```

See {doc}`../usage/io` for input formats and {doc}`../usage/objects` for
multi-assay projects.

## Continue

| Goal | Next page |
| --- | --- |
| Go from a local checkout to a saved figure | {doc}`walkthrough` |
| Choose any tutorial by task | {doc}`../tutorials/index` |
| Add group tests and save a complete result | {doc}`../usage/quickstart` |
| Follow the same path as a notebook | {doc}`../tutorials/quickstart` |
| Follow the current MAG-first path | {doc}`../tutorials/mag/index` |
| Analyze taxonomy, function or MAGs | {doc}`../usage/applications/index` |
| Check evidence and claiming limits | {doc}`../usage/evidence` |
