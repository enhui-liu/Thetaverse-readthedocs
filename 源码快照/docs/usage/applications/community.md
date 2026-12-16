# Community statistics and several tables

This is the notebook **after** upstream tools (or a 16S table) have written
profiles. The same verbs apply to a species table, a HUMAnN pathway table,
CARD drug classes or CoverM MAG abundances.

Shannon, PERMANOVA and ANCOM are established methods, not the product. The
product is that those tests, and the figures bound to them, run on every layer
in this chapter.

| Native capability | ThetaVerse mechanism | Boundary |
| --- | --- | --- |
| One-table community analysis | Diversity, ordination, group tests and differential abundance on `ThetaData` | Method assumptions and units remain explicit |
| Multi-table analysis | {func}`~thetaverse.integrate.correlate_tdata` on `MuThetaData` | Shared samples do not imply shared feature meaning |
| Composition-aware defaults | Relative abundance, CLR and compositional distances | Transform choice remains part of the result |
| Cross-assay figures | The same `pl` grammar across assay types | A figure is not independent validation |

The shipped evaluation and falsifiers are documented in
{doc}`../recipes/comparison`.

Library-level detail: {doc}`../preprocess`, {doc}`../analysis`,
{doc}`../visualization`.

## One table

Usual order: validate → filter → relative abundance or CLR → diversity /
ordination / group tests → DA.

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
rel = tv.pp.relative_abundance(tdata)
tv.diversity.alpha_diversity(rel, metric=["shannon", "observed"])
tv.diversity.beta_diversity(rel, metric="braycurtis")
tv.ordination.pcoa(rel)
permanova = tv.diversity.permanova(rel, group_key="group", permutations=99, seed=7)
print(round(float(permanova["r_squared"]), 3), float(permanova["pvalue"]) <= 1)
hits = tv.differential.differential_abundance(rel, group_key="group", method="wilcoxon")
print(list(hits.columns)[:5])
```

First-pass community profile (rarefy + alpha + beta + PCoA in one auditable
object): {func}`~thetaverse.diversity.core_metrics`. Tree-aware equivalent:
{func}`~thetaverse.phylogeny.core_metrics_phylogenetic`.

Compositional screens (ANCOM, ANCOM-BC, Dirichlet-multinomial) and paired
designs stay on {doc}`../analysis`. Export the same object to MaAsLin or
ALDEx2: {doc}`../recipes/export-r`.

## Several tables, one sample space

A multi-assay study writes many files under `result/`. Load them as one project
and ask whether two assays imply the same sample relationships — do not
cbind the matrices first.

```python
mtdata = tv.datasets.toy_mtdata()
print(sorted(mtdata.tdata_names))
association = tv.integrate.correlate_tdata(
    mtdata, "taxonomy", "arg", permutations=99
)
print(association)
```

{func}`~thetaverse.integrate.mantel` and {func}`~thetaverse.integrate.procrustes` are the
distance / ordination forms of the same question. Merge studies and inspect
batch: {doc}`../recipes/multi-cohort`. Longitudinal mixed models live in
{mod}`thetaverse.longitudinal` (`longitudinal` extra).

## Shipped community evaluation

{doc}`../recipes/comparison` runs Shannon, Bray–Curtis and PERMANOVA on the
shipped Zeller CRC table in ThetaVerse and records falsifiers for the
single-table and multi-table claims. {doc}`../../tutorials/zeller_crc` is the
published-cohort notebook.

## Figures and a report

```python
rel = tv.pp.relative_abundance(tv.datasets.toy_taxonomy())
tv.diversity.beta_diversity(rel, metric="braycurtis")
tv.ordination.pcoa(rel)
print(list(rel.obsm))
```

{func}`~thetaverse.pl.composition`, {func}`~thetaverse.pl.ordination`,
{func}`~thetaverse.pl.volcano`, {func}`~thetaverse.pl.core_metrics`.
Install-to-figure recording:
{doc}`../../get_started/walkthrough`.
