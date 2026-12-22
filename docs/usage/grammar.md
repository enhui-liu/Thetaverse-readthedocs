# The grammar: `io` / `pp` / `pl` plus task namespaces

Task-oriented namespaces give each function one home, so a microbiome
notebook reads as a sequence of verbs on `tdata` — not a platform plugin
config and not an R script that rebuilds the object at every step.

The generic layers:

| Namespace | Verb | Default effect |
| --- | --- | --- |
| {mod}`thetaverse.io` | read / write / convert | returns a new object |
| {mod}`thetaverse.pp` | validate, filter, transform | returns a **new** `ThetaData` |
| {mod}`thetaverse.pl` | plot | reads result slots; optional matplotlib extra |

The analysis verbs live in three task namespaces that write onto `tdata`
(`obs` / `obsm` / `varm` / `obsp` / `uns`):

| Namespace | Verb |
| --- | --- |
| {mod}`thetaverse.diversity` | alpha / beta diversity, rarefaction, group tests |
| {mod}`thetaverse.ordination` | PCA / PCoA / NMDS, neighbour graphs, embeddings, clustering |
| {mod}`thetaverse.differential` | differential-abundance models and screens |

Fourteen curated task namespaces — {mod}`thetaverse.diversity`,
{mod}`thetaverse.ordination`, {mod}`thetaverse.differential`,
{mod}`thetaverse.taxonomy`, {mod}`thetaverse.arg`, {mod}`thetaverse.plasmid`,
{mod}`thetaverse.strain`, {mod}`thetaverse.enzyme`, {mod}`thetaverse.mag`,
{mod}`thetaverse.phylogeny`, {mod}`thetaverse.network`,
{mod}`thetaverse.longitudinal`, {mod}`thetaverse.ml` and
{mod}`thetaverse.integrate` — group one task's readers, tools and plots into a
single import, re-exporting the generic `io` / `pp` / `pl` pieces the task
needs, so a workflow reads top-to-bottom inside one namespace.

```python
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
DATA = next(
    folder / "docs" / "tutorials" / "data"
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)

tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv", sample_metadata=DATA / "samples.tsv"
)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)
tv.diversity.alpha_diversity(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
tv.pl.ordination(tdata, color="group")
```

## Why `pp` copies and the analysis verbs mutate

Filtering and CLR change the matrix. Returning a new object keeps the raw
counts (stashed in `layers["counts"]`) and makes a pipeline non-destructive.

Diversity and tests do not replace `X`. They attach results next to it, with a
provenance record. Pass `inplace=False` on a `diversity` / `ordination` /
`differential` call when you want a copy.

## Dual-accept

When `thetaverse[scverse]` is installed, the same `pp` and analysis-namespace
functions accept AnnData and return AnnData. The compute kernel is still
`ThetaData`. See {doc}`interop`.

## Where a new function goes

| If it… | Put it in |
| --- | --- |
| Reads a file into `ThetaData` | `io` |
| Changes `X` or drops rows/columns | `pp` |
| Computes a result from `X` | its task namespace (`diversity` / `ordination` / `differential` / …) |
| Draws a figure from the slots those tools filled | `pl` |

That mapping is the extensibility rule: a third-party package adds a function
that takes `ThetaData`, it does not add a plugin type.
