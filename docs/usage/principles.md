# Positioning

What ThetaVerse is for, how its native capability categories fit together, and
the three analysis rules the rest of the library follows.

Repository narrative:
[README](https://github.com/PKU-EMBL/ThetaVerse#readme).

## Pitch

**ThetaVerse is a Python library for downstream microbial analysis, not a
pipeline you join.** Upstream tools write tables. Shared objects hold those
tables; a composable grammar of `pp`, the analysis task namespaces and `pl`
runs on them; you import the package into the environment you already have.

The objects use familiar annotated-table conventions while keeping a
metagenomics-native core:

| ThetaVerse | Role |
| --- | --- |
| {class}`~thetaverse.core.ThetaData` | One annotated sample-by-feature table |
| {class}`~thetaverse.core.MuThetaData` | Several tables over one sample space |

AnnData / MuData / BIOM are an optional hand-off (`thetaverse[scverse]`,
`thetaverse[biom]`).

## Where that sits

```
reads / MAGs / annotation tools
        │
        └─ upstream execution or existing result files
                    │
                    ▼
              ThetaVerse readers
                    │
                    ▼
              ThetaData / MuThetaData
                    │
        ├─ tv.pp / tv.diversity / tv.ordination / tv.differential / tv.pl
        └─ AnnData / MuData / BIOM interchange
```

| Stage | What it provides | ThetaVerse boundary |
| --- | --- | --- |
| Upstream execution | Reads-to-tables workflows, reference databases and specialist tools | Run separately or import existing results |
| Data objects | Sample/feature axes, assays, relations, evidence and provenance | Native `ThetaData` / `MuThetaData` contract |
| Analysis grammar | Preprocessing, diversity, ordination, differential abundance and task-specific methods | Explicit composable Python calls |
| Visualization | Figures bound to stored results | `pl` functions and `PlotSpec` replay |
| Interchange | Common scientific formats | Optional conversions with axis and metadata checks |

Shannon, PERMANOVA, ANCOM and PCoA are established methods, not the product.
The product is that a 16S table and a MAG study with CARD, dbCAN and GTDB-Tk
sitting next to it use the same objects, the same verbs and the same figures.

The native capability categories and a falsifiable evaluation on shipped
fixtures are documented in {doc}`recipes/comparison`.

## Application layers

Read the library in the order of the scientific questions — species, function,
genome-resolved tables, then community statistics — not as a list of `io`
functions. The map, including what remains upstream, is
{doc}`applications/index`. antiSMASH output ingestion is available; execution
remains upstream.

| Scientific question | ThetaVerse layer |
| --- | --- |
| What is in the reads or MAGs? | {doc}`applications/taxonomy` |
| What are the reads or genes doing? | {doc}`applications/function` |
| Which genomes and genes are present? | {doc}`applications/genomes` then {doc}`applications/function` |
| Do groups or assays differ? | {doc}`applications/community` |
| Can the result be traced and reloaded? | {doc}`objects`, {doc}`interop` and {doc}`../tutorials/mag/04-export-reload` |

## Three analysis rules

### 1. One study, several tables

A MAG study is almost never one table. The same samples yield taxonomy, ARGs,
CAZymes, KOs, virulence hits, plus files that are not matrices (bins, trees,
tool directories).

- {class}`~thetaverse.core.ThetaData` is one table + `obs` / `var` / `layers`
  / `obsm` / `varm` / `obsp` / `uns` + provenance. Informal name: **`tdata`**.
- {class}`~thetaverse.core.MuThetaData` is several `ThetaData` objects sharing
  samples, plus an artifact registry. Informal name: **`mtdata`**.
  `mtdata.mod` is an alias of `mtdata.assays`. Use
  {func}`~thetaverse.core.MuThetaData.query_samples` for one metadata selection
  across assays.

{func}`~thetaverse.integrate.correlate_tdata`, Mantel and Procrustes ask whether two
tables imply the same sample relationships. That is a first-class operation,
not a second script that merges wide matrices.

Everything else in the library reads and writes those two types. A third-party
reader or analysis function extends ThetaVerse by speaking `ThetaData`, not by
forking the package.

### 2. Composable grammar

Namespaces give each function an obvious home:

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
clr = tv.pp.clr(tdata)  # Euclidean geometry for compositional methods
print(tdata.shape, clr.shape)
tv.diversity.alpha_diversity(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
tv.pl.ordination(tdata, color="group")
```

`io` lands tool output on a `ThetaData`. `pp`, the analysis task namespaces
and `pl` take that object (or AnnData, when the optional interchange extra is
installed). You compose the calls yourself. Optional upstream command recipes
are available separately in {doc}`execution`.

Rarefaction depth, pseudocounts, structural zeros, incomplete pairs and
non-converged models stay visible. A failed fit is a failed fit, not a
non-significant row.

### 3. Not a distribution

ThetaVerse is a library:

- `import thetaverse` needs only numpy / pandas / scipy.
- Tool execution is optional: `external` and `workflows` drive separately
  installed programs; reference databases are never bundled or fetched implicitly.
- Leave when you want: {func}`~thetaverse.io.to_anndata`,
  {func}`~thetaverse.io.to_mudata`, {func}`~thetaverse.io.write_biom`.
- It is not a replacement for a workflow manager or a platform distribution.

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
adata = tv.io.to_anndata(tdata)          # optional hand-off
adata = tv.pp.relative_abundance(adata)  # dual-accept when the extra is present
print(type(adata).__name__, adata.shape)
```

## Explicit contracts, library form

ThetaVerse keeps scientific discipline explicit while staying a plain Python
library:

- **Typed inputs**: `assay_type` on objects; `artifact_type` on external
  file references.
- **Actions as functions**: a `pp` or task-namespace call is a plain function
  of an object, not a platform plugin; a `pl` call renders figures that replay
  from a JSON `PlotSpec`.
- **Provenance on the object**: `tdata.provenance` holds one record per
  operator.
- **Auditable composites**: {func}`~thetaverse.diversity.core_metrics` (rarefy →
  α/β → PCoA, manifest in `uns`) and
  {func}`~thetaverse.phylogeny.core_metrics_phylogenetic` (Faith's PD + both
  UniFracs) run a whole first-pass analysis in one recorded call.

The same scientific story composes in a notebook as functions, stage by
stage —

**Land** (`io`) → **Curate** (`pp`) → **Ask** (`diversity` / `ordination` /
`differential` and the other task namespaces) → **See** (`pl`) —

with each step an explicit call recorded on the object. The fourteen curated
task namespaces (`thetaverse.diversity`, `thetaverse.ordination`,
`thetaverse.differential`, `thetaverse.taxonomy`, `thetaverse.arg`,
`thetaverse.plasmid`, `thetaverse.strain`, `thetaverse.enzyme`,
`thetaverse.mag`, `thetaverse.phylogeny`, `thetaverse.network`,
`thetaverse.longitudinal`, `thetaverse.ml`, `thetaverse.integrate`) group one
task's readers, tools and plots into a single import; the generic `io` / `pp` /
`pl` layers cover the task-independent steps.

## Capability claims

ThetaVerse does not claim uniqueness for established statistical methods. The
falsifiable question is whether the object model keeps a study, its assays and
its evidence connected:

| Capability | Native mechanism | Claim boundary |
| --- | --- | --- |
| Shared study state | `ThetaData` / `MuThetaData` | Related tables retain sample identity |
| Cross-assay questions | `correlate_tdata`, Mantel, Procrustes | Association is not mechanism |
| Metagenomics semantics | Taxonomic ranks, compositional transforms, ARG/CAZy annotations and MAG quality tables | Domain semantics do not establish biological validity |
| Traceable figures | `pl` and `PlotSpec` | Replay of supported plot types is not full workflow replay |
| Portable state | Manifests and project bundles | Reloadability is not executable replay |

Species, function, MAG and community each have a native capability table in
{doc}`recipes/comparison`. Scope limits remain listed on
{doc}`applications/index`.

## Package materials

A usable local-checkout install, a reproducible notebook path and a short
install-to-figure recording are repository deliverables. Public package and
documentation entry points are not active yet.

| Material | Where |
| --- | --- |
| Installable checkout | {doc}`../install` — from the checkout root, `python -m pip install -e '.[plot,bundle]'`; remote repository access requires owner permission |
| Install to composition / PCoA | {doc}`../get_started/walkthrough` |
| Native capability inventory | {doc}`capability-matrix` |
| Evidence boundaries | {doc}`evidence` |

## What ThetaVerse is not

- Not a bulk / single-cell / spatial multi-omics method zoo
- Not a replacement for workflow managers
- Not a host for multi-gigabyte reference databases — those belong to the
  upstream tools that produce the tables
- Not a platform distribution
- Not a new differential-abundance school — export and call established
  reference implementations when a reviewer asks for those designs
- Not an autonomous agent

## Next

- {doc}`recipes/comparison` — native capability categories and the shipped evaluation
- {doc}`applications/index` — species, function, MAG and community layers
- {doc}`quickstart` — end-to-end analysis path
- {doc}`objects` — `tdata` / `mtdata` fields and result keys
- {doc}`analysis` — diversity, composition and multi-table association
- {doc}`../api/index` — public API map
