# ThetaVerse capability categories and evaluation

Shannon, Bray–Curtis, PERMANOVA and ANCOM are established methods, not
ThetaVerse inventions. ThetaVerse contributes a metagenomics-native data and
analysis framework: shared objects hold related assays, explicit units and
provenance, and a composable grammar supports the next analysis question.

This page defines the native capability categories and a falsifiable evaluation
on shipped fixtures. It does not claim that one p-value is more correct than
another or that interface availability establishes biological validation.

Product boundaries: {doc}`../principles`. Application map:
{doc}`../applications/index`. Install-to-figure:
{doc}`../../get_started/walkthrough`.

## Native capability categories

| Category | ThetaVerse contract | Evidence boundary |
| --- | --- | --- |
| Data ingestion and interchange | Readers land taxonomic, functional, genome-resolved and generic tables on `ThetaData` / `MuThetaData`; optional AnnData, MuData, BIOM and Zarr interchange preserves axes and metadata | A reader validates import structure, not the upstream biological claim |
| Preprocessing and quality control | Filtering, normalization, compositional transforms, sparse-aware operations and explicit validation | Thresholds and missing evidence remain visible; preprocessing choices are not biological validation |
| Taxonomic profiling | MetaPhlAn, GTDB-Tk, CAMI and generic taxonomy readers share lineage-aware operations | Read-based, MAG-based and 16S evidence remain distinct |
| Functional annotation | HUMAnN, eggNOG, KofamScan, KEGG, dbCAN, CARD/RGI and related readers retain tool-native categories | Annotation is not enzyme activity, substrate use or observed host assignment |
| Genome-resolved analysis | MAG quality, abundance, ANI, gene and contig context compose in one project | Quality screens are not complete MIMAG attestation; strain interfaces remain extensions |
| Community statistics | Diversity, ordination, differential abundance and group tests run on shared objects | Method assumptions, effect sizes and uncertainty must be reported |
| Multi-assay integration | `correlate_tdata`, Mantel and Procrustes ask whether assays share sample structure | Association is not causality and does not establish mechanism |
| Visualization and replay | Plotting functions and `PlotSpec` connect figures to stored results | A rendered figure is not independent scientific validation |
| Provenance and persistence | Operation records, manifests and portable project bundles preserve inspectable state | A reloadable bundle is not executable replay of every upstream step |
| Optional execution | Explicit adapters and workflow recipes plan or run separately installed tools | Dry runs, simulated executables and API checks are not real-tool or biological validation |

## Evaluation: does the object model do useful work?

The evaluation asks whether ThetaVerse can keep a study and its related assays
connected without collapsing distinct quantities.

1. **One public table, community questions, in process.** A shipped cohort loads
   and returns finite Shannon values and a PERMANOVA \(R^2\) / \(p\) on a
   metadata column.
2. **Two tables, one sample space.** Taxonomy and a second assay return a Mantel
   statistic without first binding a wide matrix.

If those checks fail, the corresponding capability claim must be narrowed. If
they pass, they establish software behavior on the shipped fixture, not
biological validity or general superiority.

### A. One table — Zeller 2014 CRC stool

157 stools, CRC vs control, terminal MetaPhlAn lineages — the published
table, once exported with {func}`~thetaverse.io.tdata_to_frame` or read with
{func}`~thetaverse.io.read_abundance_table`, is another `ThetaData`.

```python
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
DATA = ROOT / "docs" / "tutorials" / "data"

tdata = tv.io.read_abundance_table(
    DATA / "zeller_crc_features.tsv", sample_metadata=DATA / "zeller_crc_samples.tsv"
)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
rel = tv.pp.relative_abundance(tdata)
tv.diversity.alpha_diversity(rel, metric="shannon")
alpha = tv.diversity.alpha_group_significance(
    rel, group_key="study_condition", metric="shannon"
)
tv.diversity.beta_diversity(rel, metric="braycurtis")
permanova = tv.diversity.permanova(
    rel, group_key="study_condition", permutations=99, seed=7
)
print(rel.shape)
print(alpha)
print(f"PERMANOVA R2={float(permanova['r_squared']):.4f} p={float(permanova['pvalue']):.4g}")
```

Figures stay on the same object: `tv.pl.composition(rel, group_key="study_condition", top_n=12)`
and `tv.pl.ordination(rel, color="study_condition")`. The full notebook is
{doc}`../../tutorials/zeller_crc`. The two-minute recording is
{doc}`../../get_started/walkthrough`.

### B. Two tables — taxonomy vs ARG on one sample space

```python
import thetaverse as tv

mtdata = tv.datasets.toy_mtdata()
association = tv.integrate.correlate_tdata(
    mtdata, "taxonomy", "arg", permutations=99, seed=7
)
print(sorted(mtdata.tdata_names))
print(
    int(association["n_samples"]),
    round(float(association["statistic"]), 4),
    float(association["pvalue"]) <= 1,
)
```

{func}`~thetaverse.integrate.mantel` and {func}`~thetaverse.integrate.procrustes` are the
distance / ordination forms of the same question. A published MAG cohort with
CARD next to taxonomy uses the same call with real `read_mtdata` input.

### What would falsify a capability claim

| If this happens | The claim that fails |
| --- | --- |
| `load_benchmark("zeller-crc-2014")` cannot be filtered and yield finite Shannon and a PERMANOVA \(R^2\) in \( [0, 1] \) | The shipped cohort supports the documented in-process community path |
| `correlate_tdata` on `toy_mtdata()` cannot return a finite Mantel statistic and a sample count | Several assays cannot share one sample-space query |
| CARD / HUMAnN / CoverM cannot use the same `pp` and analysis-namespace path as the species table | The shared grammar does not cover those assay types |
| The README or this page presents Shannon, PERMANOVA or ANCOM as ThetaVerse inventions | The contribution statement is inaccurate |
| Kraken2, cd-hit or MetaWRAP are advertised as wrapped | The optional-execution boundary is inaccurate |

**Not a falsifier:** a Shannon or PERMANOVA value differing from another
implementation at floating-point or permutation granularity. Numerical
conformance requires a fixed reference, tolerance and recorded conditions.

**Not a falsifier:** missing readers for tools that remain upstream. Their
absence is a documented scope boundary, not a silent feature.

## Export boundary

ThetaVerse can write the same relative-abundance table and metadata for an
external R analysis. The export contract preserves sample IDs, orientation and
scale; it does not wrap the external method inside a ThetaVerse namespace.

```python
from pathlib import Path

import thetaverse as tv

rel = tv.pp.relative_abundance(tv.datasets.toy_taxonomy())
out = Path("analysis-export")
out.mkdir(exist_ok=True)
rel.obs[["group"]].to_csv(out / "metadata.tsv", sep="\t")
tv.io.write_table(
    tv.io.tdata_to_frame(rel, orientation="features_are_rows"),
    out / "table.tsv",
)
print((out / "table.tsv").is_file())
```

<!-- docs-test: skip (R; not executed) -->
```r
feat <- read.delim("analysis-export/table.tsv", row.names = 1, check.names = FALSE)
meta <- read.delim("analysis-export/metadata.tsv", row.names = 1)
stopifnot(all(colnames(feat) == rownames(meta)))
```

See {doc}`export-r` for method-specific export requirements.

## Package materials

A usable local-checkout install, a reproducible method and a short
install-to-figure path are repository deliverables. Public package and
documentation entry points are not active yet. Journal acceptance is the
editors' decision and is not claimed here.

| Material | In this repository |
| --- | --- |
| Installable checkout | {doc}`../../install` — from the checkout root, `python -m pip install -e '.[plot,bundle]'`; remote repository access requires owner permission |
| Reproducible method and recording | {doc}`../../get_started/walkthrough` |
| Source repository | https://github.com/PKU-EMBL/ThetaVerse |
| Native capability inventory | {doc}`../capability-matrix` |
| Explicit scope limits | {doc}`../applications/index` and {doc}`../evidence` |

## What to take from the evaluation

| Step | ThetaVerse mechanism | What the check establishes |
| --- | --- | --- |
| Hold the study | `ThetaData` / `MuThetaData` | Related tables retain shared sample identity |
| Keep quantities distinct | Typed assays, layers, units and project tables | A projection does not silently become another measurement |
| Ask across assays | `correlate_tdata`, Mantel, Procrustes | Multi-table questions are first-class operations |
| Preserve the path | Provenance, manifests and bundles | The analysis state can be inspected and reloaded |
| State the limit | L0–L4 evidence labels | Software checks are not promoted to biological validation |
