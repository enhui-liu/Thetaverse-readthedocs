# Functional and protein annotation

Functional annotation has two complementary layers: **read-level pathways**
(HUMAnN) and **gene/protein databases** after assembly (eggNOG / CAZy / CARD).
ThetaVerse keeps that split, then analyses both tables with the same
`pp` → task-namespace → `pl` path as a species table.

This is not a new annotation algorithm. Readers attach the tool's own
categories to `var`; the tools themselves run upstream, where a manual
invocation or another workflow already wrote the hits.

VFDB and BGC readers are extensions outside the dev MAG-first path. Their APIs
are retained, but they are not part of the current synthetic report-to-bundle
tutorial or its validation claims.

| Native capability | ThetaVerse mechanism | Boundary |
| --- | --- | --- |
| Read-level function | HUMAnN reader | Pathway abundance is not direct enzyme activity |
| Orthology and KEGG | eggNOG-mapper / KofamScan readers | Tool-native categories remain attached to features |
| CAZymes | dbCAN and HMM-domain readers | A domain hit is not substrate activity |
| Resistance | CARD/RGI and harmonized multi-caller readers | A gene call is not observed phenotype |
| Multi-assay context | Several functional assays share samples on `MuThetaData` | Related assays retain distinct units and feature axes |

Native capability categories and evaluation: {doc}`../recipes/comparison`.

## What each table is

| Application | Database | Reader | `assay_type` | Feature axis (`level`) |
| --- | --- | --- | --- | --- |
| Read-level pathways / gene families | HUMAnN | {func}`~thetaverse.enzyme.read_humann` | `pathway` | gene family or pathway |
| Orthologues / COG | eggNOG-mapper | {func}`~thetaverse.enzyme.read_emapper` | `cog` | COG category |
| KEGG orthologues | KofamScan | {func}`~thetaverse.enzyme.read_kofamscan` | `ko` | KO |
| Carbohydrate enzymes | dbCAN / CAZy | {func}`~thetaverse.enzyme.read_dbcan` | `cazyme` | family or class |
| Resistance | CARD / RGI | {func}`~thetaverse.arg.read_card` | `arg` | gene, drug class, mechanism |
| Multi-caller AMR | ABRicate, AMRFinderPlus, DeepARG, fARGene | {func}`~thetaverse.arg.read_abricate` and kin | `arg` | then {func}`~thetaverse.arg.harmonize_arg` |
| Virulence (extension) | VFDB | {func}`~thetaverse.arg.read_vfdb` | `vf` | VF category |
| Plasmids | PlasmidFinder | {func}`~thetaverse.plasmid.read_plasmidfinder` | `plasmid` | replicon |
| Mobile elements | geNomad | {func}`~thetaverse.plasmid.read_genomad` | `mge` | plasmid / virus |
| Homology search | DIAMOND / BLASTP / HMMER | not read directly | — | search output, not a profile |

antiSMASH and GECCO output have first-class extension readers in
{mod}`thetaverse.bgc`; the tools still run upstream. MAG-level KEGG hit tables use
{func}`~thetaverse.enzyme.read_kegg_hits` (a project table, not an assay).

Protein **calling** (Bakta, Prodigal, Prokka) lives on
{doc}`genomes` — that page covers the gene catalogue this page annotates.

## Read a results directory

{func}`~thetaverse.io.read_mtdata` runs whichever annotation readers find
input and skips the rest. A study that ran CARD and dbCAN but not VFDB is
still one project:

```python
import thetaverse as tv
from pathlib import Path

# Annotation result tables that ship with the tutorials, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
RESULTS = ROOT / "docs" / "tutorials" / "data" / "results"

mtdata = tv.io.read_mtdata(RESULTS)
print(sorted(mtdata.tdata_names))
```

Worked CARD / dbCAN / eggNOG / Kofam files: {doc}`../recipes/annotation`.

## Categories, not just genes

A hit is useful at more than one grain. `level` chooses the feature axis;
the unused annotation stays on `var` for enrichment.

```python
import thetaverse as tv
from pathlib import Path
import pandas as pd

work = Path("demo_card")
work.mkdir(exist_ok=True)
rows = []
for sample in [f"S{i}" for i in range(6)]:
    grp = "case" if sample in {"S0", "S1", "S2"} else "ctrl"
    for gene, drug in [("ARO_001", "beta-lactam"), ("ARO_002", "beta-lactam"),
                       ("ARO_003", "tetracycline")]:
        n = 4 if (drug == "beta-lactam" and grp == "case") else 1
        rows += [{"sample": sample, "Best_Hit_ARO": gene,
                  "Drug Class": drug, "Resistance Mechanism": "efflux"}] * n
pd.DataFrame(rows).to_csv(work / "card_hits.tsv", sep="\t", index=False)

genes = tv.arg.read_card(work, level="gene")
classes = tv.arg.read_card(work, level="drug_class")
print(genes.assay_type, genes.shape, classes.shape)
print(sorted(genes.var.columns.tolist()))
```

## Test the category, not only the gene

Two complementary questions, same `var` annotation:

- {func}`~thetaverse.enzyme.enrichment` — among features you already called
  significant, is a class over-represented?
- {func}`~thetaverse.enzyme.category_abundance` — sum inside each class first,
  then test. A class whose twenty members each move a little shows up here
  and is invisible to a hard per-gene cut-off.

```python
mtdata = tv.datasets.toy_mtdata()
arg = tv.pp.relative_abundance(mtdata["arg"])
by_class = tv.enzyme.category_abundance(
    arg, category_key="drug_class", group_key="group", inplace=False
)
print(by_class.shape)
print(by_class.var_names.tolist())
```

Figures: {func}`~thetaverse.pl.functional_profile`,
{func}`~thetaverse.pl.enrichment_dotplot`, plus the per-tool modules
(`pl.card`, `pl.dbcan`, `pl.eggnog`, `pl.vfdb`).

## HUMAnN (read-level function)

```python
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"
pathways = tv.enzyme.read_humann(PROFILES / "profile-handoff" / "humann")
coverage = tv.enzyme.read_humann(PROFILES / "demo_pathcoverage.tsv")
print(pathways.assay_type, pathways.shape, coverage.shape)
print(pathways.var_names.tolist())
```

Pair this table with the MetaPhlAn species table from {doc}`taxonomy` via
{func}`~thetaverse.integrate.correlate_tdata` — do not melt them into one wide
matrix first. That path is {doc}`community`.

## Several ARG callers

When ABRicate, DeepARG and AMRFinderPlus also ran,
{func}`~thetaverse.arg.harmonize_arg` maps columns
onto the hAMRonization schema and {func}`~thetaverse.arg.arg_tool_agreement`
shows who called the same gene. It does **not** make `beta-lactam` and
`cephalosporin` the same string.
