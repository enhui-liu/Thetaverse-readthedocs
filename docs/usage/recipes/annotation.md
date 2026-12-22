# Reading annotation output

Every annotation tool writes tidy tables. The task-package readers load those
straight into the data model, so the annotation output and the analysis sit
on one object rather than two scripts. The application map
(species vs function vs MAG) is {doc}`../applications/index`; this page is
the worked CARD / dbCAN / eggNOG path.

## One reader per tool

| Reader | Reads | `assay_type` | Features are |
| --- | --- | --- | --- |
| `tv.arg.read_card` | CARD/RGI | `arg` | Resistance genes, drug classes or mechanisms |
| `tv.enzyme.read_dbcan` | dbCAN | `cazyme` | CAZy families or classes |
| `tv.enzyme.read_emapper` | eggNOG-mapper | `cog` | COG categories |
| `tv.arg.read_vfdb` | VFDB | `vf` | Virulence factor categories |
| `tv.plasmid.read_plasmidfinder` | PlasmidFinder | `plasmid` | Plasmid replicons |
| `tv.taxonomy.read_gtdbtk` | GTDB-Tk | `taxonomy` | Taxa at a chosen rank |
| `tv.mag.read_bakta` | Bakta | `gene` | Feature types per bin |
| `tv.mag.read_mag_quality` | CheckM / CheckM2 | project table | One row per MAG |
| `tv.mag.read_ani_table` | FastANI / skani | project table | Pairwise MAG comparisons |
| `tv.mag.read_mag_assignments` | Reactor/cohort report | project table | One row per MAG |

Each takes **either** a specific file **or** the directory the tool wrote:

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
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"

args = tv.arg.read_card(RESULTS / "card")            # finds card_hits.tsv itself
print(args.shape)
args = tv.arg.read_card(RESULTS / "card" / "card_hits.tsv")   # or name it directly
print(args.shape, args.assay_type)
```

Post-MAG quality, ANI and membership reports are project tables rather than
assays. `tv.io.read_mtdata(...)` stores them under `mtdata.tables[...]` with
their canonical rows intact; only sample × feature outputs become modalities.

## A worked example

```python
import pandas as pd
from pathlib import Path
import thetaverse as tv

work = Path("demo_card")
work.mkdir(exist_ok=True)

# Stand in for what an RGI run writes.
rows = []
for sample in [f"S{i}" for i in range(6)]:
    grp = "case" if sample in {"S0", "S1", "S2"} else "ctrl"
    for gene, drug in [("ARO_001", "beta-lactam"), ("ARO_002", "beta-lactam"),
                       ("ARO_003", "tetracycline")]:
        n = 4 if (drug == "beta-lactam" and grp == "case") else 1
        rows += [{"sample": sample, "Best_Hit_ARO": gene,
                  "Drug Class": drug, "Resistance Mechanism": "efflux"}] * n
pd.DataFrame(rows).to_csv(work / "card_hits.tsv", sep="\t", index=False)

arg = tv.arg.read_card(work)
print(arg)
print("feature annotation:", list(arg.var.columns))
```

The reader attaches the tool's own annotation to `var` — drug class and
resistance mechanism here, CAZy class for dbCAN, COG category for eggNOG. That
annotation is what makes enrichment possible.

## Choosing the feature axis

An RGI hit is meaningful at three levels, so `level` picks which becomes the
feature axis:

```python
genes    = tv.arg.read_card(work, level="gene")
classes  = tv.arg.read_card(work, level="drug_class")
print(genes.shape, classes.shape)
```

`read_dbcan` does the same with `level="family"` or `"class"`, and
`read_gtdbtk` takes `rank="phylum"`, `"genus"`, and so on.

## Samples with no hits

"Searched and nothing found" is not the same as "not searched". Pass the full
sample list so the first case becomes an all-zero row rather than an absent one:

```python
every_sample = [f"S{i}" for i in range(8)]     # S6, S7 had no ARG hits
arg = tv.arg.read_card(work, samples=every_sample)
print(arg.shape, "-> zero rows kept:", (arg.X.sum(axis=1) == 0).sum())
```

## A whole results directory at once

```python
mtdata = tv.io.read_mtdata(work, name="cohort")
print(mtdata)
```

`read_mtdata` runs whichever readers find their input and registers each as an
tdata. A tool that did not run is skipped rather than being an error — few
studies run all seven.

Attach the study metadata once and it broadcasts everywhere:

```python
metadata = pd.DataFrame(
    {"group": ["case"] * 3 + ["ctrl"] * 3},
    index=[f"S{i}" for i in range(6)],
)
mtdata.sample_metadata = metadata
mtdata.sync_sample_metadata()
print(mtdata["arg"].obs.head())
```

## Testing which categories differ

This is the payoff for the `var` annotation:

```python
arg = mtdata["arg"]
arg = tv.pp.relative_abundance(arg)
tv.differential.differential_abundance(arg, group_key="group", min_group_size=3)

result = tv.get_differential_abundance(arg)
hits = result.loc[result["significant"], "feature"].tolist()
if hits:
    enriched = tv.enzyme.enrichment(arg, hits, category_key="drug_class",
                                min_category_size=1)
    print(enriched[["category", "n_in_set", "fold_enrichment", "qvalue"]])
```

`enrichment` asks whether a category is over-represented among the features you
selected. The complement avoids picking a threshold at all — it sums abundance
within each category and tests the categories directly:

```python
by_class = tv.enzyme.category_abundance(arg, category_key="drug_class",
                                    group_key="group")
print(by_class)
```

That distinction matters: a category whose twenty members each shift slightly is
invisible to an over-representation test, because no member passes the
threshold, but obvious once summed.

## Per-sample tools

The readers above load a workflow's *merged* output. ABRicate, AMRFinderPlus,
DeepARG and fARGene instead write one report per sample, so their readers take
either a single report or a directory of them:

```python
import pandas as pd
from pathlib import Path
import thetaverse as tv

arg_dir = Path("demo_abricate")
arg_dir.mkdir(exist_ok=True)

header = ("FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\t%COVERAGE\t%IDENTITY"
          "\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n")
for sample, genes in (("S01", ["blaTEM-1", "tetA"]), ("S02", ["tetA"])):
    rows = "".join(
        f"{sample}.fa\tc1\t1\t900\t+\t{g}\t100\t99.5\tncbi\tNG_1\tprod\tbeta-lactam\n"
        for g in genes
    )
    (arg_dir / f"{sample}_abricate.tsv").write_text(header + rows)

# S03 was screened and nothing was found — say so, so it is a zero row.
args = tv.arg.read_abricate(arg_dir, samples=["S01", "S02", "S03"])
print(args)
print(args.X)
```

The sample name is recovered from the filename, with the tool's suffix
stripped: `S01_abricate.tsv` becomes `S01`, and `S01.mapping.ARG` becomes `S01`
for DeepARG.

## Reconciling several ARG tools

Five ARG callers report the same biology in five incompatible schemas.
`harmonize_arg` maps them onto the hAMRonization common schema:

```python
abricate = pd.read_csv(arg_dir / "S01_abricate.tsv", sep="\t")
deeparg = pd.DataFrame({
    "#ARG": ["MACROLIDE"], "read_id": ["orf7"], "best-hit": ["ermB"],
    "predicted_ARG-class": ["macrolide"], "identity": ["0.88"],
})

harmonized = tv.arg.harmonize_arg(
    {"abricate": abricate, "deeparg": deeparg}, sample="S01"
)
print(harmonized[["gene_symbol", "analysis_software_name",
                  "sequence_identity", "drug_class"]])
```

DeepARG reports identity as a fraction; it is rescaled to a percentage so the
column means one thing.

Tools disagree by design — DeepARG finds remote homologues alignment misses,
AMRFinderPlus finds point mutations the others cannot — so the disagreement is
worth seeing rather than averaging away:

```python
print(tv.arg.arg_tool_agreement(harmonized)[["n_tools", "tools", "n_hits"]])
```

A gene called by one tool is not automatically a false positive. Turn the
harmonized table into a ThetaData when you want to analyse it:

```python
combined = tv.arg.arg_tdata(harmonized, level="gene_symbol")
print(combined.var[["called_by", "n_tools"]])
```

```{note}
**What harmonization does not do**

It makes the *columns* agree, not the *values*. One tool's `beta-lactam`
and another's `cephalosporin` stay distinct strings. Mapping those onto the
ARO ontology is a separate upstream normalisation step —
[argNorm](https://github.com/BigDataBiology/argNorm) does it before the
tables reach ThetaVerse; claiming comparability without it would be wrong.
```

## KEGG and mobile elements

```python
kofam_dir = Path("demo_kofam")
kofam_dir.mkdir(exist_ok=True)
(kofam_dir / "S01_kofamscan.tsv").write_text(
    "gene1\tK00001\ngene2\tK00002\ngene3\tK00001\tgene4\n"
)

ko = tv.enzyme.read_kofamscan(kofam_dir)
print(ko.X)          # gene4 had no KO and is simply absent
```

`tv.plasmid.read_genomad` reads plasmid and virus predictions the same way, carrying the
score, topology and AMR-gene count into `var` — which is what tells you whether
a resistance gene sits on something mobile.

For HUMAnN functional profiling, keep gene-family abundance and pathway
abundance/coverage as separate assays:

```python
pathways = tv.enzyme.read_humann(
    PROFILES / "profile-handoff" / "humann",
    table="pathabundance",
    samples=["S01", "S02"],
)
print(pathways.shape, pathways.obs_names.tolist())
```

Run HUMAnN itself upstream (it is its own conda environment); the reader is
the entry point here. It records whether special (`UNMAPPED`, `UNINTEGRATED`)
or stratified rows were dropped, so downstream pathway plots can report
exactly which rows were analysed.

## Building a project by hand

```python
mtdata = tv.core.MuThetaData(name="study")
mtdata.add_tdata("arg", arg)
mtdata.add_artifact("bins", "work/bins/", kind="mag", tool="metabat2")
tv.io.save_mtdata(mtdata, "results/study", overwrite=True)
```

Artifacts are recorded by path, not copied, so saving a project never duplicates
a multi-gigabyte tool output.

## Next

- Task API references ([`thetaverse.arg`](../../api/arg.md), [`thetaverse.enzyme`](../../api/enzyme.md), [`thetaverse.mag`](../../api/mag.ipynb), [`thetaverse.taxonomy`](../../api/taxonomy.ipynb)) — every reader's parameters
- [Downstream analysis](downstream.ipynb) — testing the tables you just loaded
