# Genes, MAGs and strains

Genome-resolved analysis covers assembly, gene prediction, quantification,
binning, dereplication, bin abundance and species assignment. Strain-level
callers sit one step below species; their existing ThetaVerse interfaces are
retained as an extension outside the dev MAG-first path.

Species **names** for those bins are {doc}`taxonomy` (GTDB-Tk). Protein
**function** on the gene catalogue or on each MAG is {doc}`function`.

| Native capability | ThetaVerse mechanism | Boundary |
| --- | --- | --- |
| Assembly and gene calling | Optional adapters; Bakta-annotated gene import | Execution remains upstream unless explicitly requested |
| MAG quantification | CoverM and gene-TPM readers | Abundance units remain attached to the assay |
| MAG quality | CheckM / CheckM2 / BUSCO / GUNC / QUAST summaries | A quality screen is not complete MIMAG attestation |
| Relatedness | ANI tables and optional dereplication adapters | Pairwise rows remain distinct from sample-by-genome matrices |
| Genome context | Quality, coverage, taxonomy and annotation in one `MuThetaData` | Relations do not turn association into mechanism |

Native capability categories and evaluation: {doc}`../recipes/comparison`.

The current `dev` tutorial starts with the synthetic
[MAG report-to-bundle path](../../tutorials/mag/index.ipynb), from quality and
taxonomy to sample-level abundance, annotation relations and project export.
It is not an L4 reference or public-data workflow.

## Assembly and a gene catalogue

Assembly and gene calling run upstream; ThetaVerse reads the tables they
produce.

| Step | Upstream product | ThetaVerse |
| --- | --- | --- |
| Assemble | MEGAHIT / metaSPAdes / QUAST | upstream; no reader needed downstream |
| Call genes | metaProdigal | {func}`~thetaverse.mag.read_bakta` for Bakta-annotated genes |
| Dereplicate genes | cd-hit | upstream |
| Quantify genes | Salmon | {func}`~thetaverse.mag.read_gene_tpm`, {func}`~thetaverse.mag.parse_salmon_quant_sf` |

The gene table is `assay_type="gene"`. Bakta output is the same type via
{func}`~thetaverse.mag.read_bakta`. Annotate those proteins on {doc}`function`.

## MAGs

| Step | Upstream product | ThetaVerse |
| --- | --- | --- |
| Bin | MetaWRAP (several binners + refine) | upstream |
| Dereplicate | dRep | upstream |
| Quantify | CoverM | {func}`~thetaverse.mag.read_coverm` → `coverage` |
| Species + tree | GTDB-Tk | {func}`~thetaverse.taxonomy.read_gtdbtk` — see {doc}`taxonomy` |
| Quality | CheckM2 | CheckM / CheckM2 / BUSCO / GUNC / QUAST reports; {func}`~thetaverse.mag.summarize_mag_quality`, {func}`~thetaverse.mag.summarize_mimag_quality` |

Quality, ANI and MAG-membership reports are **project tables**, not assays.
{func}`~thetaverse.io.read_mtdata` stores them under `mtdata.tables`.

```python
import pandas as pd
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the repository, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
RESULTS = ROOT / "docs" / "tutorials" / "data" / "results"
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"

quality = pd.DataFrame(
    {
        "Name": ["binA", "binB", "binC"],
        "Completeness": [97.0, 72.0, 40.0],
        "Contamination": [1.2, 8.0, 12.0],
    }
)
summary = tv.mag.summarize_mag_quality(quality)
print(summary[["genome", "quality_score", "quality_tier"]].to_string(index=False))
print(summary.loc[summary["genome"].eq("binA"), "quality_score"].iloc[0])
```

The score is CheckM-style: completeness minus five times contamination, so
binA lands at 97.0 − 6.0 = 91.0. Tiers are `high-screen` / `medium-screen` /
`low-screen`: completeness and
contamination alone are not the full MIMAG high-quality standard.

```python
cov = tv.mag.read_coverm(PROFILES / "coverm_wide.tsv", method="tpm")
gtdb = tv.taxonomy.read_gtdbtk(RESULTS / "gtdbtk", rank="species")
print(cov.assay_type, cov.shape, gtdb.shape)
```

Figures: {func}`~thetaverse.pl.mag_quality`, {func}`~thetaverse.pl.mimag_quality`.

## Strain (below species, extension)

The strain readers and analyses below are retained public extension APIs. They
are outside the dev MAG-first tutorial and are not first-paper core or L4
claims.

{func}`~thetaverse.strain.read_instrain` and {func}`~thetaverse.strain.read_strainscan`.
MetaPhlAn SGB profiles remain `assay_type="taxonomy"`; see {doc}`taxonomy`. Analysis:
{func}`~thetaverse.strain.strain_profile_analysis`,
{func}`~thetaverse.strain.strain_distance_from_compare`.

```python
# Small inStrain-style tables written here to show both readers.
work = Path("demo_instrain")
work.mkdir(exist_ok=True)
pd.DataFrame(
    {
        "sample": ["S1", "S1", "S2", "S2"],
        "genome": ["MAG1", "MAG2", "MAG1", "MAG2"],
        "coverage": [80.0, 35.0, 70.0, 0.0],
    }
).to_csv(work / "genome_info.tsv", sep="\t", index=False)
pd.DataFrame(
    {"name1": ["S1", "S2"], "name2": ["MAG1", "MAG1"], "popANI": [100.0, 99.2]}
).to_csv(work / "comparison.tsv", sep="\t", index=False)

profile = tv.strain.read_instrain_profile(work / "genome_info.tsv")
compare = tv.strain.read_instrain_compare(work / "comparison.tsv")
print(profile.shape, list(compare.obsp))
```

## After the genome tables exist

CoverM abundances and gene TPM tables take the same filter → diversity → DA
path as a species table ({doc}`community`). Functional annotation of the
genes or of each MAG is {doc}`function`.
