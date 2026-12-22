# Species annotation

Species annotation is **two complementary questions**, plus the 16S table most
notebooks start from. Read-based profiling and MAG classification are not the
same layer.

| Question | ThetaVerse |
| --- | --- |
| What is in these **reads**? | {func}`~thetaverse.taxonomy.read_metaphlan`. No Kraken2/Bracken report reader |
| What is this **MAG / gene**? | {func}`~thetaverse.taxonomy.read_gtdbtk` |
| What is in this **16S / OTU / ASV** table? | {func}`~thetaverse.io.read_abundance_table`, {func}`~thetaverse.io.read_biom` |

All three become `assay_type="taxonomy"`, including MetaPhlAn SGB profiles, and
then use the same {doc}`community` verbs.

| Native capability | ThetaVerse mechanism | Boundary |
| --- | --- | --- |
| Read taxonomy | MetaPhlAn profile reader | Read-based evidence remains distinct from MAG evidence |
| MAG taxonomy | GTDB-Tk reader | Taxonomic assignment is not genome-quality attestation |
| Lineage operations | `split_taxonomy` / `collapse_features` | Rank aggregation preserves the declared lineage layout |
| Generic taxonomy | 16S / BIOM table import | Input provenance and assay type remain explicit |

Native capability categories and evaluation: {doc}`../recipes/comparison`.

## Collapse a lineage table

Feature names are often Greengenes/SILVA-style lineages. Split them, then
sum to a rank — the usual “phylum barplot” table:

```python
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

tdata = tv.datasets.toy_taxonomy()
print(tdata.assay_type)
print(tdata.var.columns.tolist())

ranks = tv.taxonomy.split_taxonomy(tdata.var_names)
print(list(ranks.columns))

phylum = tv.taxonomy.collapse_features(tdata, by="phylum")
print(phylum.shape)
print(phylum.var_names.tolist())
```

`by` is a column on `var`. If you pass a taxonomic rank (`phylum`, `genus`,
…) and that column is missing, the lineage string is split first.

## Reads: MetaPhlAn

```python
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"
taxa = tv.taxonomy.read_metaphlan(PROFILES / "metaphlan-merged.tsv")
# MetaPhlAn SGB profiles remain taxonomy evidence, not strain evidence
print(taxa.assay_type, taxa.shape)
```

The profiler runs upstream — a manual MetaPhlAn run or another workflow
already wrote the profile; the reader is the entry point here.

## MAGs: GTDB-Tk

```python
gtdb = tv.taxonomy.read_gtdbtk(RESULTS / "gtdbtk", rank="genus")
print(gtdb.assay_type, gtdb.var_names.tolist())
```

`rank` chooses the feature axis (`phylum`, `genus`, …), the same idea as
`level=` on CARD/dbCAN. Trees: {mod}`thetaverse.pl.gtdb_subtree`. Quality and
abundance of those bins are {doc}`genomes`, not this page.

## 16S and BIOM

```python
tdata = tv.io.read_abundance_table(
    RESULTS.parent / "counts.tsv",
    sample_metadata=RESULTS.parent / "samples.tsv",
    assay_type="taxonomy",
)
tv.io.write_biom(tdata, "table.biom.json")  # written here, then read back
tdata = tv.io.read_biom("table.biom.json")
print(tdata.assay_type, tdata.shape)
```

## After the species table exists

```python
tdata = tv.datasets.toy_taxonomy()
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
rel = tv.pp.relative_abundance(tdata)
tv.diversity.alpha_diversity(rel, metric=["shannon", "observed"])
print("shannon" in rel.obs.columns)
```

Composition and taxonomy barplots: {func}`~thetaverse.pl.composition`,
{func}`~thetaverse.pl.taxa_barplot`. Full community path: {doc}`community`.
Published shotgun taxonomy: {doc}`../../tutorials/zeller_crc`.
