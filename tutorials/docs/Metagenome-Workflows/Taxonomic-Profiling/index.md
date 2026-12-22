# Species profiles and MAG taxonomy

| Input | Task | Result |
| --- | --- | --- |
| Paired shotgun FASTQ | [Plan reference A](../primary-analysis-from-paired-reads.ipynb#read-based-reference-a), including read QC and host removal. | Sample-level taxonomic and functional profiles |
| Reads prepared for profiling | [Plan the standalone species-profiling recipe](plan-species-profiling.ipynb). | Taxonomic relative abundance per sample |
| Existing species-profile report | [Read a species profile](inspect-metaphlan-species-profiles.ipynb). | Sample-by-species percentages, excluding other ranks |
| MAG FASTA files | [Plan genome lineage classification](plan-mag-classification.ipynb). | Lineage assignment per classified MAG |
| Existing taxonomy summary | [Join taxonomy output with annotation metrics](../Assembly-and-MAGs/join-bakta-metrics-with-gtdbtk.ipynb). | Lineage and annotation metrics indexed by MAG ID |
| Existing abundance matrix with taxonomy | [Analyse the profile with ThetaData](summarize-sample-abundance-profiles.ipynb). | Community summaries, plots and a saved assay |

A MAG lineage is an assignment to a genome. Relative abundance requires sample measurements. Record the reference release for both types of results. See [Blanco-Míguez et al., 2023](https://doi.org/10.1038/s41587-023-01688-w) for the species-profiling method.

```{toctree}
:hidden:

plan-species-profiling
inspect-metaphlan-species-profiles
plan-mag-classification
summarize-sample-abundance-profiles
```
