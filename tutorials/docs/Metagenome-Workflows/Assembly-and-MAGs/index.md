# Assembly and metagenome-assembled genomes

The steps below follow the files from contigs to bins and from representative genomes to per-sample abundance. Keep the assembly identifier with contig and bin IDs so annotations can be traced after catalog construction.

## Recover and screen genomes

| Stage | ThetaVerse entry point | Handoff |
| --- | --- | --- |
| Assemble contigs | [Plan assembly and review the contig FASTA](assemble-contigs.ipynb) | Contigs, assembly statistics and the scope of contig IDs |
| Map reads and bin contigs | [Plan mapping and bin recovery](map-reads-and-bin-contigs.ipynb) | BAM, depth, bin FASTA and contig-to-bin assignments |
| Screen MAG quality | [Plan genome-quality assessment and inspect evidence](screen-mag-quality.ipynb) | Per-bin completeness and contamination estimates and the retained set |
| Assign lineages | [Plan genome lineage classification with a declared release](../Taxonomic-Profiling/plan-mag-classification.ipynb) | Genome-to-lineage assignments |

```{toctree}
:hidden:

assembly-and-binning
assemble-contigs
map-reads-and-bin-contigs
screen-mag-quality
```

## Select and quantify representatives

[Select a representative catalog](select-mag-representatives.ipynb), retain its membership map, then [quantify sample reads against the catalog](dereplication-and-abundance.md). Keep the catalog version and metric alongside the sample-by-MAG matrix.

```{toctree}
:hidden:

select-mag-representatives
dereplication-and-abundance
```

## Advanced report checks

Use these notebooks after the main quality and abundance path when you need to
inspect cross-report identifiers or import behavior.

[Reconcile annotation and taxonomy results](join-bakta-metrics-with-gtdbtk.ipynb) to check bin IDs and coordinate bounds. Use the [abundance audit](inspect-mag-quality-and-abundance.ipynb) to distinguish reported values from entries added during import.

```{toctree}
:hidden:

join-bakta-metrics-with-gtdbtk
inspect-mag-quality-and-abundance
```
