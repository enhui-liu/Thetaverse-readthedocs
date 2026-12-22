# Shotgun metagenomics

Use the workflow chapters to move from paired reads to sample profiles or genome-resolved results. With existing reports, choose a topic by the unit you intend to compare, such as a sample, a genome, a gene or a region.

## Primary analysis from paired FASTQ

Check the [paired-read manifest](Read-Preparation/validate-paired-fastq-manifest.ipynb) and [review read quality and host filtering](Read-Preparation/review-read-quality.ipynb). Use [reference A](primary-analysis-from-paired-reads.ipynb#read-based-reference-a) for sample profiles or [reference B](primary-analysis-from-paired-reads.ipynb#assembly-based-reference-b) for genome recovery and linked annotations. The guide covers plan review and local execution. Full A/B public-data validation remains outstanding.

```{toctree}
:hidden:
:maxdepth: 4

Read-Preparation/index
primary-analysis-from-paired-reads
```

## Contigs, bins and MAG catalogs

The [genome recovery guide](Assembly-and-MAGs/index.md) follows the files between [assembly](Assembly-and-MAGs/assemble-contigs.ipynb), [mapping and binning](Assembly-and-MAGs/map-reads-and-bin-contigs.ipynb) and [MAG quality screening](Assembly-and-MAGs/screen-mag-quality.ipynb). Once you have a screened set, [select representatives](Assembly-and-MAGs/select-mag-representatives.ipynb) and [quantify them across samples](Assembly-and-MAGs/dereplication-and-abundance.md).

```{toctree}
:hidden:
:maxdepth: 4

Assembly-and-MAGs/index
```

## Species profiles and MAG taxonomy

For a sample-by-species profile, [plan species profiling](Taxonomic-Profiling/plan-species-profiling.ipynb) or [inspect existing species percentages](Taxonomic-Profiling/inspect-metaphlan-species-profiles.ipynb). For lineage assignments indexed by genome, [plan or interpret genome lineage classification](Taxonomic-Profiling/plan-mag-classification.ipynb).

```{toctree}
:hidden:
:maxdepth: 4

Profile reads or classify MAGs <Taxonomic-Profiling/index>
```

## Pathways and gene function

[Compare pathway abundance and coverage](Functional-Profiling/inspect-humann-pathway-tables.ipynb) or [check sample alignment across pathway and species reports](Functional-Profiling/audit-profile-sample-alignment.ipynb). To annotate assembled sequences, [plan gene prediction and functional annotation](Functional-Profiling/annotate-assembled-genes.ipynb) and keep the coordinates with the annotation records.

```{toctree}
:hidden:
:maxdepth: 4

Functional-Profiling/index
```

## Carbohydrate-active enzymes

[Import family summaries](Functional-Profiling/import-dbcan-and-eggnog-summaries.ipynb) for reported counts, or [trace domain hits to genes in an archived public-source assembly](../MuThetaData/trace-cazyme-evidence-in-a-public-mag.ipynb).

```{toctree}
:hidden:
:maxdepth: 4

Family summaries and domain evidence <CAZymes/index>
```

## Biosynthetic gene clusters

Use the [BGC guide](Biosynthetic-Gene-Clusters/index.md) to choose the reader for an existing predicted-region report. [Count predicted regions and their product labels](Biosynthetic-Gene-Clusters/count-bgc-regions-and-product-labels.ipynb) on a synthetic example with multiple labels per region.

```{toctree}
:hidden:
:maxdepth: 4

Read reports and count regions <Biosynthetic-Gene-Clusters/index>
```

## Mobile genetic elements

Find the [entry point for an existing element report](Mobile-Genetic-Elements/index.md), including plasmid-marker, plasmid or viral prediction, and integron results. [Check gene–element overlap](Mobile-Genetic-Elements/check-gene-element-interval-overlap.ipynb) on synthetic coordinates scoped by assembly and contig.

```{toctree}
:hidden:
:maxdepth: 4

Import reports and compare intervals <Mobile-Genetic-Elements/index>
```

## Antimicrobial resistance reports

Use the [AMR report guide](Antimicrobial-Resistance/index.md) to distinguish predicted hits, distinct loci and sample-level measurements. The [MuThetaData relation example](../MuThetaData/inspect-gene-contig-mag-evidence.ipynb) shows how to inspect genome context for an imported annotation.

```{toctree}
:hidden:
:maxdepth: 4

Antimicrobial-Resistance/index
```

[All ThetaVerse tutorials](../index.md)
