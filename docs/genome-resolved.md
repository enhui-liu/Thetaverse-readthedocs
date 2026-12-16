# Genome-resolved analysis

Use this track when the identity of a contig, MAG, gene, or annotation region
matters. The goal is not only to count features, but to preserve how those
features are connected to assembled sequence evidence.

## Read preparation

- [Check paired FASTQ files before planning an assembly](Metagenome-Workflows/Read-Preparation/validate-paired-fastq-manifest.ipynb)
- [Review read quality and host filtering](Metagenome-Workflows/Read-Preparation/review-read-quality.md)
- [Audit resources for ThetaVerse reference profiles A and B](Metagenome-Workflows/Read-Preparation/check-reference-workflow-resources.ipynb)

## Assembly, binning, and MAG quality

- [Assembly and metagenome-assembled genomes](Metagenome-Workflows/Assembly-and-MAGs/index.md)
- [Assemble contigs from prepared reads](Metagenome-Workflows/Assembly-and-MAGs/assemble-contigs.md)
- [Map reads to contigs and recover bins](Metagenome-Workflows/Assembly-and-MAGs/map-reads-and-bin-contigs.md)
- [Screen the recovered MAGs](Metagenome-Workflows/Assembly-and-MAGs/screen-mag-quality.md)
- [Audit MAG identities and measurements in CoverM reports](Metagenome-Workflows/Assembly-and-MAGs/inspect-mag-quality-and-abundance.ipynb)

### CoverM audit example

The bundled synthetic reports contain three MAGs. The quality table lists all
three, while the CoverM report contains only MAG1 and MAG2.

| Genome | Completeness | Contamination | Quality tier | In CoverM report |
| --- | ---: | ---: | --- | --- |
| MAG1 | 95.0 | 1.0 | high-screen | yes |
| MAG2 | 90.0 | 2.0 | high-screen | yes |
| MAG3 | 40.0 | 12.0 | low-screen | no |

```{image} _static/examples/coverm-row-support.png
:alt: Source-row support before and after importing TPM-only CoverM data
:width: 100%
```

The figure distinguishes a reported zero from an omitted sample–genome pair.
That distinction must survive import and summarization.

## Taxonomic and functional profiling

- [Shotgun metagenomics](Metagenome-Workflows/index.md)
- [Estimate species profiles from prepared reads](Metagenome-Workflows/Taxonomic-Profiling/plan-species-profiling.md)
- [Inspect species-level MetaPhlAn profiles](Metagenome-Workflows/Taxonomic-Profiling/inspect-metaphlan-species-profiles.ipynb)
- [Read HUMAnN pathway abundance and coverage separately](Metagenome-Workflows/Functional-Profiling/inspect-humann-pathway-tables.ipynb)
- [Reconcile species and pathway reports by sample](Metagenome-Workflows/Functional-Profiling/audit-profile-sample-alignment.ipynb)

Keep sample-level profiles separate from MAG-level annotations. They have
different observation entities and support different statistical questions.

## Specialized annotation tracks

- [Carbohydrate-active enzymes](Metagenome-Workflows/CAZymes/index.md)
- [Biosynthetic gene clusters](Metagenome-Workflows/Biosynthetic-Gene-Clusters/index.md)
- [Mobile genetic elements](Metagenome-Workflows/Mobile-Genetic-Elements/index.md)
- [Antimicrobial resistance annotation reports](Metagenome-Workflows/Antimicrobial-Resistance/index.md)

These tracks distinguish reported hits, distinct loci, regions, and sample- or
MAG-level measurements. Do not collapse those quantities without stating the
aggregation rule.

## Evidence and project context

- [Multi-assay projects](project.md)
- [Trace gene–contig–MAG relations in MuThetaData](MuThetaData/inspect-gene-contig-mag-evidence.ipynb)
- [Trace CAZyme evidence in a public activated-sludge MAG](MuThetaData/trace-cazyme-evidence-in-a-public-mag.ipynb)

The A/B reference workflows remain planning definitions. Running individual
steps does not establish full public-data validation.

## Next track

Continue to [Multi-assay projects](multi-assay.md) when several assays or
annotation layers need to be analyzed together.
