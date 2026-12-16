# Task library

The task library preserves the original input-oriented notebooks and shotgun
workflow guides. Use it after the seven-step learning path, or when you already
know the unit in your source table.

The core chapters use bundled synthetic fixtures. The task library also includes
published-cohort examples and archived public-MAG evidence; each page states the
scope and limitations of its data.

## ThetaData and input preparation

| Tutorial | Focus |
| --- | --- |
| [Quickstart: From a count table to a community plot](ThetaData/counts-to-community-overview.ipynb) | Read counts, compare groups, and save a ThetaData analysis |
| [ThetaData: Measurement units, layers, and provenance](ThetaData/measurement-layers-and-provenance.ipynb) | Track sample axis, active matrix, units, and history |
| [Import abundance tables and sample metadata](ThetaData/import-abundance-and-metadata.ipynb) | Verify orientation and sample alignment |
| [Count-table quality control and transformations](ThetaData/filter-and-transform-counts.ipynb) | Review depth and prevalence, then compare transformations |

## MuThetaData projects and interoperability

| Tutorial | Focus |
| --- | --- |
| [Trace gene–contig–MAG relations in MuThetaData](MuThetaData/inspect-gene-contig-mag-evidence.ipynb) | Follow explicit relations back to evidence |
| [Trace CAZyme evidence in a public activated-sludge MAG](MuThetaData/trace-cazyme-evidence-in-a-public-mag.ipynb) | Match archived hits to genes and contigs |
| [Round-trip ThetaVerse data through AnnData and MuData](MuThetaData/exchange-anndata-and-mudata.ipynb) | Verify order, values, and saved layers |

## Community statistics

| Tutorial | Focus |
| --- | --- |
| [Community composition and diversity from ASV counts](Community-Statistics/profile-community-from-asv-counts.ipynb) | Align ASV counts, metadata, and taxonomy |
| [Measure within-sample diversity and between-sample distances](Community-Statistics/measure-sample-and-community-diversity.ipynb) | Compare richness, Shannon diversity, and distances |
| [Community ordination with Bray–Curtis PCoA and CLR–PCA](Community-Statistics/compare-bray-curtis-pcoa-and-clr-pca.ipynb) | Compare ordinations from different representations |
| [Differential abundance and phylum-level enrichment](Community-Statistics/test-feature-abundance-and-phylum-enrichment.ipynb) | Screen features and compare aggregation levels |
| [Compare genus-level differential abundance methods](Community-Statistics/compare-genus-differential-abundance-tests.ipynb) | Compare Wilcoxon, CLR–Welch, and ANCOM calls |
| [Case study: The Zeller 2014 colorectal cancer cohort](Community-Statistics/zeller-2014-colorectal-cancer.ipynb) | Reanalyse published stool metagenome profiles |

## Shotgun metagenomics

| Guide | Focus |
| --- | --- |
| [Shotgun metagenomics](Metagenome-Workflows/index.md) | Entry points for reads, profiles, MAGs, and annotations |
| [Plan primary shotgun analysis from paired reads](Metagenome-Workflows/primary-analysis-from-paired-reads.md) | Review reference A/B plans and execution setup |
| [Check paired FASTQ files before planning an assembly](Metagenome-Workflows/Read-Preparation/validate-paired-fastq-manifest.ipynb) | Validate read pairs before upstream execution |
| [Inspect species-level MetaPhlAn profiles](Metagenome-Workflows/Taxonomic-Profiling/inspect-metaphlan-species-profiles.ipynb) | Inspect sample-level species percentages |
| [Read HUMAnN pathway abundance and coverage separately](Metagenome-Workflows/Functional-Profiling/inspect-humann-pathway-tables.ipynb) | Keep abundance and coverage separate |
| [Audit MAG identities and measurements in CoverM reports](Metagenome-Workflows/Assembly-and-MAGs/inspect-mag-quality-and-abundance.ipynb) | Review genome quality and sample abundance |

The A/B reference workflows remain planning definitions. Building or running
individual steps does not establish full public-data validation.

## Analysis extensions

| Tutorial | Focus |
| --- | --- |
| [Longitudinal trajectories and time effects](Analysis-Extensions/model-repeated-visits-and-time-effects.ipynb) | Choose a model for longitudinal structure |
| [Co-occurrence networks from CLR correlations](Analysis-Extensions/screen-cooccurrence-with-clr-correlations.ipynb) | Screen feature associations on transformed data |
| [Random forest classification with cross-validation](Analysis-Extensions/validate-random-forest-classification.ipynb) | Evaluate a classifier with an explicit split design |
| [Leave-one-cohort-out validation for colorectal cancer](Analysis-Extensions/validate-crc-classification-across-cohorts.ipynb) | Test transfer across cohorts |

## Plotting

| Tutorial | Focus |
| --- | --- |
| [Plotting with category palettes, colour maps, and themes](Plotting/style-theta-ordination-composition-and-heatmaps.ipynb) | Apply consistent themes to stored results |

## Fixtures

| Path | Contents |
| --- | --- |
| `data/counts.tsv` and `data/samples.tsv` | Synthetic 24-sample, 60-feature count fixture |
| `data/amplicon/` | Synthetic ASV counts, metadata, and taxonomy |
| `data/results/` | Synthetic parsed annotation reports |
| `data/bins/` | Example MAG bins |
| `data/public-mag-cazyme/` | Checksummed archived CAZyme tables from one public MAG |

The count and annotation fixtures are synthetic. The public-MAG CAZyme fixture
is a small archived subset with recorded provenance, not a new biological
validation.
