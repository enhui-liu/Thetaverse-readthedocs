# Start here: tutorial index

ThetaVerse turns metagenomic feature tables into typed, provenance-preserving
analysis objects. This tutorial path starts with bundled synthetic data, so you
can learn the full workflow without installing MetaPhlAn, HUMAnN, GTDB-Tk, or an
external reference database.

Use the core chapters to build a mental model of ThetaVerse. The workflow
tracks below then organize the same material by research task.

## Core concepts

The core chapters build a mental model of ThetaVerse. They are grouped by
purpose rather than by Python module name; use the workflow tracks below to
browse by research task.

| Chapter | You will learn |
| --- | --- |
| [Quickstart: your first ThetaVerse analysis](quickstart.md) | Read counts, measure diversity, test groups, plot, and save. |
| [Data model and objects](objects.md) | Understand `ThetaData`, `MuThetaData`, layers, result slots, and provenance. |
| [Data import and export](io.md) | Control orientation, attach metadata, build from long/wide tables, and round-trip objects. |
| [Diversity and ordination](diversity.md) | Choose alpha and beta metrics and interpret PERMANOVA with its dispersion caveat. |
| [Cohort integration](integrate.md) | Merge cohorts, inspect batch structure, and preserve uncorrected evidence. |
| [Multi-assay projects](project.md) | Connect multiple assays, entities, relations, and evidence in one `MuThetaData`. |
| [End-to-end study](end_to_end.md) | Assemble the complete downstream chain and a multi-tool project. |

## Browse by workflow

Use the workflow tracks when you already know the unit of analysis or the next
stage of your study.

| Track | Use it when | Start with |
| --- | --- | --- |
| [Sample and community analysis](community-analysis.md) | Samples are the unit and you need upstream, preprocessing, diversity, differential abundance, or cohort integration | [Sample and community analysis](community-analysis.md) |
| [Genome-resolved analysis](genome-resolved.md) | Contigs, MAGs, genes, or annotation regions are the unit | [Genome-resolved analysis](genome-resolved.md) |
| [Multi-assay projects](multi-assay.md) | Several assays, entities, relations, or artifacts must stay connected | [Multi-assay projects](multi-assay.md) |
| [Case studies](case-studies.md) | You want a complete worked example on synthetic, published, or archived data | [Case studies](case-studies.md) |

For focused tasks, use the [How-to guides](#how-to-guides) or the
[Task library](task-library.md).

## How-to guides

- [Plotting with category palettes, colour maps, and themes](Plotting/style-theta-ordination-composition-and-heatmaps.ipynb)
- [Harness: managed execution for ThetaVerse](harness.md)

## Reference

- [Task library](task-library.md)

After the core path, use the [Harness: managed execution for ThetaVerse](harness.md) to run the same logic
through the local CLI, Web, or desktop workspace. The
[Task library](task-library.md) keeps the original input-oriented notebooks and
shotgun workflow guides available for reference.

## Before you start

Use Python 3.12. From the `tutorials/` directory inside the ThetaVerse checkout:

```bash
python -m pip install -e "..[plot]" jupyterlab
python -m jupyterlab
```

The core examples need only the base package. Figures use the `plot` extra.
AnnData/MuData exchange additionally needs `..[scverse]`; the tutorial pages
mark optional dependencies where they appear.

## Synthetic fixtures

| Fixture | Contents | Used by |
| --- | --- | --- |
| `data/counts.tsv` | 60 taxonomy-labelled features × 24 samples | Quickstart, objects, I/O, diversity, integrate, end to end |
| `data/samples.tsv` | `group`, `batch`, and `site` for each sample | All count-table chapters |
| `data/amplicon/` | 18 samples, 24 ASVs, group labels, and taxonomy | Diversity and task-library notebooks |
| `data/results/` | Synthetic parsed annotation reports | Project and end-to-end assembly |
| `data/bins/` | Example MAG bins registered as project artifacts | Objects and project chapters |
| `data/public-mag-cazyme/` | Checksummed archived CAZyme tables from one public MAG | Evidence case study |

The count and annotation fixtures are synthetic. The public-MAG CAZyme fixture
is a small archived subset with recorded provenance; it is not a new biological
validation.

## How to use the examples

Code blocks are plain Python and can be pasted into a notebook or script run
from the tutorial root. Paths such as `data/counts.tsv` are relative to that
root. Outputs are written under `output/`, and saved objects use `.tvtdata` or
`.tvmtdata` directories.

The documentation build executes code cells when ThetaVerse is available in the
build environment (and caches outputs in `.jupyter_cache/`), falling back to
pre-executed notebook outputs when `thetaverse` is not installed.
