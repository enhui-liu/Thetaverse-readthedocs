# Project overview

ThetaVerse is a Python framework that organizes metagenomic measurements,
annotations, and their relations into data objects with declared observation
types, units, and provenance.

The tutorial collection follows the analysis workflow from input tables through
preprocessing, community or genome-resolved analysis, cohort integration, and
project assembly, with saved objects and evidence preserved throughout.

```{image} _static/thetaverse-framework.png
:alt: ThetaVerse framework workflow
:width: 100%
```

## Browse tutorials

| Section | Use it for |
| --- | --- |
| [Start here](tasks-and-examples.md) | Core ThetaVerse concepts and the first analysis |
| [Sample and community analysis](community-analysis.md) | Sample profiles, preprocessing, diversity, differential abundance, and cohort integration |
| [Genome-resolved analysis](genome-resolved.md) | Reads, assembly, MAGs, taxonomy, functional annotation, and sequence evidence |
| [Multi-assay projects](multi-assay.md) | Assays, entities, relations, interoperability, and project-level evidence |
| [Case studies](case-studies.md) | Complete synthetic, published-cohort, and archived-MAG examples |
| [How-to guides](tasks-and-examples.md#how-to-guides) | Plotting and Harness execution |
| [Task library](task-library.md) | Input-oriented notebooks and shotgun workflow guides |

```{toctree}
:maxdepth: 1
:hidden:

tasks-and-examples
quickstart
objects
io
diversity
integrate
project
end_to_end
community-analysis
ThetaData/index
Community-Statistics/index
Analysis-Extensions/index
genome-resolved
Metagenome-Workflows/index
multi-assay
MuThetaData/index
case-studies
Plotting/style-theta-ordination-composition-and-heatmaps
harness
task-library
```
