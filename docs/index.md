# ThetaVerse Documentation

## A unified and provenance-aware Python framework for multi-layer metagenomic analysis

```{figure} _static/thetaverse-framework.png
:alt: ThetaVerse framework for downstream microbial analysis

ThetaVerse framework for downstream microbial analysis. Readers import taxonomic
profiles, functional annotations and genome-resolved outputs from upstream tools.
`ThetaData` represents a sample-by-feature assay, `MuThetaData` organizes aligned
assays, project tables and file artifacts. Composable preprocessing and analysis
functions act on both, and visualization, interchange and persistence return the
results for reuse. The small plots are schematic output examples, not
experimental results or performance claims.
```

ThetaVerse starts after the upstream tools have run. Profilers, annotators and
genome-recovery pipelines each write a table. ThetaVerse reads each table into an
assay with declared sample and feature axes, a measurement type and a unit, keeps
several assays aligned in one project, and carries entities, relations, evidence
and provenance through preprocessing, analysis, figures and export. The research
contribution is the metagenomics-native data and analysis framework, rather than
tool count.

**Development status.** The current line is the `dev` preliminary development
line. Package metadata remains `0.4.0` until the owner authorizes a release tag,
and public source-repository, documentation-site and package-index entry points
have not yet been activated for anonymous use. Tutorials run on synthetic
teaching records, archived projections or explicitly attributed published-cohort
data. Real-tool equivalence, benchmark evaluation, external usability and the
wastewater main case remain open. Every tutorial page states the limits of what
its output shows.

Cite ThetaVerse together with the upstream tools used in each analysis. The
citation metadata is kept in `CITATION.cff` in the source repository.

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} Installation guide
:link: install
:link-type: doc

Create an isolated environment from the checkout, choose the extras a tutorial
needs and verify the import.
:::

:::{grid-item-card} Tutorials
:link: tutorials/index
:link-type: doc

Executed notebooks from the count-table quickstart to MAG reports, shotgun
workflows, models and figures.
:::

:::{grid-item-card} API reference
:link: api/index
:link-type: doc

Every public namespace with its generated function and class pages.
:::

:::{grid-item-card} Feature coverage
:link: usage/capability-matrix
:link-type: doc

The native capability inventory, reader coverage, validation status and
benchmarks.
:::

:::{grid-item-card} Example dataset
:link: example-dataset
:link-type: doc

The synthetic tables, tool-output fixtures and attributed published cohorts the
tutorials run on.
:::

:::{grid-item-card} Developer guide
:link: developer/index
:link-type: doc

Framework plan, audits, evidence protocols, release records and handoff
conventions.
:::

::::

```{toctree}
:hidden:
:titlesonly:

Installation guide <install>
Example dataset <example-dataset>
Feature coverage <usage/capability-matrix>
tutorials/index
api/index
Release notes <changelog/index>
Developer guide <developer/index>
community/index
GitHub <https://github.com/PKU-EMBL/ThetaVerse>
```
