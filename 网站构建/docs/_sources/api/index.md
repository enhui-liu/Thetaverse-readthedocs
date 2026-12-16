# API reference

<div class="tv-page-hero">
  <span class="tv-kicker">Reference</span>
  <h1>Public API, organised by task</h1>
  <p>
    Find the data contracts, analysis namespaces, figures and optional execution
    interfaces that make up the ThetaVerse package.
  </p>
</div>

Public names are those listed in each namespace's `__all__`. Import the package
lazily with `import thetaverse as tv`; optional dependencies load when their
features are called.

## Data and core

| Module | Role |
| --- | --- |
| {doc}`data` | `ThetaData`, `SparseThetaData`, `MuThetaData`, `Artifact` and aligned mappings |
| {doc}`core` | ThetaSpec stores, measurement contracts, provenance, getters, settings and exceptions |
| {doc}`io` | Feature tables, project discovery, persistence, integrity and interchange |
| {doc}`pp` | Validation, filtering and transformation |
| {doc}`datasets` | Bundled synthetic tables and multi-assay projects |

## Analysis

| Module | Role |
| --- | --- |
| {doc}`diversity` | Alpha/beta diversity, rarefaction and group tests |
| {doc}`ordination` | PCA, PCoA, NMDS, neighbour graphs and clustering |
| {doc}`differential` | Abundance screens, ANCOM/ANCOM-BC and paired tests |
| {doc}`taxonomy` | Taxonomic profiles, ranks and composition summaries |
| {doc}`arg` | ARG readers and harmonisation; VFDB is an extension reader |
| {doc}`plasmid` | Plasmid and mobile-element analysis |
| {doc}`strain` | Extension: inStrain and StrainScan analysis |
| {doc}`enzyme` | Functional, CAZyme, KEGG and HUMAnN annotation |
| {doc}`catalogue` | Genome catalogues, GCMeta import and annotation evidence; BGC aliases are extensions |
| {doc}`mag` | MAG quality, ANI, coverage and genome annotation |
| {doc}`phylogeny` | Trees, iTOL export, Faith's PD and UniFrac |
| {doc}`network` | Co-occurrence networks, Zi-Pi modules and clustering |
| {doc}`longitudinal` | Extension: repeated-measures and time-varying models |
| {doc}`ml` | Extension: classifiers, cross-cohort validation and feature importance |
| {doc}`integrate` | Multi-assay persistence, association and relational projects |

## Figures and execution

| Module | Role |
| --- | --- |
| {doc}`pl` | Static figures, interactive backends and replayable `PlotSpec` objects |
| {doc}`external` | External executable and Python-package adapters |
| {doc}`workflows` | Resumable workflow recipes and manifests |
| {doc}`capabilities` | Machine-readable capability inventory and dry-run planning; no autonomous agent |

## Focused aliases and extensions

These namespaces are public but share their canonical task reference. BGC and VF
aliases are extension readers outside the dev MAG-first path. Their existence
does not by itself establish L3 or L4 validation; see {doc}`../usage/evidence`.

| Namespace | Canonical reference or guide |
| --- | --- |
| `taxon` | {doc}`taxonomy` |
| `function` | {doc}`enzyme` |
| `cazyme`, `mge`, `bgc`, `defense`, `metadata` | {doc}`catalogue` |
| `vf` | {doc}`arg` |
| `stats` | {doc}`differential` |
| `plotting` | {doc}`pl` |
| `workflow` | {doc}`workflows` |

## Reading this reference

The reference is organised by role. Core objects and generic I/O come first,
followed by analysis tasks, figures and optional execution. Focused aliases share
the reference of their canonical task namespace. The preferred task-page
structure opens with usage, a minimal example, inputs and outputs, and limits;
{doc}`diversity`, {doc}`taxonomy`, {doc}`mag` and {doc}`datasets` are the
reference examples for the migration. Task pages link to the
[tutorial hub](../tutorials/index.md), [how-to guides](../usage/index.md) and
[troubleshooting](../troubleshooting/index.md).

<div class="tv-evidence">

ThetaVerse `dev` is preliminary and package metadata remains `0.4.0`
(unreleased). Public package-index and documentation-site entry points are not active yet. The
current tutorial is a synthetic MAG report-to-bundle path, not L4. Strain,
longitudinal, ML, GPU, agent, BGC and VF interfaces are extensions outside that
dev MAG-first path; their existing APIs are retained. Agent support is
machine-readable discovery and planning, not an autonomous agent. GPU is an
optional extension with no target-hardware performance claim.

</div>

```{toctree}
:hidden:
:maxdepth: 1

data
io
pp
diversity
ordination
differential
pl
datasets
taxonomy
arg
plasmid
strain
enzyme
catalogue
mag
phylogeny
network
longitudinal
ml
integrate
core
```

```{toctree}
:hidden:
:maxdepth: 1

external
workflows
capabilities
```
