# API reference

Public names are those listed in each namespace's `__all__`. Import the package
lazily with `import thetaverse as tv`; optional dependencies load when their
features are called.

ThetaVerse `dev` is preliminary and package metadata remains `0.4.0`
(unreleased). Public package-index and documentation-site entry points are not active yet. The
current tutorial is a synthetic MAG report-to-bundle path, not L4. Strain,
longitudinal, ML, GPU, agent, BGC and VF interfaces are extensions outside that
dev MAG-first path; their existing APIs are retained. Agent support is
machine-readable discovery and planning, not an autonomous agent. GPU is an
optional extension with no target-hardware performance claim.

The reference is organised by role. Core objects and generic I/O come first,
followed by analysis tasks, figures and optional execution. Focused aliases share
the reference of their canonical task namespace. Each module page in the sidebar
opens onto its generated function and class pages. The preferred task-page
structure opens with usage, a minimal example, inputs and outputs, and limits;
{doc}`diversity`, {doc}`taxonomy`, {doc}`mag` and {doc}`datasets` are the
reference examples for the migration. Task pages link to the
[tutorials](../tutorials/index.md), the [guides](../tutorials/data-objects/index.md) and
[troubleshooting](../troubleshooting/index.ipynb).

## Data and core contracts

| Module | Role |
| --- | --- |
| {doc}`data` | `ThetaData`, `SparseThetaData`, `MuThetaData`, `Artifact` and aligned mappings |
| {doc}`core` | ThetaSpec stores, measurement contracts, provenance, getters, settings and exceptions |
| {doc}`io` | Feature tables, project discovery, persistence, integrity and interchange |
| {doc}`pp` | Validation, filtering and transformation |
| {doc}`datasets` | Bundled synthetic tables and multi-assay projects |

## Analysis tasks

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

## Figures

| Module | Role |
| --- | --- |
| {doc}`pl` | Static figures, interactive backends and replayable `PlotSpec` objects |

## Optional execution and discovery

| Module | Role |
| --- | --- |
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

```{toctree}
:hidden:

thetaverse.data <data>
thetaverse.core <core>
thetaverse.io <io>
thetaverse.pp <pp>
thetaverse.datasets <datasets>
thetaverse.diversity <diversity>
thetaverse.ordination <ordination>
thetaverse.differential <differential>
thetaverse.taxonomy <taxonomy>
thetaverse.arg <arg>
thetaverse.plasmid <plasmid>
thetaverse.strain <strain>
thetaverse.enzyme <enzyme>
thetaverse.catalogue <catalogue>
thetaverse.mag <mag>
thetaverse.phylogeny <phylogeny>
thetaverse.network <network>
thetaverse.longitudinal <longitudinal>
thetaverse.ml <ml>
thetaverse.integrate <integrate>
thetaverse.pl <pl>
thetaverse.external <external>
thetaverse.workflows <workflows>
thetaverse.capabilities <capabilities>
```
