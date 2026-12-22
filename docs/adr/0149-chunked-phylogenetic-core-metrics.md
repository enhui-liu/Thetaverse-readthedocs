# ADR 0149: Observation chunking for phylogenetic core metrics

* Status: accepted
* Date: 2026-09-01

## Context

The tree-aware core-metrics composite already shared one rarefied layer across
Faith's PD, weighted UniFrac, unweighted UniFrac and PCoA. Its preparation
stages nevertheless ignored the observation-window contract implemented by
`pp.rarefy` and `diversity.alpha_diversity`, so backed or large cohorts reverted to a
whole-table preparation path at the artifact-style workflow boundary.

## Decision

`phylogeny.core_metrics_phylogenetic` accepts a positive observation-axis `chunk_size`
and forwards it to `pp.rarefy` and `diversity.alpha_diversity`. The value is validated
before execution and retained in the tree-aware manifest and provenance. Faith's
PD and UniFrac remain explicit tree-aware stages; this decision does not
pretend they have a generic lazy or feature-block backend. The
`diversity.core_metrics_phylogenetic` Action discovers the same parameter.

## Consequences

* Dense, mmap-backed and CSR assays can bound the rarefaction/alpha preparation
  window in the tree-aware first-pass workflow while preserving one exact
  rarefied layer and all tree-derived evidence.
* Tree distances and PCoA still have their established costs, including the
  unavoidable sample-distance result; callers can inspect the manifest before
  comparing runs.
* The historical default remains unchanged when `chunk_size=None`, and a
  future fully lazy tree backend must be designed and verified separately.
