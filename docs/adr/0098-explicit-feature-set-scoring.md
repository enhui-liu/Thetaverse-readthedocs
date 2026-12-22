# ADR 0098: Explicit feature-set scoring for functional and marker modules

## Context

Scverse workflows commonly turn a curated gene set into a sample-level score.
Metagenomic users need the same operation for taxa, KOs, pathways and marker
modules, but abundance scale and feature membership affect interpretation. A
helper that silently samples controls or silently drops IDs can make a score
look reproducible while changing its biological meaning.

## Decision

Add `ml.score_features` with a versioned result contract:

- `feature_sets` is a named mapping of target IDs; names and memberships are
  validated and retained;
- `control_sets` is optional but, when supplied, is explicit per target set;
  the score is `mean(target) - mean(control)` and target/control overlap is
  rejected;
- `relative_abundance`, `log1p` and untransformed values are separate,
  declared normalization choices, with non-negative and positive-library-size
  gates where required;
- missing IDs fail by default; `missing="drop"` records each omission and still
  requires at least one retained feature per set;
- dense and native CSR assays use the same means without densifying the whole
  sparse matrix;
- in-place results are stored as a sample-indexed `uns` table, convenient `obs`
  columns and a JSON-safe metadata contract, with provenance.

## Consequences

Taxonomic, functional and marker signatures can be plotted and modelled through
the normal ThetaVerse sample axis while their exact membership and control
policy remain auditable. The operation is descriptive: it is not a differential
test, gene-set enrichment p-value, pathway reconstruction or a claim of
the ThetaVerse's internal control-bin algorithm. Users who need those estimands should
choose an explicit method and document its reference universe.

## Rejected

Implicit random controls, silent absent-feature removal and a hidden global
standardization step were rejected because they undermine cross-study replay and
make sparse/dense parity difficult to verify.
