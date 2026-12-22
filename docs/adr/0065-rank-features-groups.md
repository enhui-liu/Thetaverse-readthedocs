# ADR 0065: ThetaVerse-native per-group feature ranking

* Status: accepted
* Date: 2026-08-30

## Context

Metagenomic users commonly need one ranked feature list for every phenotype
level. `differential.differential_abundance` deliberately answers a different question:
one prespecified two-group contrast or one omnibus test. Without a separate
operation, callers had to write loops that lost consistent FDR handling,
provenance and sparse execution.

## Decision

Add `ml.rank_features_groups` and the `statistics.rank_features_groups` Action.
The operation produces a tidy `uns["rank_features_groups"]` table with one row
per selected group and feature. Each group is compared with all non-group
samples (`reference="rest"`) or one explicit reference level. The default
two-sided Mann-Whitney rank-sum test reports a null-standardised signed score;
Student and Welch t-tests are explicit alternatives. Benjamini-Hochberg
q-values are corrected independently within each group, and optional
`n_top_features` trims rows only after correction. Positive scores, fold
changes and Cohen's *d* mean enrichment in the selected group.

The implementation reads CSR feature columns one at a time and rejects
non-finite values, unknown levels, undersized groups and invalid limits. It is
not presented as a replacement for compositional or count-aware differential
abundance models.

## Consequences

* ThetaVerse-native exploratory ranking is available without requiring an optional single-cell stack.
* Results are directly consumable by existing volcano/table visualisers and
  survive the AnnData bridge as a serialisable DataFrame.
* Per-group correction makes q-values stable when callers request a subset of
  groups, but users must not interpret them as a single family-wise correction
  across all groups.
