# ADR 0119: Chunked independent differential-abundance tests

## Context

The independent two-group and Kruskal--Wallis differential-abundance methods
are feature-wise and therefore should scale with the same feature-axis
primitive as prevalence and ThetaVerse-native ranking. The prior implementation
converted a dense assay to one full NumPy table before testing, while sparse
inputs still held a complete CSR matrix even when only one feature was being
processed.

## Decision

Add `chunk_size` to `differential.differential_abundance` for the independent
`wilcoxon`, `ttest`, `welch` and `kruskal` methods. Feature blocks are validated
and tested in original order; group-wide rows are then concatenated before the
existing Benjamini--Hochberg correction and stable sorting. Native CSR blocks
remain sparse and dense blocks are converted only for their selected feature
interval. The requested size is retained in in-place provenance.

CLR methods and fitted count/design models reject `chunk_size` explicitly: CLR
needs a row-wise transform over the complete composition, and the current
model contracts deliberately keep their design and response validation as a
whole-table boundary. `chunk_size=None` remains the historical path for every
method.

## Consequences

Wide independent DA screens can now share one explicit memory budget with
feature QC and group ranking, without changing effect sizes, prevalence fields,
feature ordering or FDR semantics. Regression tests cover dense/CSR parity,
Kruskal--Wallis, invalid sizes and a sparse guard against `get_matrix()`.

The rejected alternative was to correct p-values independently per block or to
silently chunk every method. Per-block correction is statistically different,
while silent support for CLR/model methods would obscure their incompatible
axis contracts and could produce misleading results.
