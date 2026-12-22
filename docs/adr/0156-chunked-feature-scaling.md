# ADR 0156: Feature-window standardisation

* Status: accepted
* Date: 2026-09-01

## Context

Feature standardisation is the usual ThetaVerse/PCA preparation step, but
`pp.scale_features` previously read the complete selected table before
computing per-feature moments. That is an avoidable peak for wide backed
tables. Native CSR input already had a sparse-safe non-centred path, while
centering necessarily turns implicit zeros into explicit values.

## Decision

Add an optional positive feature-axis `chunk_size`. Dense and backed tables
compute each feature block's mean and population standard deviation and write
the transformed block into the labelled result. Native CSR tables use the same
iterator: with `center=False`, scaling is applied column-wise and assembled as
CSR; with `center=True`, each block is explicitly densified because centering
changes implicit zeros. Preserve zero-variance handling, raw layers, copy
semantics and provenance; `None` retains the historical path.

## Consequences

* Intermediate dense working memory is bounded by the selected feature window.
* Non-centred sparse scaling does not call the explicit dense accessor.
* Centered sparse scaling remains an explicit dense computation boundary; the
  returned assay is still subject to the existing materialisation contract.
* Feature moments are computed from the same values and population (`ddof=0`)
  convention as the historical dense implementation.
