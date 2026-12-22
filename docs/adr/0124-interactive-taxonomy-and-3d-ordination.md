# ADR 0124: Backend-parity taxonomy and 3D ordination

* Date: 2026-09-01
* Status: Accepted

## Context

The first taxonomy-aware barplot was matplotlib-only, so replaying its
`PlotSpec` with Plotly failed even though the taxonomic selection itself was
backend independent. Ordination similarly exposed only two axes, leaving the
third PCoA/PCA component unavailable to the rotatable view commonly used in
microbiome exploration tools such as Emperor.

## Decision

Use one taxonomy-collapse helper for both matplotlib and Plotly, including the
explicit rank/lineage, `Unclassified`, Top-N, `Other`, normalization and group
mean rules. Extend the existing `ordination` contract—not a second action—to
accept exactly two or three distinct zero-based component indices. Three axes
produce a true 3D scatter in both backends. Categorical centroids and
covariance envelopes generalize to 3D ellipsoids; confidence radii use the
dimension-appropriate chi-square quantile and remain descriptive rather than
inferential.

The plot CLI accepts the same selection as `--components 0,1,2`, while the
default remains the historical two-dimensional `(0, 1)` view.

## Consequences

- A saved taxonomy `PlotSpec` now selects exactly the same collapsed taxa in
  static figures and self-contained interactive HTML.
- PCoA/PCA/UMAP/spectral coordinates with three stored components can be
  rotated and inspected without recomputation or a backend-specific API.
- Three-dimensional covariance envelopes require at least four finite,
  non-coplanar samples per categorical group; invalid and duplicate component
  selections fail explicitly.
- A 3D projection is still descriptive geometry. PERMANOVA, PERMDISP and
  variance labels remain separate evidence, and no causal or significance
  claim is inferred from visual separation.
