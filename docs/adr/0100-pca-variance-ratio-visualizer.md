# ADR 0100: Persisted ordination variance gets a first-class visualizer

* Date: 2026-08-31
* Status: Accepted

## Context

`ordination.pca` and `ordination.pcoa` already persist per-axis variance in
`uns["<key>_variance"]`. Users still had to inspect that series manually when
choosing the number of axes, which made dimensionality decisions hard to
review in notebooks and reports.

## Decision

Add `pl.pca_variance_ratio` (implementation
`plot_pca_variance_ratio`) and register it as the
`visualization.pca_variance_ratio` Action. The renderer reads only the stored
variance series, validates finite values in `[0, 1]`, and draws individual
component bars together with a cumulative-variance line. `n_pcs` is an
explicit leading-component limit; zero-valued components remain visible.

The same PlotSpec and CLI kind are available for custom ordination keys, and
HTML reports embed the section whenever an ordination carries variance
metadata. Gallery evidence includes the component table so a reader can
reproduce the dimensionality decision without relying on colour or pixels.

## Consequences

- PCA/PCoA dimensionality choices become an auditable, publication-ready
  section alongside the ordination scatter.
- No second decomposition is performed during plotting, preventing silent
  mismatch between the displayed variance and the coordinates in `obsm`.
- The plot is intentionally not an automatic elbow-point selector; selecting
  a cutoff remains a scientific decision that should be recorded by the caller.
