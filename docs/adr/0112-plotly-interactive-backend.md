# 0112 — Optional Plotly interactive backend

## Context

The `interactive` optional dependency extra already declared Plotly and
Kaleido, but `PlotSpec.render(backend="plotly")` had no implementation. A
caller could install the extra successfully and still receive a backend error,
while silently converting every matplotlib section would make saved specs
misleading and would hide unsupported scientific result contracts.

## Decision

Add `thetaverse.pl.interactive` as a lazy Plotly renderer selected explicitly
by `PlotSpec.render(..., backend="plotly")` or `thetaverse plot --backend
plotly`. The first supported set is the high-value ecology/evidence surface:
alpha diversity, alpha/beta group significance, ordination, composition,
functional profiles, classifier calibration and permutation importance,
enrichment, feature scores, QC, volcano, abundance bars and distance heatmaps.
Renderers reuse the same `ThetaData` slots and
validation rules as the matplotlib sections, and never recompute statistical
results.

`write_figure` supports self-contained HTML and JSON directly. PNG, PDF, SVG
and WebP are delegated to Kaleido and therefore remain optional. Plotly is
imported only inside a requested render, and a requested but unsupported plot
kind raises a `ValidationError` naming the supported boundary; there is no
silent fallback to matplotlib.

## Consequences

Notebook and report authors can attach an offline interactive review figure
without changing their analysis pipeline, and the CLI can produce the same
artifact from a saved `PlotSpec` contract. The core package and matplotlib path
retain their existing import and compatibility behaviour. The first release
deliberately leaves specialised genome sections on matplotlib until each has an
independently validated interactive renderer; classifier calibration and
permutation-importance now have independent Plotly renderers. Adding a kind
requires tests, docs and a real smoke artifact.
