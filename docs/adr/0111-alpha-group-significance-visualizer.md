# ADR 0111: Explicit alpha-group-significance visualizer

## Context

`diversity.alpha_group_significance` stores a global test and optional pairwise
comparisons, but `pl.plot_alpha_diversity` only added a global p-value to a
distribution plot. That made pairwise correction and effect direction hard to
review, and the global eta-squared effect is not on the same scale as the
pairwise rank-biserial or mean-difference effect.

## Decision

Add `pl.plot_alpha_group_significance` and the short alias
`pl.alpha_group_significance`. The function reads the persisted tidy table,
orders and limits pairwise rows explicitly, and draws signed effect stems with
q-value labels. Global results use square markers; pairwise results use circles
for q-values below `alpha` and diamonds otherwise. If global and pairwise rows
use different estimands, the effect name is retained in each row label and the
x-axis states that the scales are row-specific. The function is exposed via
PlotSpec, `thetaverse plot`, the `visualization.alpha_group_significance`
Action and the evidence-backed Gallery.

## Consequences

external artifact-style alpha-group evidence is reviewable from notebooks, saved plans,
CLI output and accessible SVG/TSV alternatives without recomputing the metric.
The existing alpha result schema and statistical methods remain unchanged; the
built-in visualizer inventory and compatibility manifest gain one entry.
Confidence intervals, distribution-aware effect panels and interactive
backends remain future work.
