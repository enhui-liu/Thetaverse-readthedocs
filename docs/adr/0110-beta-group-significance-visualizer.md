# ADR 0110: Accessible beta-group-significance visualizer

## Context

`diversity.beta_group_significance` already stores one tidy table containing the
global test and optional pairwise comparisons, but users had to inspect that
table manually. A plot that shows only a p-value or only coloured points would
hide effect direction, correction status or the distinction between global and
pairwise evidence. The action-first Gallery also requires every registered
visualizer to execute on fresh data and publish a complete alternative table.

## Decision

Add `pl.plot_beta_group_significance` and the short alias
`pl.beta_group_significance`. The renderer consumes the persisted tidy table,
orders and limits pairwise rows explicitly, and draws signed horizontal effect
stems. Global results use square markers; pairwise results use circles for
q-values below `alpha` and diamonds otherwise. Line style, marker fill and
numeric q-value labels provide redundant significance cues, while the x-axis
label retains the method-specific effect name (`r_squared`, `anosim_R` or a
dispersion effect). The same function is exposed through `PlotSpec`, the
`thetaverse plot` CLI and the `visualization.beta_group_significance` Action.
The Gallery fixture executes a real Bray--Curtis PERMANOVA and stores the full
result table as the accessible TSV alternative.

## Consequences

Global and pairwise beta-diversity evidence can now be reviewed in notebooks,
saved plans, CLI reports and the verified SVG catalogue without recomputing the
analysis or relying on colour alone. Existing tidy result keys and statistical
semantics remain unchanged; adding the Action increases the built-in visualizer
inventory and compatibility manifest. Interactive backends, confidence
intervals for effect sizes and richer multi-factor formula visualisation remain
future work.
