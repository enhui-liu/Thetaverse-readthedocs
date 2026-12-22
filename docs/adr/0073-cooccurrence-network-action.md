# ADR 0073: ThetaData-native co-occurrence network action

## Context

ThetaVerse already had a tested numeric helper for taxonomy collapse,
Spearman filtering and Zi/Pi roles, but it accepted only a feature-by-sample
`DataFrame`. That left the capability outside the `ThetaData` result contract:
it was not discoverable as an Action, could not be replayed from a `PlotSpec`,
and had no analysis-aware graph section. A metagenomic library aiming for the
ThetaVerse/external artifact framework workflow model needs the graph and its underlying evidence to
travel together.

## Decision

Add `network.cooccurrence_network_tdata` and register it as
`community.cooccurrence_network`. The adapter reads `X` or an explicit layer,
optionally collapses a `var` taxonomy column at a requested rank, and stores
the collapsed abundance, correlation and p-value matrices, filtered signed
edges, Zi/Pi roles and JSON-friendly threshold metadata under
`uns["cooccurrence_network"]` (or `key_added`). `max_features` is an explicit
abundance-ranked bound for wide tables; it is recorded and the network is
recomputed after the bound so edges and roles describe the displayed feature
space.

Add `pl.cooccurrence_network`, the `visualization.cooccurrence_network`
Action, `PlotSpec("cooccurrence_network")` and the CLI kind of the same name.
The deterministic circular layout uses line style as well as colour for edge
sign and marker shape for Peripheral/Connector/Module Hub/Network Hub roles;
the full edge/node tables remain the gallery's TSV alternative. NetworkX is
still optional for Louvain communities; the deterministic connected-component
fallback keeps the numeric and rendering paths usable without it.

## Consequences

The existing DataFrame helper remains backwards compatible, while native
assays gain one complete community-analysis loop with provenance, action
contracts, serialization and accessible visual evidence. Pairwise Spearman
correlation is inherently materialising and can be expensive for very wide
tables, so callers must choose `max_features` when that bound is scientifically
appropriate; this decision does not claim an ecological causal network or
replace compositionality-aware association methods.
