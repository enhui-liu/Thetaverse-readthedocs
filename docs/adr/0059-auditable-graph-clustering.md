# ADR 0059: Auditable sample-graph clustering

- Status: accepted
- Date: 2026-08-30

## Context

ThetaVerse now has explicit distance-driven neighbour graphs and a spectral
embedding, but no public operation converted graph structure into sample
labels. A ThetaVerse-like workflow needs those labels for cohort stratification,
downstream summaries and figure annotations. The existing network helper used
an optional Louvain call for a feature co-occurrence report; it was not a
sample-level, contract-checked API and did not record its choices on a
ThetaData object.

## Decision

Add `ordination.cluster` with a dependency-free `connected_components` structural
baseline and two real optional weighted community backends: NetworkX
`louvain` and `leidenalg` Leiden. All methods validate the aligned symmetric
graph, emit ordered categorical labels, and record graph key, method,
resolution, seed, iteration count and cluster sizes in `obs`, `uns` and
provenance. Register it as the `clustering.cluster` Action and expose
NetworkX through the `graph` optional extra and igraph/leidenalg through the
`leiden` optional extra. Community IDs are canonicalised by first sample
position so backend iteration order cannot alter saved labels.

## Consequences

**Good.** The reusable path is now `distance → neighbors → spectral_embedding /
cluster`, with an inspectable label contract and a dependency-free fallback.
Optional Louvain and Leiden are executable backends rather than dry-run claims.

**Costs.** Connected components are only a structural baseline and can return
one large community for a connected kNN graph. Louvain and Leiden are distinct,
and neither is silently substituted for the other. Each stochastic result still
depends on the declared resolution and seed. Graph construction retains the
`O(n_obs²)` sample-space boundary.

**Rejected.** Calling the function `leiden` without the Leiden implementation,
or silently switching methods when NetworkX is unavailable, would make results
scientifically ambiguous and was rejected.
