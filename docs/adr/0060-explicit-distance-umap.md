# ADR 0060: Explicit-distance UMAP ordination

- Status: accepted
- Date: 2026-08-30

## Context

ThetaVerse now has validated sample-distance matrices, neighbour graphs,
spectral coordinates and auditable graph clustering. A ThetaVerse-like analysis
layer also needs UMAP for nonlinear visual exploration, but applying UMAP to
the feature table would silently replace a microbiome analyst's selected
Bray--Curtis, Aitchison or UniFrac geometry.

## Decision

Add `ordination.umap` as an optional `umap-learn` backend with `metric="precomputed"`.
The operation validates and consumes `obsp[distance_key]`, clips the requested
neighbour count explicitly, and stores sample-aligned coordinates in `obsm`.
The fitted fuzzy graph is retained in `obsp[f"{key_added}_connectivities"]`.
Distance key, requested/effective neighbours, dimensions, `min_dist`,
`spread`, seed, initialisation, epoch count and backend name are recorded in
`uns` and provenance. Register it as the `ordination.umap` Action and expose
the dependency through the `umap` optional extra. Missing dependencies remain
an explicit error; no spectral or feature-space fallback is performed.

## Consequences

**Good.** Nonlinear coordinates are available for publication-oriented
exploration while preserving the exact distance boundary and a replayable
parameter record. The fuzzy graph can feed subsequent visual or graph-aware
steps without recomputation.

**Costs.** UMAP is stochastic and coordinates can change across supported
backend versions even with a seed. The precomputed distance matrix is an
explicit `O(n_obs²)` boundary, and `umap-learn` brings a heavier optional
Numba/scikit-learn stack. Small data sets may need `init="random"` rather than
spectral initialisation.

**Rejected.** Calling a spectral embedding `umap`, silently recomputing
Euclidean distances from `X`, or silently falling back when `umap-learn` is
missing would make the method and geometry scientifically ambiguous.
