# ADR 0129: Tree-aware core metrics as one reproducible workflow

## Context

The external artifact framework separates the ordinary `core-metrics` pipeline from
`core-metrics-phylogenetic`, which computes Faith's PD and both UniFrac
distances from one rarefied feature table. ThetaVerse already exposed the
individual Faith's PD and UniFrac calls, but users had to compose them
manually. That left depth selection, layer choice and generated-key tracking
easy to get wrong, especially for sparse assays.

## Decision

Add `phylogeny.core_metrics_phylogenetic(tdata, tree, ...)` as an explicit composite
boundary. It rarefies counts once, computes the selected count-based alpha
metrics plus Faith's PD, computes weighted and unweighted UniFrac on the same
`layers["rarefied"]`, and runs PCoA for both distance matrices. A JSON-safe
manifest records the effective depth, dropped samples, tree reference, alpha
and distance keys, ordination status and sampling mode. The function preserves
the dense/CSR path and delegates tree validation and optional scikit-bio
loading to the existing phylogenetic implementation.

The action contract declares the rooted-tree semantic requirement and every
generated result. No tree is inferred, and no ordinary beta distance is used
as a fallback. `plot_core_metrics(..., key="core_metrics_phylogenetic")` can
consume the manifest because the distance/ordination key vocabulary is shared.

## Consequences

The artifact-style tree-aware first-pass analysis is now available as one
Python call and one typed action, with reproducible sparse/dense evidence and
clear optional-dependency errors. The extra composite does duplicate some
individual provenance records, but the final manifest is the authoritative
portable summary. Group-significance tests and beta-rarefaction remain
separate explicit analyses.
