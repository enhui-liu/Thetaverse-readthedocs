# ADR 0057: Explicit distance-driven sample-neighbour graphs

- Status: accepted
- Date: 2026-08-30

## Context

ThetaVerse-native downstream analyses need a sample graph for neighbourhood-aware
embeddings and clustering. ThetaVerse already computes Bray--Curtis, Aitchison,
UniFrac and other sample distances, but there was no reusable graph boundary.
Inferring a Euclidean graph from the feature table would be especially
surprising for compositional or phylogeny-aware analyses, and converting a
large sparse assay to dense just to build a graph would undo the native CSR
work.

## Decision

Add `thetaverse.ordination.neighbors` as a distance-driven operator. It accepts an
existing square distance matrix, selects the closest samples with stable
tie-breaking, symmetrises the directed selections, and writes edge distances
and connectivities to `obsp`. Binary, local-Gaussian and inverse-distance
weights are explicit options. Sparse assays receive CSR graph outputs; dense
assays retain the labelled DataFrame contract. The operation is registered as
the `diversity.neighbors` Action with input/output field contracts and records
its effective parameters in `uns` and provenance.

## Consequences

**Good.** A notebook or trusted pipeline can now use the same declared distance
geometry for graph-based analysis, while zero-heavy assays keep sparse graph
storage. The graph metadata makes the selected keys and effective neighbour
count inspectable and serialisable.

**Costs.** The input sample-distance matrix is necessarily `O(n_obs²)` and is
validated/materialised at the graph boundary. This release does not claim a
Leiden/UMAP implementation; those algorithms remain separate optional work.

**Rejected.** Automatically recomputing a metric from `X`, or silently using a
Euclidean approximation, was rejected because it can change the scientific
question without appearing in a pipeline plan.

