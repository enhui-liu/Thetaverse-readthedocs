# ADR 0123: Feature-block PCA for wide metagenomic tables

* Date: 2026-09-01
* Status: Accepted

## Context

Metagenomic feature tables are often wide enough that constructing a centred
dense copy is the dominant memory cost of PCA. `ThetaData` already exposes
feature-axis chunks and mmap-backed storage, but `ordination.pca` still handed the
complete table to one SVD call.

## Decision

Add an optional `chunk_size` parameter to `ordination.pca`. For dense assays the
bounded path makes two passes over feature blocks: it computes the sample-space
Gram matrix, eigendecomposes that small matrix, then reconstructs the requested
feature-by-component loadings block by block. The default `None` remains the
ordinary SVD implementation. Sparse assays retain their truncated-SVD path;
the parameter is validated and recorded but never causes densification.

## Consequences

- Wide dense and mmap-backed assays can bound temporary feature memory while
  producing the same coordinates, variance and aligned `varm` loadings as SVD
  up to numerical precision.
- The final loadings necessarily scale with the number of retained features,
  and the sample Gram matrix scales quadratically with sample count; this is
  not a distributed PCA implementation.
- The chosen chunk size is part of provenance, so reruns remain auditable.
