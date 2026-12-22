# ADR 0146: Feature-chunked beta diversity

* Status: accepted
* Date: 2026-09-01

## Context

Beta-diversity distances are sample-pair outputs, so their final matrix is
necessarily dense. The previous implementation nevertheless materialised the
entire dense samples-by-features table for dense and mmap-backed assays before
calling a pairwise routine. That creates a second large memory boundary for
wide metagenomic feature tables even though the common distances are additive
over features.

## Decision

`diversity.beta_diversity` accepts an optional positive feature-axis `chunk_size`.
When supplied, ThetaVerse iterates through `chunked_vars` and accumulates
condensed pairwise numerators or sufficient statistics:

* Bray-Curtis accumulates absolute differences and row totals.
* Jaccard accumulates binary XOR and presence counts.
* Euclidean and Canberra accumulate their feature-wise contributions.
* Aitchison performs a first pass to determine the global pseudocount offset,
  then accumulates squared CLR distances and row log sums.
* Cosine accumulates squared norms and squared Euclidean contributions to
  recover dot products without retaining the full feature matrix.

Dense blocks are converted only for the selected feature window. Native CSR
blocks remain sparse and use the same formulas. The result is reconstructed in
the same labelled sample order as the historical whole-table path, and the
selected block size is retained in provenance. A non-positive or non-integral
size is rejected before reading data.

## Consequences

* Wide dense and mmap-backed assays can compute all six built-in distances with
  feature-window working memory plus the unavoidable O(n_samples²) result.
* Explicit highly-variable feature selections compose with the block iterator;
  unselected columns are never included in the sufficient statistics.
* The distance matrix itself remains dense by design, and fully lazy/distributed
  pairwise execution is not implied. Zero-vector cosine behavior and existing
  metric-specific edge semantics remain explicit rather than silently inferred.
