# ADR 0061: Explicit highly-variable feature selection

- Status: accepted
- Date: 2026-08-30

## Context

PCA, neighbour graphs and UMAP become difficult to interpret when thousands of
mostly absent metagenomic features are passed through implicitly. annotated-table workflows
users expect a reproducible ``var['highly_variable']`` annotation and an
optional feature subset, while ThetaVerse must preserve its dense/CSR dual
path and avoid making a statistical claim that depends on an unrecorded
backend.

## Decision

Add ``pp.highly_variable_features`` with two explicit dependency-free flavors:
population variance for finite numeric layers, and variance/mean dispersion
for non-negative abundance layers. Compute moments directly from CSR values,
rank ties in original feature order, annotate ``var`` with means, variances,
dispersions and normalized dispersions, and record thresholds, selected count,
layer and flavor in ``uns`` and provenance. ``subset=True`` returns a new
feature-subsetted object; otherwise the full table is retained.

## Consequences

The selected feature set is inspectable, serialisable and usable by either
ThetaData or AnnData callers before expensive ordination. Results are stable
across dense and sparse storage. Dispersion is intentionally not offered for
signed CLR data; callers should select variance there. This first primitive is
not a replacement for model-based or batch-aware feature selection, which can
be added as separately named, independently validated methods.
