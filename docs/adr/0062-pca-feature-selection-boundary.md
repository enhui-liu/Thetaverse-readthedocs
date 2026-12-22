# ADR 0062: Explicit PCA feature-selection boundary

- Status: accepted
- Date: 2026-08-30

## Context

``pp.highly_variable_features`` can mark a reproducible feature set, but PCA
previously always decomposed every column. A notebook could therefore compute
and inspect a selection while accidentally fitting the expensive downstream
model on a different feature space. Sparse assays also need this boundary to
remain free of implicit densification.

## Decision

Extend ``ordination.pca`` with ``use_highly_variable=False`` and ``feature_key``. The
historical all-feature path remains the default. When enabled, PCA requires a
boolean ``var[feature_key]`` annotation, slices dense or CSR matrices before
SVD, rejects an empty selection, and writes loadings indexed by exactly the
features used. Provenance records the selection flag, annotation key and count
of input features.

## Consequences

The standard feature-selection → PCA workflow is explicit for ThetaData,
SparseThetaData and AnnData, while existing calls are unchanged. A selected
PCA has loadings only for the selected feature space; callers wanting full
feature loadings must run the historical all-feature path. Batch-aware or
model-based selection remains a separate method rather than being hidden behind
this boolean switch.
