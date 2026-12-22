# ADR 0063: Explicit feature selection for sample distances

- Status: accepted
- Date: 2026-08-30

## Context

After annotating highly variable features, an analyst may fit PCA on that
space but accidentally compute Bray--Curtis or Aitchison distances on every
feature. The resulting neighbour graph and UMAP coordinates would then answer
a different question from the ordination, especially for sparse tables with a
large low-prevalence tail.

## Decision

Extend ``diversity.beta_diversity`` with ``use_highly_variable=False`` and
``feature_key``. The default remains all features. When enabled, the function
requires a non-empty boolean feature annotation, slices dense or CSR data
before the metric implementation, and records the key and feature count in
provenance. No implicit feature selection is performed by any metric.

## Consequences

PCA, beta distances, neighbour graphs and UMAP can share one explicit feature
space without duplicating or densifying a sparse assay. Existing distance keys
remain reproducible because the selection mode is part of the provenance. A
caller can still choose a different feature space intentionally by changing
``feature_key`` or leaving the option disabled.
