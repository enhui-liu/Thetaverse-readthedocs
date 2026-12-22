# ADR 0044: Exact-ID external artifact framework result attachments

## Context

external artifact framework result artifacts are often generated in a different command or
environment from the assay that will consume them. A positional join can look
plausible while attaching an alpha vector, distance matrix, ordination,
taxonomy table or representative sequence to the wrong samples/features.
ThetaData already checks aligned fields, so the interoperability layer should
not weaken that invariant at its boundary.

## Decision

The external artifact framework bridge exposes object-level attachment helpers for the reusable
result families:

* `attach_qza_alpha` writes a sample-indexed vector to `ThetaData.obs`;
* `attach_qza_distance` writes a square matrix to `ThetaData.obsp`;
* `attach_qza_pcoa` writes scores to `ThetaData.obsm` and stores eigenvalues /
  explained proportions in `ThetaData.uns`;
* `attach_qza_taxonomy` writes validated feature annotation columns to
  `ThetaData.var`;
* `attach_qza_sequences` writes validated representative sequences to
  `ThetaData.var`.

Each helper accepts either an official-artifact path or an already loaded
public view, requires an exact ID set, reorders only after that check, and
records provenance. The default is a deep copy; `copy=False` is explicit
in-place mutation. No helper drops unmatched IDs, fills values by position or
creates a dummy sample/feature.

## Consequences

Cross-tool workflows can return external artifact framework outputs directly to a ThetaData
analysis without ad-hoc joins. A mismatched cohort or feature universe fails
early and names missing/extra IDs. This is stricter than the external artifact framework's permissive
table operations, but makes silent scientific misalignment impossible at the
ThetaVerse boundary. Optional external artifact framework and scikit-bio dependencies remain lazy;
direct pandas attachments continue to work where no external SDK is needed.

