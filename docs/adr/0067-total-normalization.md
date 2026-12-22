# ADR 0067: ThetaVerse-native library-size normalization

* Status: accepted
* Date: 2026-08-30

## Context

ThetaVerse already provided `pp.relative_abundance`, which closes every sample
to one (or 100) and is appropriate for explicitly compositional analyses. Many
AnnData/MuData workflows instead normalize counts to a common library-size target
before log transforms, PCA or count-aware exploratory models. Treating those
two operations as one alias would hide the difference in scale and size-factor
interpretation.

## Decision

Add `pp.normalize_total` and the `preprocessing.normalize_total` Action. The
default `target_sum=None` selects the median positive sample total, matching
the ThetaVerse's data-driven library-size convention; an explicit positive target is
also supported. The normalized matrix is written to `X` and
`layers[out_layer]`, while the source matrix is preserved in `layers["counts"]`.
An optional `key_added` column stores original-total/effective-target size
factors. Dense and CSR paths use the same factors, and zero-total samples stay
zero.

Before scaling, the operation rejects non-numeric, negative and non-finite
values and rejects an all-zero table when no data-driven target can be chosen.
`relative_abundance` remains the explicit closed-composition path; no automatic
choice is made based on assay type.

## Consequences

* ThetaVerse-native count-scale preprocessing is available without installing
  the optional single-cell stack, including an auditable size-factor column.
* Raw layers and sparse storage survive normalization, so downstream methods
  can choose counts, normalized values or CLR explicitly.
* This is total-count scaling, not a bias-corrected compositional model or a
  replacement for ANCOM-BC, DESeq2 or zero-inflated methods.
