# ADR 0153: Feature-window total normalization

* Status: accepted
* Date: 2026-09-01

## Context

`pp.normalize_total` is the standard ThetaVerse-native library-size transform for
microbial tables, but its previous implementation materialised the selected
matrix and a second NumPy array before scaling. This is an avoidable peak for
wide dense-backed and native CSR assays, especially when it follows the new
bounded QC path.

## Decision

Add an optional positive feature-axis `chunk_size`. First reduce each sample's
total across feature blocks and validate stored values; select the explicit or
median-positive target with the historical zero-total policy. Then scale each
feature block into the returned dense frame or CSR output. Preserve the source
layer, optional size factors, output layer, copy semantics and provenance; the
default `None` path remains unchanged.

## Consequences

* Normalization statistics and the transform pass have bounded feature-window
  working memory for dense-backed and native CSR assays.
* The result and preserved source layer are necessarily materialised under the
  existing object contract; this is not a general lazy or distributed backend.
* The selected layer is read twice in the chunked path (statistics, then
  output), trading I/O for a lower intermediate memory peak.
