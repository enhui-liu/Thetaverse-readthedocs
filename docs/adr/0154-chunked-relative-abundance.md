# ADR 0154: Feature-window relative-abundance closure

* Status: accepted
* Date: 2026-09-01

## Context

`pp.relative_abundance` is the standard closed-composition transform used by
external artifact-style diversity and plotting workflows. Its historical implementation
materialised the selected matrix to calculate row totals and then allocated a
second full result, which created an avoidable intermediate peak for wide
dense-backed and native CSR tables.

## Decision

Add an optional positive feature-axis `chunk_size`. Accumulate sample totals
over feature blocks, retaining the existing dense (`total <= 0`) and sparse
(`total == 0`) zero-total policies. Re-read the selected layer by feature
block and write fraction or percent output into a dense frame or CSR result.
Preserve raw layers, copy semantics, output labels and provenance; `None`
retains the historical path.

## Consequences

* Relative-abundance statistics and output construction have bounded
  feature-window working memory.
* The returned assay and preserved source layer remain materialised by the
  established object contract; this is not a general lazy/distributed backend.
* The selected layer is read twice in the chunked path, trading I/O for a lower
  intermediate memory peak and preserving sparse storage.
