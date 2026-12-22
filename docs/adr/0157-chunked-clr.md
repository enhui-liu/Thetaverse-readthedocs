# ADR 0157: Feature-window centred log-ratio transform

* Status: accepted
* Date: 2026-09-01

## Context

`pp.clr` is the central bridge from microbiome compositions to Aitchison
geometry, but its dense and backed paths previously materialised the complete
feature table before calculating row-wise log means. Native CSR input could
avoid that only for the strictly positive `pseudocount=0` special case.

## Decision

Add an optional positive feature-axis `chunk_size`. Scan feature blocks to
validate finite non-negative values and discover the automatic pseudocount,
then accumulate row-wise log sums and write centred values block by block.
Strictly positive native CSR input with `pseudocount=0` retains CSR output;
positive pseudocounts and zero-containing tables use the explicit dense block
boundary because implicit zeros receive a non-zero log value. Preserve the
existing pseudocount policy, raw layers, copy semantics and provenance; `None`
retains the historical path.

## Consequences

* Intermediate dense working memory is bounded by the selected feature window.
* Auto-pseudocount discovery and strict-positive validation cover the complete
  selected layer rather than only the first block.
* The selected layer is read in multiple feature passes, trading I/O for a
  lower intermediate memory peak; the returned assay remains materialised.
* This does not make rCLR/ILR or arbitrary dense layers lazy; those remain
  explicit roadmap boundaries.
