# ADR 0158: Feature-window robust CLR with structural zeros

* Status: accepted
* Date: 2026-09-01

## Context

Robust CLR is useful for zero-heavy microbiome tables because it excludes
structural zeros from each sample's geometric mean and represents them as
missing values. The existing `pp.rclr` adapter passed the complete table to
scikit-bio, which created an avoidable intermediate peak for wide dense or
backed assays.

## Decision

Add an optional positive feature-axis `chunk_size`. Retain scikit-bio as the
optional dependency and its validation contract, but in the chunked path
accumulate observed-positive counts and log sums over feature windows, then
write the backend-equivalent NaN-preserving result in a second pass. Sparse
inputs continue to materialise to dense because CSR implicit zeros cannot encode
the returned NaN mask. Preserve all-zero rejection, missing-value handling,
copy semantics and provenance; `None` retains the direct backend path.

## Consequences

* Dense/backed intermediate arrays are bounded by the feature window.
* Structural-zero and input-NaN semantics remain explicit and numerically
  equivalent to scikit-bio's current rCLR definition.
* The selected layer is read twice and the returned assay remains materialised;
  this is not a lazy/distributed backend.
* Sparse input still has a deliberate dense conversion boundary, which is
  necessary to preserve one NaN per structural zero.
