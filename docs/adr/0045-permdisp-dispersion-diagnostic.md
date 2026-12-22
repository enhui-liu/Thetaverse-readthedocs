# ADR 0045: Pair PERMANOVA with a distance-dispersion diagnostic

## Status

Accepted.

## Context

PERMANOVA is a location test on a distance matrix, but its pseudo-F can also
become significant when groups have different within-group dispersion. A
macrobiome analysis library needs a first-class diagnostic for that failure
mode; otherwise a complete-looking workflow can still overstate ecological
separation.

## Decision

Add `thetaverse.diversity.permdisp` and the registered `statistics.permdisp` action.
The implementation validates a finite, non-negative, symmetric and hollow
distance matrix, projects it onto positive PCoA axes, supports centroid and
deterministic Weiszfeld spatial-median centres, and reports an Anderson-style
between/within dispersion F statistic with an optional seeded label-permutation
p-value. `permutations=0` returns the observed statistic only. Results are
stored under `uns[key_added]`, recorded in provenance, and exposed through the
typed `get_permdisp` accessor.

The positive-axis projection and retained dimension are explicit. ThetaVerse
does not claim parity with optional backends that apply a different correction
for negative PCoA eigenvalues.

## Consequences

Downstream users can report both `diversity.permanova` and `diversity.permdisp` before
interpreting group differences. A significant dispersion result is a caution,
not an automatic correction. The method is dependency-light and composable in
the existing composable pipeline/action layer.
