# ADR 0085: Fixed-dispersion zero-truncated hurdle positive component

## Context

The existing `hurdle_glm` screen deliberately uses a conditional
Negative-Binomial GLM after detection. That is useful exploratory evidence but
is not a formal hurdle likelihood because the positive component does not
condition its probability mass on `Y > 0`. Presenting it as a complete hurdle
model would overstate the implementation.

## Decision

Add `method="hurdle_ztnb"` to `differential.differential_abundance`. It keeps the
existing binomial presence component and fits detected counts with a
fixed-dispersion zero-truncated Negative-Binomial regression using the same
group/covariate design and library-size offset. The positive component uses a
SciPy likelihood optimizer and observed numerical information for local Wald
uncertainty. Fisher's method combines presence and positive p-values, while
component estimates and per-feature failure states remain visible.

The prior `hurdle_glm` behavior is retained for compatibility. Both methods
require finite non-negative integer-like counts, positive library sizes and
validated full-rank designs; neither claims ANCOM-BC, DESeq2 equivalence or
exact small-sample calibration.

## Consequences

ThetaVerse now has an explicit formal hurdle-likelihood boundary in addition to
the lower-assumption conditional screen. The model remains auditable and
sparse-compatible. Method-level numerical parity is covered by the independent
fixed-data gate in ADR 0086; independent biological parity and richer
dispersion estimation remain future work.
