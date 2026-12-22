# ADR 0071: Explicit two-part hurdle differential-abundance screening

* Status: accepted
* Date: 2026-08-30

## Context

Zero-heavy metagenomic feature tables mix a detection question with a positive
abundance question. A single count GLM or a zero-inflated fit makes that split
hard to inspect, while claiming a full hurdle likelihood without a validated
zero-truncated backend would overstate the implementation.

## Decision

Add `differential.differential_abundance(method="hurdle_glm")` and expose it through the
standard Action and downstream CLI. For every feature, fit a binomial GLM to
the presence indicator and a fixed-dispersion Negative-Binomial GLM to positive
counts with the trusted group/covariate design and library-size offset. Combine
the two component p-values with Fisher's method, while retaining both component
coefficients/statistics/p-values and a per-feature `fit_status`. All-zero,
constant-presence, insufficient-positive-sample, rank-deficient and numerical
outcomes remain explicit rows.

The positive component is documented as a conditional NB screen, not a complete
zero-truncated likelihood. The optional `longitudinal` extra supplies the
statsmodels backend; the method requires finite non-negative integer-like
counts and positive selected library sizes.

## Consequences

* Detection and positive-abundance evidence can be audited independently and
  combined without silently discarding zero-heavy features.
* The same sparse path, covariate validation, provenance and Action contracts
  are reused by the other count-aware screens.
* This remains exploratory and does not claim equivalence to ANCOM-BC, DESeq2,
  ALDEx2, MaAsLin or a formal zero-truncated hurdle model; independent
  biological/reference validation remains future work.
