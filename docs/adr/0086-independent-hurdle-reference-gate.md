# ADR 0086: Independent fixed-data reference for hurdle ZTNB

## Context

`method="hurdle_ztnb"` now has a formal zero-truncated Negative-Binomial
positive component. Unit tests exercise the API and failure states, but those
tests alone could share an algebraic mistake with the implementation.

## Decision

Extend `thetaverse.validation.validate_core_methods()` with a fixed-data
comparison for the positive group coefficient of the first reference feature.
The reference keeps the six-sample fingerprinted table, codes the conditional
NB likelihood locally, and solves it with SciPy Nelder–Mead. The production
fit uses its own analytic score and L-BFGS-B path. The gate records the
coefficient error, a `1e-6` tolerance and SciPy/ThetaVerse versions in the
existing machine-readable validation report and is available through
`thetaverse validate`.

## Consequences

The formal hurdle boundary has an independent numerical regression check that
runs offline and fails loudly when the fitted coefficient drifts. This is a
method-level reference, not a clinical or ANCOM-BC/DESeq2 equivalence claim.
The subsequent ZINB reference is recorded separately in ADR 0087.
