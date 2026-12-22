# ADR 0087: Independent fixed-data reference for ZINB

## Context

`method="zinb_glm"` exposes count and inflation coefficients through the
statsmodels zero-inflated Negative-Binomial backend. Backend smoke tests prove
that the adapter runs, but they do not independently check the mixture
likelihood or parameter ordering.

## Decision

Add a separately fingerprinted 40-sample, three-feature zero-heavy fixture to
`thetaverse.validation`. The reference codes the NB-P probability mass and
zero-inflated mixture directly, estimates dispersion on a log scale, and uses
SciPy Nelder–Mead with deterministic multi-start selection. The gate compares
the count and inflation group coefficients for `f2` against the production
`zinb_glm` result with an explicit `1e-4` tolerance. The fixture identifier is
`thetaverse.reference.zinb/v1` and its SHA-256 is
`b12f8bdb8a16e9f67f0bcc079b03ba6d71dfb1f0baf9b8a6891f1f5d0ac4ef1c`.

## Consequences

`thetaverse validate` now catches regressions in both ZINB model components
without reusing statsmodels' optimizer. The result remains a method-level
numerical reference, not a claim of clinical validity or equivalence to
ANCOM-BC/DESeq2.
