# ADR 0033: Published longitudinal mixed-model reference

- Status: Accepted
- Date: 2026-08-29

## Context

First differences and subject-preserving volatility established repeated-
measures data handling, but neither tests covariate-adjusted population effects
nor subject-level random variation. A synthetic fit would verify code paths
without showing agreement with an independently maintained microbiome method.

The longitudinal plugin version 2026.4.0 provides both an 875-observation, 43-subject ECAM test
input and a locked expected linear mixed-effects table. Its release tag peels to
commit `2da032a779a7720173415273a86003a0fd0a78c7`; the repository and fixtures
carry BSD-3-Clause terms, and the method paper is CC BY 4.0
([Bokulich et al. 2018](https://doi.org/10.1128/mSystems.00219-18)). The external artifact framework
implementation delegates fitting to statsmodels.

## Decision

ThetaVerse adds `longitudinal.linear_mixed_effects` with a random subject intercept and an
optional correlated time slope. Callers select a numeric observation metric or
one feature, fixed covariate columns, deterministic categorical references and
one of three interaction structures. The public API does not accept a Patsy
formula: trusted internal aliases construct the formula, so metadata and
configuration strings cannot become executable syntax.

The result has four explicit components: fixed coefficients, random/residual
variance components, population and subject-conditional observation fits, and
serialisable diagnostics. Rank-deficient designs, missing/non-finite data,
non-finite likelihoods and failed convergence are errors. Boundary/singularity
warnings remain visible in diagnostics. statsmodels is loaded only at call time
through the `longitudinal` extra; first differences remain core-only.

`q2-longitudinal-ecam-lme@1.0.0` deterministically compresses the official input
and copies the official expected table without calling ThetaVerse. Its manifest
pins every upstream and packaged byte. The release gate compares 96 rounded
fixed-effect facts, two random-intercept facts, all 16 term labels, model
structure and 875 residual identities. A separate forest visualizer retains
every term by default and distinguishes significance with marker shape as well
as colour/fill.

## Consequences

ThetaVerse now has independent, published evidence for one Gaussian
random-intercept longitudinal model and a reusable typed API that works with
ThetaData or AnnData. The benchmark can be validated offline; a separately
fetched upstream snapshot is still an explicit requirement for a complete
source-integrity report.

The capability does not imply causal inference, generalized mixed models,
nonlinear trajectories, missing-data imputation or superiority to external artifact framework. Full
formula strings were rejected because their flexibility includes evaluation
semantics and unstable configuration contracts. Shipping statsmodels in core
was rejected because it would make simple longitudinal transformations pay for
an optional modelling stack. Self-generated high-precision reference values
were rejected because they would not be independent evidence.

This adds public symbols, actions, a result key, an optional extra, a benchmark
ID and a plot kind. Removing or tightening them requires the normal compatibility
and deprecation process.
