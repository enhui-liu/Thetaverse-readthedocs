# ADR 0080: Explicit generalized mixed-effects boundary

* Date: 2026-08-31
* Status: Accepted

## Context

Repeated metagenomic samples often produce binary detection outcomes or
integer counts rather than Gaussian responses. The existing longitudinal
model is intentionally Gaussian, while the remaining roadmap calls for a
generalized mixed-effects boundary. A generic formula wrapper would obscure
the response family, random-effect structure and approximate inference.

## Decision

ThetaVerse exposes `longitudinal.generalized_mixed_effects` through the optional
`longitudinal` extra. It accepts a structured subject/time design and exactly
one metric or feature, with `family="binomial"` for exact 0/1 detection or
`family="poisson"` for non-negative integer counts. Subjects receive an
explicit random intercept through statsmodels' `BayesMixedGLM` backends.
Inference (`vb` or `map`), optimizer, iteration limit, convergence policy and
confidence level are validated and persisted. Fixed effects use Wald-normal
approximations with Benjamini-Hochberg q-values; random-intercept scales and
population/conditional fitted values remain in the result evidence.

## Consequences

The API fills a real generalized repeated-measures use case without claiming
ANCOM-BC, DESeq2, zero-inflated/hurdle likelihood or causal validity. A failed
or non-converged fit is visible and, by default, raises before storage. The
same result is available through a typed Action and getter, while the existing
longitudinal forest renderer can consume its coefficient mapping. Independent
biological acceptance protocols and prospective validation remain separate
roadmap work.
