# ADR 0078: Explicit Dirichlet-multinomial mixed-effects boundary

* Date: 2026-08-30
* Status: Accepted

## Context

Repeated metagenomic samples from the same subject or donor violate the
independence assumption of a fixed two-group contrast. scikit-bio 0.7.0+
provides `dirmult_lme`, which fits posterior Dirichlet-multinomial draws and
uses statsmodels `MixedLM` for fixed and random effects. The optimization is
iterative and can fail or take substantially longer than a single test, so an
unlabelled wrapper would make both runtime and model assumptions opaque.

## Decision

ThetaVerse exposes `longitudinal.dirmult_lme` with an explicit Patsy fixed-effects
`formula` and `group_key` for subject/donor random effects. Random-coefficient
and variance-component formulas, optimizer options, convergence/warning
policies, posterior draw count, pseudocount, correction method and seed are
validated and retained in result attrs and provenance. The normalized table
contains feature/covariate effects, posterior support, intervals, p/q values
and significance. A dedicated `pl.dirmult_lme` forest plot, Action, PlotSpec,
CLI kind and gallery case expose the same stored evidence.

## Consequences

Users can model longitudinal or clustered composition without silently treating
replicates as independent. The API depends on the optional `composition`
backend and intentionally raises a named error when it is unavailable. It does
not substitute a fixed-effects model, paired Wilcoxon test or R/ALDEx2 result;
the slow mixed-model optimization remains visible in documentation and
conformance evidence.
