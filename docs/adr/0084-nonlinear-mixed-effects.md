# ADR 0084: Controlled nonlinear longitudinal trajectory families

## Context

Microbiome trajectories are often saturating or sigmoidal rather than linear,
but accepting an arbitrary callable or formula would make reproducibility,
serialization and validation ambiguous. A trajectory API must also retain
subject-level repeated-measures structure and make failed optimization visible.

## Decision

ThetaVerse exposes `longitudinal.nonlinear_mixed_effects` and the
`longitudinal.nonlinear_mixed_effects` Action. The first implementation accepts
only four named families: exponential, saturating, logistic and Gompertz. It
uses SciPy nonlinear least squares for the population curve and an explicit
empirical-Bayes random-intercept shrinkage update. Results contain fixed
parameter estimates with local Jacobian intervals, variance components,
population/conditional fitted values, residuals and convergence diagnostics.

Missing or duplicate subject/time observations, insufficient time states,
non-finite values, rank-deficient Jacobians and non-convergence are validation
errors by default. The result is an associational trajectory summary, not a
causal model, exact likelihood implementation or imputation mechanism.

## Consequences

The finite family boundary is straightforward to document, test, persist and
plot through the existing longitudinal forest section. More flexible curves,
random slopes, censored outcomes and independently pinned biological
benchmarks remain explicit future work rather than hidden claims.
