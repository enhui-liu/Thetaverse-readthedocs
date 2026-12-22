# ADR 0082: Explicit within-between time-varying exposure models

## Context

The existing longitudinal mixed-effects API accepted arbitrary numeric
covariates, but a repeated exposure was represented by one column. That made a
subject's stable exposure level and its within-subject changes indistinguishable
in the reported coefficient, and it did not say whether subjects with no
exposure change were valid members of the analysis. Treating those quantities
as one fixed effect is especially easy to misread in a metagenomic association
workflow.

## Decision

Add `longitudinal.time_varying_exposure_effects` and the
`longitudinal.time_varying_exposure_effects` Action. The function requires a
finite numeric `obs` exposure and constructs two trusted model terms:

- `exposure_within`: observation exposure minus the subject-level mean;
- `exposure_between`: the subject-level mean exposure.

Both terms enter the existing statsmodels Gaussian random-intercept model,
with the same optional time random slope, structured covariates, convergence
policy and result serialization as `linear_mixed_effects`. Raw and decomposed
exposure values are retained in the observation table. Missing values,
duplicate states, rank deficiency and failed convergence remain hard failures;
subjects without within variation fail by default and require the explicit
`allow_time_invariant=True` opt-in. Diagnostics label the result
`associational_only` and `missingness="rejected_not_imputed"`.

Arbitrary Patsy formula text, implicit imputation and causal interpretation
are rejected. The result has a typed getter and can be consumed by the
existing longitudinal forest plot and AnnData/native serialization paths.

## Consequences

The API now makes the estimand visible: the within-subject coefficient is not
silently substituted with a between-subject association. The implementation
reuses the validated mixed-effects backend, so optional dependency and
convergence behavior remain consistent. The decomposition can expose
collinearity with time or other covariates; this is intentional and is reported
as a design failure rather than hidden by automatic regularization. Prospective
cohort design, nonlinear exposure trajectories, lagged effects and causal
estimands remain future work.

Compatibility impact: one stable analysis Action, result key, typed getter and
two public `tl` symbols are added. Existing longitudinal functions and stored
keys are unchanged.
