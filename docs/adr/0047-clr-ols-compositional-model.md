# ADR 0047: Auditable covariate-aware CLR differential abundance

## Context

Feature-wise Wilcoxon/CLR-Welch contrasts are useful screening tools, but a
real cohort often has measured batch, site or age variables. Hiding those
variables in an external formula string would make action configuration and
reproducibility ambiguous. Count-aware methods such as ANCOM-BC, ALDEx2 and
MaAsLin remain important, but they are separate optional ecosystems and are
not installed in every Python environment.

## Decision

`differential.differential_abundance(method="clr_ols")` fits each feature's centred
log-ratio response with a deterministic design:

```
intercept + indicator(group_b) + numeric covariates + treatment-coded categorical covariates
```

The group coefficient (`group_b - group_a`) is tested using the residual
ordinary-least-squares t statistic and corrected with the same finite-value
Benjamini–Hochberg procedure as other differential methods. Numeric covariates
retain their input scale. Categorical levels are sorted by their string form,
with the first level as the reference. Missing, non-finite, constant, duplicate
or rank-confounded covariates fail before feature fitting. The original
non-negative matrix remains the source for prevalence; the CLR matrix is used
only for model responses and CLR effect columns.

The method is dependency-light (NumPy/SciPy), exposes its real parameter
schema through the action registry and CLI, and is checked against an
independent fixed-data NumPy/SciPy calculation. It is explicitly exploratory:
it does not estimate sampling-fraction bias, count overdispersion, repeated
measures or zero-inflation, and it does not claim ANCOM-BC, ALDEx2 or MaAsLin
parity.

## Consequences

Users can publish a transparent, serialisable covariate-adjusted contrast in a
minimal Python installation, with coefficient direction and design choices
visible in the result and provenance. The strict design checks prevent a
plausible-looking but unidentified model. Count-aware and repeated-measures
analyses remain explicit future integrations or external backends rather than
being silently approximated by this method.
