# ADR 0048: Count-aware Negative-Binomial GLM screening

## Context

CLR-Welch and CLR-OLS make compositional contrasts transparent, but they do
not model the sampling depth or overdispersion of an integer count table. A
count-aware path is useful for exploratory metagenomics screening even when
the R ecosystems used by ANCOM-BC, ALDEx2 and MaAsLin are not installed. The
path must not turn a method name into a claim of parity with those tools.

## Decision

`differential.differential_abundance(method="nb_glm")` fits one real
`statsmodels.GLM` Negative-Binomial model per feature using the design

```
intercept + indicator(group_b) + numeric covariates + treatment-coded categorical covariates
```

and an offset equal to `log(library_size)`. Inputs must be finite,
non-negative and integer-like; library sizes must be positive and finite. A
positive fixed `dispersion` (the `statsmodels` NegativeBinomial `alpha`) is
recorded in provenance rather than estimated silently. The group coefficient,
its GLM t statistic and p-value, incidence-rate ratio, model log2 effect and
per-feature `fit_status` are returned. Failed or non-converged fits produce
NaNs and are excluded from Benjamini–Hochberg correction. The optional
`statsmodels` import is lazy and missing installations fail explicitly.

The implementation is checked against an independent fixed-data direct
`statsmodels` calculation. It is an auditable fixed-dispersion GLM adapter,
not ANCOM-BC, ALDEx2, MaAsLin, zero-inflated or repeated-measures parity.

## Consequences

ThetaVerse can now screen raw count assays with a genuine count model while
preserving the existing compositional methods and their separate semantics.
Library-size normalization and covariate encoding are visible in provenance,
and pathological features cannot become false discoveries through silent
fallbacks. The fixed dispersion is intentionally conservative and leaves
bias-corrected, dispersion-estimation, zero-inflated, repeated-measures and
multi-factor model families for independently validated future integrations.
