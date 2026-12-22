# ADR 0068: Explicit zero-inflated Negative-Binomial screening

* Status: accepted
* Date: 2026-08-30

## Context

Metagenomic feature tables often contain structural zeros in addition to
sampling zeros. ThetaVerse already offered a fixed-dispersion Negative-Binomial
GLM, but routing zero-heavy data through it without an explicit zero component
could understate the modelling assumption. A separate adapter is needed so
users can see when a zero-inflated model was requested and whether each feature
actually converged.

## Decision

Add `differential.differential_abundance(method="zinb_glm")` and expose it through the
standard differential-abundance Action and downstream CLI. The implementation
uses statsmodels' `ZeroInflatedNegativeBinomialP` with the trusted deterministic
group/covariate design in both the count and inflation components and a log
library-size offset. It reports the count group coefficient/statistic/p-value,
incidence-rate ratio, inflation group coefficient/statistic/p-value and a
per-feature `fit_status`.

The method requires finite, non-negative integer-like counts and positive
selected library sizes. Statsmodels estimates dispersion; the existing
`dispersion` argument remains reserved for fixed-dispersion `nb_glm`. Failed or
non-converged features remain explicit rows with a status rather than being
silently dropped. The optional `longitudinal` extra provides the backend.

## Consequences

* Zero-heavy exploratory screens are available through the same auditable
  feature-wise result table and sparse column-wise path.
* Count and inflation evidence make the modelling assumption inspectable, and
  convergence failures cannot masquerade as negative results.
* This is not a bias-corrected compositional method and does not claim
  equivalence to ANCOM-BC, DESeq2, ALDEx2 or MaAsLin; independent biological
  validation remains a roadmap item.
