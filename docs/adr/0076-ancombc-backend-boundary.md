# ADR 0076: Explicit ANCOM-BC backend boundary

## Context

The original `differential.ancom` implementation now covers the artifact/scikit-bio
W-statistic, but it is not the bias-corrected ANCOM-BC model. ANCOM-BC uses a
sampling-fraction correction and Patsy formula design that cannot be inferred
from the original pairwise-ratio API. scikit-bio 0.7.1+ provides an independent
implementation, while older supported scikit-bio releases do not.

## Decision

Add `differential.ancombc` as a thin, explicit optional backend boundary. The callable
requires a non-empty formula, validates finite non-negative assay values and
strictly positive pseudocount handling, and forwards model parameters to
`skbio.stats.composition.ancombc`. Feature/covariate rows are normalised to a
stable table; an optional three-or-more-level global result is stored under a
separate `uns` key. Backend, formula, correction, convergence and pseudocount
choices are retained in attrs and provenance. The `composition` extra pins
scikit-bio >=0.7.1.

## Consequences

Users can run a real, formula-aware ANCOM-BC model from Python and inspect the
same result evidence through Actions and getters. Missing or too-old backends
fail with an actionable message, and model errors are reported as validation
errors instead of silently substituting original ANCOM. The wrapper inherits
scikit-bio numerical/version behaviour; an independent pinned ANCOM-BC
benchmark and a native implementation remain future work.

## Rejected

* Treating `differential.ancom` as ANCOM-BC would be scientifically misleading because
  the sampling-fraction correction and covariate model differ.
* Reimplementing ANCOM-BC in dependency-free NumPy would duplicate a mature
  reference without an independent parity gate.
