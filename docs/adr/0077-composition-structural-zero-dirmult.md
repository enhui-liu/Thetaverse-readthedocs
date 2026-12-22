# ADR 0077: Explicit scikit-bio structural-zero and Dirichlet-multinomial boundaries

* Date: 2026-08-30
* Status: Accepted

## Context

Zero-heavy metagenomic tables need two complementary diagnostics: absence that
is specific to a sample group, and a count-aware two-group contrast. Adding a
pseudocount before inspecting absence destroys the first signal. Reimplementing
the posterior-draw Dirichlet-multinomial procedure locally would create a second
statistical contract and make parity harder to audit. scikit-bio 0.7.1 exposes
both operations in `skbio.stats.composition`, with explicit input and correction
parameters.

## Decision

ThetaVerse exposes `differential.structural_zeros` and `differential.dirmult_ttest` as thin,
optional-backend boundaries. Structural zeros always call `struc_zero` on the
original non-negative matrix and persist a feature-by-group boolean DataFrame.
The Dirichlet-multinomial adapter persists feature effects, intervals, p/q
values, significance, treatment/reference labels and draw/seed settings. Both
are available through typed Actions, getters, PlotSpec, the plot CLI and the
verified accessible gallery. Missing scikit-bio raises a named dependency
error; neither function silently substitutes ANCOM, ALDEx2 or another model.

## Consequences

Users can inspect and export the exact zero calls and posterior intervals while
reproducing figures from a saved object. Sparse input is accepted through the
ThetaData bridge, and backend version/parameters remain in attrs and
provenance. The composition extra becomes necessary for these methods, and
results are explicitly not claims of bitwise R/ALDEx2 equivalence. Independent
parity tests are required whenever scikit-bio changes its result schema.
