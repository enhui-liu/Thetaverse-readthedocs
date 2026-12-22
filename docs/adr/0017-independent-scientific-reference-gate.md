# ADR 0017: Independent scientific reference gate

## Context

Unit tests can prove that a function is deterministic and that its current
output matches a value committed by the same project. They cannot by
themselves show that the value agrees with a separately maintained
implementation. Action smoke tests likewise prove real execution, not
numerical correctness. That distinction matters for diversity, ordination and
permutation statistics: a callable can run successfully while using the wrong
normalisation, denominator or sample order.

Optional reference libraries introduce a second evidence problem. Treating an
unavailable reference as a successful check would turn a minimal installation
into stronger-looking evidence than an environment in which the comparison
actually ran.

## Decision

ThetaVerse ships a small, publicly inspectable six-sample count table under a
versioned dataset ID and a SHA-256 fingerprint. `thetaverse.validation`
compares nine core method paths against analytical definitions, SciPy,
scikit-bio and scikit-learn with a per-check numerical tolerance. PCoA and PCA
coordinates are compared through pairwise geometry and explained proportions,
because eigenvector signs are not identifiable.

Reports use the versioned `thetaverse.scientific-validation/v1` schema and
record the dataset fingerprint, dependency versions, tolerance and maximum
absolute error. Their states have strict meanings:

- `pass`: the comparison executed and remained within tolerance;
- `fail`: the value exceeded tolerance or an installed reference failed;
- `skip`: an optional reference distribution was not installed.

A skipped method never enters `verified_methods`. `passed` permits skips so a
core installation can run the available checks; `complete` requires none.
Release jobs use `raise_for_errors(require_complete=True)` or
`thetaverse validate --require-complete`.

## Consequences

Numerical drift now produces a machine-readable release failure distinct from
ordinary API tests. Evidence is deterministic and can be archived without
timestamps, while minimal installs remain usable and honestly report their
coverage.

The bundled table is a numerical fixture, not evidence of biological validity
or performance across cohorts. Published empirical benchmark datasets and
method-specific biological acceptance criteria remain future work. Adding a
new core method to this gate requires an independent reference, an explicit
tolerance and failure/skip tests.

We rejected stored ThetaVerse outputs as the only oracle because they are not
independent. We rejected silently dropping missing optional checks because it
makes reports incomparable. We also rejected direct coordinate equality for
ordinations because sign flips are mathematically equivalent.

This adds a public namespace, report schema, exception and CLI command; it does
not change existing analysis function signatures or results.
