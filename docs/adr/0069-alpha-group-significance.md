# ADR 0069: artifact-style alpha-diversity group significance

## Context

ThetaVerse already computed per-sample alpha-diversity metrics, but users had
to assemble a separate group test themselves. That left a gap in the common
external artifact framework workflow where an alpha metric is compared across metadata groups and
the pairwise evidence is inspected alongside a global test.

## Decision

Add `diversity.alpha_group_significance` and the
`statistics.alpha_group_significance` Action. The method computes one of the
existing alpha metrics, validates complete metadata and minimum group sizes,
then returns a tidy global row plus optional pairwise rows. Kruskal-Wallis with
Mann-Whitney pairwise tests is the default; one-way ANOVA with Student t-tests
is explicit. Global and pairwise q-values are corrected separately, and effect
size names identify eta-squared, rank-biserial or mean-difference estimates.
In-place calls retain the conventional alpha values in `obs`, the complete
table in `uns`, and a provenance record.

## Consequences

The alpha-diversity path now has a callable, external artifact framework-oriented group-significance
boundary that works with dense and CSR assays through the existing primitive.
The result is intentionally a transparent statistical table, not a graphical
external artifact framework artifact or a claim that every distributional assumption has been
resolved. Richer permutation designs, covariate adjustment and hierarchical
models remain separate future methods.
