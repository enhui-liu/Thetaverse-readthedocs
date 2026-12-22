# ADR 0070: Tidy artifact-style beta-diversity group significance

## Context

ThetaVerse exposed independent PERMANOVA, ANOSIM and PERMDISP primitives, but
users still had to write their own pairwise loops, p-value correction and
result bookkeeping. That made the beta-diversity path less composable than the
external artifact framework group-significance workflow.

## Decision

Add `diversity.beta_group_significance` and the
`statistics.beta_group_significance` Action. The function validates an
explicit distance matrix and complete groups, runs one global test plus
optional two-group subsets, and returns a tidy table with sample sizes,
statistics, p/q-values, significance flags and method-specific effect sizes.
Pairwise p-values use Benjamini-Hochberg correction. The selected PERMDISP
centre (`centroid` or `median`) is retained in both the table and provenance.
An optional `strata_key` restricts permutations to exchangeability blocks and
is retained in every result row and provenance record.
For PERMANOVA, additive nuisance metadata can be supplied as
`covariates=("age", "batch")` or through the restricted formula grammar
`"group ~ age + batch"`. Numeric columns remain continuous and categorical
columns use deterministic treatment coding. The group term is evaluated with
Gower sums of squares after the reduced nuisance model, and Freedman--Lane
residual permutations (also restricted by `strata_key` when present) provide
the null distribution. The result records total/group/covariate sums of
squares, model rank, degrees of freedom, total R² and partial R².

## Consequences

Distance-based significance is now a single discoverable method suitable for
notebooks, actions and reports, while the underlying named primitives remain
available. The additive partial model closes the common batch/age adjustment
case without evaluating arbitrary Python formulas. It does not claim exact
adonis2/diversity-plugin parity for interaction terms, every negative-eigenvalue
correction or all backend-specific permutation designs.

The implementation deliberately keeps ANOSIM and PERMDISP as unadjusted
diagnostics: accepting a nuisance argument for those rank/dispersion tests
would imply a model that is not actually fitted.
