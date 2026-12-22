# ADR 0109: Explicit PERMANOVA group-by-metadata interactions

## Context

The beta-diversity API supported additive nuisance columns, but longitudinal
and stratified metagenomics studies also need to ask whether a group effect
changes with a measured metadata variable. Accepting arbitrary formula
expressions would make the design difficult to audit and would risk silently
evaluating code-like input.

## Decision

Add a keyword-only `interaction` parameter to `diversity.permanova` and
`diversity.beta_group_significance`. It names exactly one observed metadata column
and tests the `group_key × interaction` term. Numeric metadata remain
continuous; categorical metadata use deterministic treatment coding. The
reduced design contains the intercept, additive nuisance columns, both main
effects and the group contrasts. The full design adds all products of group
and interaction treatment-coded columns. Gower sums of squares and
Freedman--Lane residual permutations provide the term statistic and null
distribution, with `strata_key` continuing to constrain exchangeability.

Results retain `tested_term`, `df_interaction`, `interaction_ss`,
`interaction_main_ss` and `interaction_partial_r_squared`; existing
group/covariate fields remain available for compatibility. The same boundary
is exposed by the downstream Python workflow and `--permanova-interaction`.
ANOSIM, PERMDISP and arbitrary formula expressions remain explicitly
unsupported for interactions.

## Consequences

The common group-by-time and group-by-batch hypotheses are now expressible in
the shared Python/Action/CLI grammar without a formula-evaluation dependency.
Rank-deficient, missing or constant metadata fail closed. This is a bounded
interaction model, not a claim of full `adonis2` formula parity or of
backend-specific negative-eigenvalue corrections.
