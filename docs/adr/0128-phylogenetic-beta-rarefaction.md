# ADR 0128: Explicit phylogenetic beta-rarefaction

## Context

The fixed-depth beta-rarefaction boundary (ADR 0127) initially covered the
common non-phylogenetic distances. external artifact framework users also expect weighted and
unweighted UniFrac, but those metrics have a stronger input contract: a
rooted feature tree, matching feature-tip identifiers, and a scikit-bio
backend. Treating a missing or mismatched tree as an ordinary distance would
produce a result that looks complete while changing the scientific question.
The high-level downstream workflow also needs to expose this diagnostic
without replacing its ordinary beta-diversity distance.

## Decision

`diversity.beta_rarefaction` accepts `metric="weighted_unifrac"` and
`metric="unweighted_unifrac"` only when `tree=` is supplied. The tree may be a
rooted Newick string/path or a scikit-bio tree object; scikit-bio is an
optional `ordination` dependency and failures are propagated. Tree tips must
match the retained feature IDs through the existing UniFrac validator.

`run_downstream` exposes a separate `beta_rarefaction_metric` and
`beta_rarefaction_tree`. The stability analysis is run on the filtered count
table before display transformation, so CLR/TSS choices cannot silently alter
the sampling draw. The ordinary `beta_metric`/PCoA path remains independent.
All UniFrac trials, manifest fields, provenance and plots use the same
auditable storage contract as the non-phylogenetic metrics. The workflow and
CLI expose `with_replacement` only as an explicit opt-in; the default remains
without-replacement hypergeometric sampling.

## Consequences

Phylogenetic depth-stability is now available from both the Python API and
`thetaverse downstream`, while missing optional backends and invalid trees
remain visible errors. Users must provide a biologically meaningful rooted
tree and install the `ordination` extra; the library does not invent a tree,
fall back to a non-phylogenetic metric, or densify an entire sparse table.
