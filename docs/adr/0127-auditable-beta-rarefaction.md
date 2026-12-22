# ADR 0127: Auditable beta-rarefaction stability

* Date: 2026-09-01
* Status: Accepted

## Context

ThetaVerse could calculate one beta-distance matrix and PCoA, but a single
rarefied draw did not reveal whether the sample geometry or clustering was
stable at the chosen sequencing depth. Reusing the historical multinomial
alpha-rarefaction implementation would also have mislabeled sampling with
replacement as ordinary rarefaction.

The external artifact framework's documented `beta-rarefaction` action repeats rarefaction at one
depth, visualizes jackknifed PCoA, reports correlations among trial distance
matrices and calculates internal-node support against an arbitrary reference
trial. It exposes UPGMA or neighbor joining and Pearson or Spearman
correlation:


That public contract is the compatibility target. ThetaVerse additionally
needs labelled Python evidence that survives persistence and can be audited
without extracting a visualization archive.

## Decision

Add `diversity.beta_rarefaction` as a fixed-depth repeated analysis over strict
finite, non-negative integer counts. Use multivariate-hypergeometric sampling
without replacement by default and keep multinomial sampling only behind
`with_replacement=True`. Dense and CSR paths draw from each sample's non-zero
support; the CSR feature table is not materialized.

For every trial, compute an existing ThetaVerse beta metric and PCoA. Align
all non-reference coordinates to trial one using orthogonal Procrustes
rotation and translation, without scaling. Retain every distance matrix,
coordinate trial and variance series, plus their labelled mean and empirical
component-wise uncertainty. Compute Pearson or Spearman correlation over the
upper triangle of each pair of distance matrices. A constant input leaves the
correlation as `NaN`; it is not converted to zero or one.

For UPGMA, use SciPy average linkage. Trial one defines the rooted reference
clades and all remaining trials determine exact clade support. For neighbor
joining, require scikit-bio's real `nj` implementation and compare canonical
unrooted bipartitions. Never substitute UPGMA when the optional NJ dependency
is unavailable. Store the annotated reference Newick string, a normalized
support table and the UPGMA linkage table where applicable.

Add one three-panel Matplotlib/Plotly visual contract: aligned PCoA uncertainty,
the complete trial-correlation heatmap and base-tree support. Both backends,
PlotSpec, CLI, Action and Gallery surfaces consume persisted evidence through
one shared validator; rendering never reruns the analysis.

## Consequences

- Sampling sensitivity is inspectable at the distance, ordination and
  clustering levels instead of being summarized by one arbitrary draw.
- The first trial is explicitly arbitrary. Support describes reproducibility
  across the remaining trials, not phylogenetic confidence or a hypothesis
  test.
- Procrustes alignment removes arbitrary PCoA rotations/reflections but does
  not rescale trials. Component-wise intervals are descriptive marginal
  summaries and do not define multivariate confidence regions.
- Persisting all repeated distance matrices costs
  `iterations × samples²` storage. This is deliberate audit evidence; the
  feature tables for each draw are not stored.
- ThetaVerse's current dependency-light beta metric set remains
  non-phylogenetic. UniFrac beta rarefaction requires a future explicit tree-
  aligned contract rather than an inferred or hidden phylogeny.
- Neighbor joining remains optional and fails with a named dependency error;
  UPGMA is the dependency-light default.

Compatibility impact: all Python, Action, PlotSpec and CLI entries are
additive. No existing result key changes. The new default follows ordinary
without-replacement rarefaction and provenance distinguishes explicit
replacement sampling.
