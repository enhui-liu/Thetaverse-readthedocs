# ADR 0126: Auditable without-replacement alpha rarefaction

* Date: 2026-09-01
* Status: Accepted

## Context

The original `diversity.rarefaction_curve` called `Generator.multinomial`, which is
sampling with replacement, while presenting the result as ordinary
rarefaction. It also silently rounded fractional abundance tables, averaged
away every repeated draw, restricted all explicit depths to the shallowest
sample, and had no Plotly renderer. Those choices could make a bootstrap look
like the default artifact/scikit-bio operation and left too little evidence to
audit an uncertainty band.

The external artifact framework's `alpha-rarefaction` action computes repeated alpha metrics over a
depth grid, while scikit-bio's `subsample_counts` defaults to
`replace=False`. Both make the no-replacement boundary explicit:

- <https://scikit.bio/docs/latest/generated/skbio.stats.subsample_counts.html>

## Decision

Use NumPy's multivariate-hypergeometric draw for the dependency-light default,
operating only on each row's non-zero support for both dense and CSR inputs.
Keep the previous multinomial behavior only behind
`with_replacement=True`. Reject non-finite, negative and fractional counts
instead of coercing them.

Allow one or several of ThetaVerse's six dependency-light alpha metrics.
Persist one summary row per sample/depth/metric, every individual iteration,
and a JSON-safe manifest containing the sampling mode, seed, interval level,
depth grid and eligible sample count at each depth. Explicit grids may extend
to the deepest sample; shallow samples simply stop contributing above their
library size.

Make the rarefaction visualizer select a metric explicitly when the result is
multi-metric. It may draw sample trajectories or group means with SD or
central empirical bands. Matplotlib and Plotly use one shared validation and
aggregation helper, and the plot CLI exposes the same selection.

## Consequences

- The default now matches ordinary rarefaction rather than a multinomial
  approximation, and CSR tables never cross the dense feature-table boundary.
- Every displayed interval has inspectable iteration evidence and sampling
  metadata; a figure does not recompute or change the scientific result.
- Results from the old default and the corrected default intentionally differ.
  Reproduce the historical behavior explicitly with
  `with_replacement=True`; provenance distinguishes both modes.
- Storing every metric value increases `uns` size by
  samples × eligible depths × iterations × metrics. It does not store every
  rarefied feature table, which would be substantially larger; the source
  counts, seed and manifest retain the reconstruction boundary.
- Group bands are descriptive distributions of eligible sample values, not
  hypothesis tests. Alpha rarefaction remains a depth-sufficiency diagnostic,
  not justification for rarefied differential-abundance modelling.

Compatibility impact: the historical summary columns remain, new columns and
`uns` keys are additive, `metric` now accepts a sequence, and the default
sampling result changes to correct the previously mislabeled behavior.
