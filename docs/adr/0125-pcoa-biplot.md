# ADR 0125: Strict feature-aligned PCoA biplots

* Date: 2026-09-01
* Status: Accepted

## Context

ThetaVerse could display PCoA sample coordinates but could not show which
measured features were aligned with those axes. Drawing arrows from arbitrary
correlations inside a plot would create an unaudited result and could diverge
from the biplot semantics used by external artifact framework and scikit-bio. A trustworthy
implementation also has to preserve feature identity, sample alignment and
the eigenvalues of the exact source PCoA while working on dense and CSR
tables.

## Decision

Add `ordination.pcoa_biplot` as an analysis step, separate from rendering. It accepts
only a non-negative, finite relative-frequency table whose rows close to one,
the exact sample-aligned coordinates in `obsm`, and their matching non-negative
eigenvalues in `uns`. It applies the Legendre projection implemented by
scikit-bio: standardize the sample coordinates, compute feature-coordinate
cross-products, and scale positive axes by the inverse square root of their
eigenvalues. Dense and CSR paths share this formula; the sparse path does not
materialize the feature table.

Store the feature-aligned scores in `varm["pcoa_biplot"]` and source evidence
in `uns["pcoa_biplot_metadata"]`. Add one visualizer that reads—never
recomputes—those scores, ranks visible features by projected norm, and uses the
same deterministic selection and arrow scale in Matplotlib and Plotly for two
or three components. Expose the analysis and visualizer as typed Actions and
through PlotSpec and the plot CLI.

Reject implicit count normalization, positional sample reordering, missing or
mismatched eigenvalues, and plot-only pseudo-loadings. Direct numerical parity
with the official scikit-bio implementation is part of the test boundary.

## Consequences

- Feature arrows are persisted, slice-aligned and reviewable independently of
  the figure; saving or replaying a plot cannot change their scientific basis.
- artifact-style biplot semantics are available without requiring scikit-bio at
  runtime, while the optional reference test detects numerical drift.
- Users must retain the exact relative-frequency table used to construct the
  distance matrix. ThetaVerse deliberately cannot prove from values alone
  that two separately created tables have the same analytical history.
- Biplot arrows are descriptive projections. They are not differential-
  abundance estimates, hypothesis tests or causal effects, and visual sample
  separation still requires independent PERMANOVA/PERMDISP evidence.

Compatibility impact: this adds result keys, Actions, plotting aliases and CLI
options without changing existing defaults or stored objects.
