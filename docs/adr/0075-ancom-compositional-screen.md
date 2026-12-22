# ADR 0075: Auditable ANCOM compositional screen

## Context

ThetaVerse had CLR contrasts, count-aware GLM screens and hurdle diagnostics,
but no direct equivalent of the external artifact framework composition plugin's ANCOM visualizer.
The original ANCOM method tests feature log-ratios rather than treating each
taxon as an independent absolute response. Its zero requirement and W-cutoff
heuristic are important scientific choices, so a convenience alias without
those decisions would be misleading.

## Decision

Add `differential.ancom` and the `statistics.ancom` Action. It computes all pairwise
feature log-ratio tests across every non-missing level of an `obs` grouping,
applies row-wise Holm (or BH) correction, and derives W/significance using the
published tau/theta heuristic. A positive pseudocount is mandatory when zeros
are present; `"auto"` uses half the smallest positive value. In-place calls
store the primary W table, raw/adjusted pairwise matrices and transformed
group percentiles, together with parameters and provenance. `pl.ancom`,
PlotSpec and the CLI use both colour and hatching for the significance cue.

The method is labelled original ANCOM and does not claim ANCOM-BC bias
correction, covariate adjustment or zero-inflated modelling.

## Consequences

artifact/scikit-bio-style compositional screening is now available in a native,
replayable ThetaData workflow and can be independently compared on the same
positive table. Pairwise evidence prevents a W value from becoming an
uninspectable binary result. The implementation has an O(features²) test
boundary and uses a dense matrix for log-ratio computation; very large tables
should be filtered or analysed with a dedicated bias-corrected backend.
