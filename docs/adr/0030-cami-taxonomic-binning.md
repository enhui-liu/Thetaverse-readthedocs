# ADR 0030: Taxonomic binning needs a pinned taxonomy and rank-complete evidence

## Context

A contig-level `TAXID` is not independently interpretable. Precision at genus
or species depends on the exact NCBI parent graph, merged identifiers and the
definition of strain. Real CAMI II outputs also use both omitted rows and
non-positive sentinels (`0`, `-2`) for unclassified contigs. Treating those as
taxa, using a current taxonomy against a historical prediction, or reporting
only assigned contigs can all inflate apparent performance.

AMBER 2.0.8 is the challenge reference, but importing its GPL-3.0 code at
runtime would couple ThetaVerse to a plotting-heavy implementation and still
would not make the metric evidence auditable through the Python API. Its rank
loop also omits a rank that does not occur in a prediction; that makes a
missing strain row visually indistinguishable from a failed evaluation.

## Decision

ThetaVerse uses three independent contracts:

1. CAMI taxonomic assignments round-trip through a canonical table with
   nullable unsigned taxids. Non-positive integer sentinels become explicit
   unclassified rows and their original values are counted in metadata.
2. `NcbiTaxonomy` resolves current/merged taxids through an immutable graph.
   Official archives are read member-by-member without extraction. Parent and
   cycle validation is mandatory; compact numeric/categorical arrays keep the
   1,688,963-node CAMI snapshot at about 138 MiB peak for taxonomy-only load.
   A strain is the closest no-rank descendant beneath a species, matching the
   pinned reference semantics without turning deeper isolate nodes into new
   strains.
3. `taxonomic_binning_accuracy` returns a rank summary, union-of-taxa TP/FP/FN
   table and predicted-by-true confusion table. Omitted rows reduce recall and
   assigned fraction. Unknown sequences and taxids are errors unless separate
   explicit ignore policies are selected. A rank absent from a prediction is
   still emitted as zero evidence.

The external benchmark pins the CAMI II Mouse Gut Toy gold standard, five
classifier files and the 2018-02-26 taxonomy by size and SHA-256. A maintainer
builder runs AMBER commit `f8b3a601043d13fc4227d5691c13561eb4490e50` and
packages generated numeric facts only. The initial runtime validation matched
26 rank metrics and eight counts on all 39 common tool/rank rows; the sole
extra ThetaVerse row is a declared PhyloPythiaS+ strain omission in AMBER.

The registered visualizer plots correctness and assigned mass together. A
missing row uses an `x`; a genuine zero uses the classifier marker. This keeps
coverage failure from being hidden by line interpolation or a high precision
among a small assigned subset.

## Consequences

The scientific result is pure pandas/numpy evidence and composes with the same
action, `PlotSpec`, gallery and benchmark machinery as other ThetaVerse tools.
The runtime does not depend on AMBER, Bokeh or PyArrow. Full external validation
still reads 141 MiB and takes roughly two minutes; it is an explicit external
gate rather than an ordinary unit test.

Scientific-name loading is optional because retaining 1.69 million labels is
unnecessary for metric calculation. Macro SEM is missing for a single taxon,
not reported as a false zero. This decision deliberately left reusable tail
filtering and hierarchy-weighted UniFrac unspecified; those contracts and
their independent parity evidence are added by {doc}`0031-taxonomic-hierarchy-distance`.

Rejected alternatives were: using the latest NCBI taxonomy (not reproducible),
silently dropping unknown taxids (can inflate coverage), interpreting `0` as a
taxon (false biology), extracting arbitrary archive paths (unsafe), copying
AMBER code (license and coupling cost), and hiding absent prediction ranks
(misleading completeness).

Compatibility impact: new public symbols are added under `io`, `tl`, `pl` and
`benchmarks`; `visualization.taxonomic_binning_accuracy` is a new action. No
existing symbol is removed or changed.
