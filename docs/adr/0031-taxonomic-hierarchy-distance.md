# ADR 0031: Taxonomic hierarchy distance must expose filtering and global scope

## Context

Rank-wise precision and recall do not measure how far an incorrect assignment
moves through the taxonomy. AMBER therefore reports a weighted UniFrac value
for taxonomic binning, but that value is global over its legacy eight-rank CAMI
tree and is repeated on every rank row. It can exceed one. Treating it as a
bounded per-rank score, or drawing those repetitions as a rank trajectory,
would misrepresent the result.

AMBER's `--filter 1` protocol also changes more than presentation. Within each
rank it orders predicted taxa by assigned base-pair mass and excludes the
lowest cumulative tail up to 1%. Filtered taxa must remain inspectable: deleting
them from returned evidence would make the filtered aggregate impossible to
audit and could hide how assigned coverage changed.

## Decision

`taxonomic_binning_accuracy` accepts an explicit
`tail_filter_percentage` in `[0, 100)`, defaulting to zero. The filter is
calculated independently at every rank from predicted assigned base pairs,
using the same cumulative-boundary rule as AMBER. Per-taxon and confusion rows
retain a boolean `filtered` field. Summary metrics and assigned counts use only
the effective unfiltered prediction, while reference denominators are retained.

The evaluator computes `unifrac_bp` and `unifrac_seq` on the complete ordered
backbone from superkingdom through strain, even when the caller asks to return
only selected ranks. Reference and cumulative true-positive prediction masses
are converted to exclusive normalized profiles. Their earth-mover distance is
then accumulated over unit rank edges; a missing intermediate rank contributes
the number of skipped rank edges. This is AMBER's taxonomic-binning definition,
not the user-tree community UniFrac exposed separately by
`thetaverse.phylogeny.unifrac`.

The global distance is repeated on every requested rank summary row so each
row remains compatible with the official wide table. A dedicated
`taxonomic_binning_hierarchy` visualizer verifies that all repetitions agree,
collapses them to one point per classifier/sample/filter protocol, declares
lower-is-better direction and does not impose a `[0, 1]` axis.

The pinned CAMI II external gate evaluates five historical classifiers twice:
unfiltered and with a 1% predicted-tail filter. It compares all 28 AMBER
metrics in each protocol, including both global distances, for 56
floating-point comparisons at `5e-13`; eight unfiltered integer counts are
also exact. The packaged table contains numeric evidence only. AMBER, the CAMI
assignments and the NCBI snapshot remain external.

## Consequences

Callers can reproduce AMBER's filter without losing the excluded facts and can
compare hierarchy distance independently of rank coverage. Restricting
`ranks=("species",)` changes only returned rows, not the global distance.
Filtering is explicit in the summary, so unfiltered and filtered results cannot
be merged accidentally without a visible key.

The evaluator always calculates the eight-rank backbone, which costs more than
evaluating one requested rank. It also preserves AMBER's specialized
true-positive-profile semantics for parity; it must not be described as a
general phylogenetic community distance. The visualizer rejects negative,
non-finite or rank-inconsistent input rather than guessing its meaning.

Rejected alternatives were: normalizing the distance to `[0, 1]` (not AMBER
parity), deriving it only from requested ranks (scope-dependent result),
filtering by sequence count (different protocol), dropping filtered evidence
(not auditable), and adding the value to the rank-trajectory plot (falsely
suggests rank-specific measurements).

Compatibility impact: two existing evaluators gain one optional keyword with
an unchanged unfiltered default. Two plotting symbols and one namespaced
visualization action are added; no stable symbol is removed.
