# ADR 0027 — CAMI/OPAL profile-reference gate

## Context

The first biological releases exercised cohort loading, differential
abundance and cross-study prediction, but they could not detect regressions in
taxonomic-profile interchange or community reconstruction metrics. Generated
example tables would make such a test circular. Current profiler execution is
also too large, tool-specific and database-dependent to hide inside a Python
wheel.

CAMI defines a rank-aware Bioboxes profile format and publishes simulated gold
standards. OPAL evaluates actual challenge submissions against those standards
with presence and abundance metrics. Its CAMI I low-complexity example at
commit `98120c326eef08e391899e4bd3a362e0e6558b4a` contains one reference and
seven historical profiler outputs under the Apache-2.0 license.

OPAL's L1 and Bray–Curtis implementations iterate over Python set unions. The
result is mathematically stable, but process-randomized set order can alter the
last floating-point digit and therefore the byte hash of a generated table.

## Decision

ThetaVerse provides a public CAMI/Bioboxes reader and a public profile-accuracy
function. Profiles are represented as sample-by-`rank:TAXID` features and are
aligned for evaluation by explicit `(rank, taxid)` metadata. Percentages become
fractions; unclassified mass remains visible unless normalization is requested.

The `cami-i-low-profile-accuracy@1.0.0` release includes byte-identical copies
of the gold standard and seven profiler outputs, their upstream README and
license, and a metric table produced by the pinned, unmodified OPAL modules.
The maintainer builder runs that calculation in a subprocess with
`PYTHONHASHSEED=0` and serializes 17 significant digits. This makes repeated
builds byte-identical without rounding metrics to force agreement.

Runtime validation re-hashes every packaged asset, computes ThetaVerse metrics
independently and checks exact TP/FP/FN/taxon counts plus floating values within
`5e-13`. A changed-abundance negative control must fail. The external-source
check accepts a directory and verifies every one of the ten pinned upstream
files. Network fetching remains explicit, atomic and cache-scoped.

## Consequences

Parser and metric regressions are now tested against evidence that ThetaVerse
did not generate with its own implementation. The release works offline and
adds no OPAL runtime dependency. Multi-file source verification also becomes a
general benchmark capability.

The gate is not a current profiler leaderboard. It does not rerun raw reads,
databases or current software versions, and it uses one simulated community.
The historical program outputs must remain labelled as such. Raw-read
execution benchmarks, additional CAMI complexities, functional profiling and
MAG-quality references require separate releases rather than broader claims
from this one.

Compatibility impact: `read_cami_profile`, `taxonomic_profile_accuracy`,
`compare_taxonomic_profiles`, `plot_profile_accuracy`,
`load_profile_benchmark` and `validate_profile_accuracy` are new public APIs;
`visualization.profile_accuracy` is a new action. Existing cohort loader and
validation behavior is unchanged.
