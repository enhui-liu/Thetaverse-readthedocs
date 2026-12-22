# ADR 0089: Explicit MIMAG marker-evidence screen

## Context

ThetaVerse already screened MAGs with completeness and contamination, but
those two CheckM-style markers cannot establish the high-quality MIMAG claim.
The high-quality concept also requires separate 5S/16S/23S rRNA evidence,
tRNA count and strain-heterogeneity evidence. Calling a MAG high quality when
those columns are absent would make a useful triage plot scientifically
misleading.

## Decision

Amended 2026-12-05.

Add `mag.summarize_mimag_quality`, the `quality.mimag_screen` Action and the
`pl.mimag_quality`/`visualization.mimag_quality` section. The
screen accepts explicit marker columns and returns nullable marker fields,
`mimag_high_status` (`pass`, `fail` or `insufficient_evidence`),
`mimag_high_evidence` and `mimag_quality_tier`. Missing marker values can never
produce a high-quality evidence call. Completeness/contamination-only rows
remain available as `medium-screen` or `low-screen`; no MIMAG certification
label is emitted.

The default thresholds are 90% completeness, 5% contamination, 18 tRNAs and
10% maximum strain heterogeneity. Thresholds and resolved source columns are
retained in DataFrame attributes so a result can be reviewed or exported.
The existing `summarize_mag_quality` contract and canonical `read_mag_quality`
reader remain unchanged. Path-based `summarize_mimag_quality` calls use the
marker-aware `read_mimag_quality` reader, which preserves recognized rRNA, tRNA
and strain-heterogeneity columns while leaving absent markers missing. Explicit
marker column names must exist. CheckM `bin_stats_ext` is not inspected for
marker keys because its dictionary schema is not a stable marker contract.

## Consequences

MAG quality triage now has an explicit, composable and discoverable evidence
boundary that is safe for pipelines and reports. The action cites the original
MIMAG specification and has real DataFrame execution plus malformed-input
tests. This is still not a full certification: marker identity, strain
heterogeneity measurement and other MIMAG metadata must be supplied by a
validated upstream tool and independently reviewed.

## Rejected

Inferring rRNA/tRNA presence from genome completeness or accepting one
aggregate “quality score” was rejected because it would silently turn a
marker-quality heuristic into a biological certification claim.
