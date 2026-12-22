# ADR 0035: MAG marker-quality screen and evidence boundary

- Status: accepted
- Date: 2026-08-29
- Deciders: ThetaVerse maintainers

## Context

MAG workflows commonly expose completeness, contamination and assembled size
from CheckM or CheckM2. A single table is useful for triage, but those two
marker statistics do not establish the complete MIMAG quality standard (which
also depends on rRNA/tRNA and other evidence). The gallery must therefore show
what is verified without turning a quality screen into a biological claim.

## Decision

1. `mag.summarize_mag_quality` accepts a normalized or CheckM/CheckM2-like
   table, rejects empty/duplicate/non-finite/out-of-range records, and returns
   explicit `high-screen`, `medium-screen` and `low-screen` tiers. Thresholds
   default to 90/5 and 50/10 percent and are recorded in DataFrame attrs.
2. `pl.mag_quality` and `PlotSpec("mag_quality")` keep every MAG visible,
   encode tiers with both colour and marker shape, optionally encode genome
   size by marker area, and state on the figure that this is not MIMAG
   certification.
3. The built-in CheckM2 example uses the three v1.1.0 testrun expected values
   published in the pinned upstream README. Its table carries the upstream
   URL, commit and `source-anchored expectation; not locally executed` status.
   It is rendering/parser evidence, not a local CheckM2/database smoke test or
   a claim about current MAG quality.

## Consequences

The MAG quality path is useful in notebooks, reports and action-first gallery
builds while remaining honest about its evidence. Future MIMAG-aware support
must add independent marker-gene/rRNA/tRNA and strain-heterogeneity inputs
before introducing a certification label; it must not silently reinterpret
these screen tiers.
