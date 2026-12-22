# ADR 0099: Accessible grouped distributions for explicit feature-set scores

## Context

`ml.score_features` stores a sample-indexed score table for named taxon,
marker or pathway sets. A table alone is difficult to audit in a report: a
reader cannot quickly see the sample distribution, group separation or the
direction of a target-minus-control contrast. Existing abundance and dot-plot
sections are not interchangeable because a feature-set score may be centred
around zero and may combine several source features.

## Decision

Add `pl.plot_feature_scores` (short alias `pl.feature_scores`) and register it
as `visualization.feature_scores`. The visualizer:

- reads only the persisted `uns[key]` score table and requires an exact sample
  index match with `tdata.obs_names`;
- supports stable score-column selection and an optional metadata grouping;
- draws one distribution per score/group, overlays every finite sample point
  with deterministic jitter, and adds a zero reference line;
- encodes groups redundantly with colour, marker shape and hatch pattern; and
- is serialisable through `PlotSpec`, covered by Action conformance and shipped
  with a data-table-backed accessible SVG gallery case. The self-contained HTML
  report automatically embeds this figure when persisted scores are present,
  keeping the analysis-to-report path complete.

Non-finite or misaligned tables are rejected. The plot does not infer a
control set or perform a statistical test; inference remains the responsibility
of the scoring or differential-analysis section.

## Consequences

Score results now have a direct, report-ready visual section that makes
direction and per-sample heterogeneity visible while preserving a machine
readable table. Deterministic rendering improves gallery fingerprints and
reproducibility. The grouped box/point layout can become crowded with many
score sets or levels; callers should select a focused subset for publication.
Interactive and multi-panel backends remain future work.
