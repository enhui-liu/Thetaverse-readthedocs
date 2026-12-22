# ADR 0145: Observation-chunked alpha diversity

* Status: accepted
* Date: 2026-09-01

## Context

Alpha diversity is a common first diagnostic in external artifact framework and ThetaVerse-native
workflows, but the old `diversity.alpha_diversity` implementation read the complete
dense table before calculating even a per-sample metric. That is an avoidable
memory spike for backed tables and does not match the row-iterator contract
already exposed by `ThetaData` and `SparseThetaData`.

## Decision

`diversity.alpha_diversity` accepts an optional positive `chunk_size`. With that
argument, it consumes observation blocks through `chunked_X`, validates each
block for finite, non-negative abundances, reduces the selected metrics, and
retains only the small per-metric vectors needed for the final sample-aligned
table. Native CSR blocks stay sparse; dense blocks are converted only one
observation window at a time. The default `chunk_size=None` path remains
available for callers that already hold a manageable table.

The chunk size is recorded in provenance. Both execution paths use the same
metric definitions and therefore must produce numerically equivalent values
and identical sample order. Invalid chunk sizes, missing values, infinities and
negative abundances fail before a result is stored.

## Consequences

* Wide or mmap-backed assays can calculate Shannon, Simpson, inverse Simpson,
  Chao1, observed richness and Pielou evenness with bounded observation-window
  working memory.
* The feature table itself is not made fully lazy: a dense `DataFrame` may
  already be resident, and the result vectors necessarily scale with the
  number of samples. Fully lazy layers and distributed reductions remain
  separate roadmap items.
* The explicit boundary is reusable from the `diversity.alpha_diversity`
  Action because its parameter schema is derived from the callable; trusted
  plans can replay the same chunk size and provenance.
