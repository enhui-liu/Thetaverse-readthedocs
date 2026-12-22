# ADR 0074: Strict external artifact framework sample-metadata attachment

## Context

external artifact framework sample metadata is a TSV boundary separate from `.qza` artifacts.
ThetaVerse already parsed its reserved ID/type rows, but users still had to
assign the resulting frame to `obs` themselves. That made it easy to align by
position or to overwrite an existing covariate accidentally, which conflicts
with the explicit sample-axis contracts used by the external artifact framework and AnnData/MuData
workflows.

## Decision

Add the metadata attachment helper. It accepts a parsed DataFrame or a metadata
TSV path, normalizes and validates unique sample IDs, and reorders values to
the target assay or project sample axis. The default `join="exact"` requires
identical ID sets; `join="left"` is an explicit opt-in for metadata tables
containing extra samples while still rejecting missing target IDs. Selected
columns and column collisions are checked, with replacement requiring
`overwrite=True`. The operation copies by default, supports `copy=False`, and
records source path, declared external artifact types, join policy and row counts in
provenance. A `MuThetaData` target receives project-level
`sample_metadata`; broadcasting to assays remains an explicit follow-up.

## Consequences

external artifact framework metadata can now enter a native ThetaData assay or MuThetaData project
through one auditable, replayable boundary while preserving the existing parser
and writer. The attachment is intentionally not a `.qza` creator and does not
invent external artifact framework provenance; official SDK artifact operations remain in the
separate external artifact framework bridge.
