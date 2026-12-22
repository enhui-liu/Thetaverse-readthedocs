# ADR 0051: Strict external artifact framework sample-metadata text bridge

## Context

external artifact framework sample metadata is normally supplied as a tab-separated text file,
while ThetaVerse's artifact bridge intentionally uses the official SDK only
for `.qza` archives. The generic pandas reader accepted the file as ordinary
TSV but did not enforce the reserved `#SampleID` header or interpret the
optional `#q2:types` declaration. A malformed metadata file could therefore
enter a project with different typing or row semantics from external artifact framework.

## Decision

Add the metadata text reader and the metadata text writer as an SDK-free
text-format bridge. The reader accepts the external artifact framework's valid ID headers, validates
unique non-empty sample IDs and row widths, accepts UTF-8 BOMs and comments,
and strictly coerces declared categorical and numeric columns. The
writer emits the reserved header and, when fields are present, the type row;
it infers or restores types, validates finite
numeric values and IDs, appends `.tsv` when needed, and atomically replaces a
destination only with explicit `overwrite=True`.

The bridge returns an ordinary pandas `DataFrame`; it records no external artifact framework
provenance and never treats metadata text as a semantic `.qza` artifact. The
official external artifact framework SDK remains the boundary for artifact validation and archive
provenance.

## Consequences

external artifact framework metadata can enter `MuThetaData.obs` and round-trip without installing
external artifact framework, while malformed declarations fail before analysis. Type declarations
are retained in `DataFrame.attrs` for subsequent writes, and the same explicit
sample-ID contract used by external artifact framework result attachments remains visible.

This is intentionally not a replacement for the SDK's metadata validation
plugins: future external artifact framework types or metadata-specific semantic checks must be
added explicitly rather than silently accepted as arbitrary columns.
