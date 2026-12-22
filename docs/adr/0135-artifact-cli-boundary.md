# ADR 0135: Thin external artifact framework artifact and bundle CLI

## Context

ThetaVerse already had an official-SDK external artifact framework bridge and a portable
the artifact-bundle value object, but users could only access those boundaries from Python. A
separate archive parser or a CLI that guessed from `.qza`/`.qzv` suffixes would
break the external artifact framework's semantic and integrity guarantees.

## Decision

Add the lazy the dedicated artifact CLI command command with four operations:

* `inspect` validates one `.qza` or `.qzv` through the official SDK and prints
  its typed, checksum-backed identity;
* `export` delegates extraction to the official SDK with atomic overwrite
  handling;
* `bundle-create` composes a feature table, optional metadata and exact-ID
  typed views into the bundle save helper;
* `bundle-inspect` loads the serialisable bundle manifest without the SDK and
  offers explicit artifact verification or tree reload.

Repeated alpha, distance and PCoA inputs use `KEY=PATH` so multiple outputs
retain stable names. Missing optional dependencies return a non-zero error;
there is no fake or dry-run artifact result.

## Consequences

The external artifact framework interoperability layer is available to shell-based and notebook
workflows through one documented entry point, while the Python bridge remains
the source of semantic validation and exact-ID attachment. The CLI is a thin
adapter rather than a second workflow implementation, so new artifact families
must first gain an official bridge boundary. Generic ZIP inspection,
implicit-type inference, and automatic archive copying remain deliberately
unsupported.

This is an additive CLI change; existing commands, Python signatures, bundle
format and pipeline schemas are unchanged.
