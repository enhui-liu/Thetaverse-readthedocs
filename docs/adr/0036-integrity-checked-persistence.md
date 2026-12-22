# ADR 0036: Integrity-checked plain-text persistence

- Status: accepted
- Date: 2026-08-29

## Context

ThetaVerse saves are intentionally portable directories of TSV files and a
JSON manifest. That makes them inspectable, but a truncated network copy or an
edited table could still be parsed successfully when its shape remained the
same. A project-level provenance record alone cannot establish that the bytes
used for an analysis are the bytes that were saved.

## Decision

`save_tdata` and `save_mtdata` add an optional-format-v1 `integrity` object to
their manifest. It records SHA-256 and byte count for every payload file; a
project index also covers nested assay manifests and tables. `load_tdata` and
`load_mtdata` verify every declared entry before parsing any table and raise a
`ParserError` on malformed paths, missing files, or digest/size mismatch.

The manifest itself is excluded to avoid a circular digest. Relative POSIX
paths are validated beneath the save root. The existing bare-slug nested assay
layout remains an accepted path alias. Manifests without `integrity` are
treated as legacy, unverified saves so users can load and re-save them as a
controlled migration step. Public `migrate_tdata` and `migrate_mtdata`
helpers make that rewrite explicit: they load through the normal parser and
atomically write a current suffixed copy, or require `overwrite=True` for an
in-place upgrade.

## Consequences

**Good.** Corruption and accidental edits fail closed before analysis, and the
index is portable across operating systems. No pickle or external database is
introduced, and hashing streams files in chunks rather than duplicating their
memory footprint.

**Costs.** Loading a new save reads each payload once for hashing and again for
parsing. Hashes are not signatures: users who need authenticity still need a
trusted transport or a separately signed manifest.

**Compatibility.** The storage format version remains readable at version 1;
the new field is optional for old manifests. New files retain the existing
suffixes and nested layout.

**Rejected.** Hashing only `X.tsv` would leave annotations and derived fields
unprotected. Hashing the manifest itself would be circular without a separate
signature envelope and would not address payload edits on its own.
