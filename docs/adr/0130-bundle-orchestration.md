# ADR 0130: Typed multi-artifact external artifact framework study bundles

## Context

ThetaVerse already had individual official-API bridges for external artifact framework feature
tables, taxonomy, sequences, phylogenies, alpha diversity, distances and PCoA
results.  A core-metrics study still required callers to load each archive,
perform the joins and register the source files themselves.  That left room
for a taxonomy or ordination from a different cohort to be attached by
position, and there was no single serialisable record of which artifacts made
up a study.

## Decision

Add the artifact-bundle reader and the immutable the artifact-bundle value object value object.
The required feature table is loaded through `read_qza`; optional views use
the existing exact-ID attachment helpers.  Every `.qza` path is inspected via
the official SDK and retained as a typed `Artifact` under a stable role key.
The loaded phylogeny is kept on `bundle.tree`, never inserted into
`ThetaData.uns`; `to_dict()` therefore remains JSON-safe and `to_project()`
registers the references in a `MuThetaData` without pretending that the tree
payload is serialisable.  Alpha, distance and PCoA inputs accept either one
view or a mapping of destination keys to views, preserving all outputs of a
external artifact framework core-metrics action instead of forcing callers to build several
partially overlapping bundles.

## Consequences

The common external artifact framework study assembly is one discoverable, provenance-backed API,
and callers can pass `bundle.tree` directly to Faith's PD or UniFrac.  The
required table still crosses the official external artifact framework environment boundary, while
tests can exercise orchestration with in-memory views and mocked SDK calls.
Unsupported external artifact framework artifact families, archive writing for a whole bundle and
distributed execution remain deliberately outside this API.

Compatibility impact: this adds two public `thetaverse.io` names and does not
change the signatures or persistence schema of existing readers.
