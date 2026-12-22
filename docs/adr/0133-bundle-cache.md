# ADR 0133: Content-addressed caching for external artifact framework bundles

## Context

The external artifact framework bundle boundary now has a checksum-verified directory format, but
`Pipeline.run_cached` and `DAGPipeline.run_cached` still treated bundles as
opaque Python values. That forced repeated downstream analyses even when the
same typed archives and assay state had already been processed, weakening the
reproducibility benefit of the callable operator protocol.

## Decision

Treat the artifact-bundle value object as a cacheable data container. Its cache identity includes
the canonical assay state, the loaded-tree flag, and every external artifact's
semantic ID, path, metadata and verified content digest. Cache entries use the
`.tvq2bundle` serializer. A cache hit inspects the bundle manifest and restores
a loaded tree only when the saved bundle recorded one, using the original tree
artifact through the official external artifact framework bridge. Bundles with unverified external
artifacts fail closed before a cache key is created.

## Consequences

Sequential and DAG caches can now resume external artifact framework study analyses and preserve
their typed evidence without pickle or archive duplication. Changing an
artifact or its integrity record invalidates the cache deterministically.
Tree-aware cache hits still require the official artifact/scikit-bio environment;
the SDK-free bundle load remains available when the tree is not needed.

Compatibility impact: existing cache schemas and entries remain readable;
the artifact-bundle value object adds a new supported result type and cache payload path.
