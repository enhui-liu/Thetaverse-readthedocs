# ADR 0131: external artifact framework bundle downstream workflow boundary

## Context

the artifact-bundle reader assembled exact-ID external artifact framework views and retained typed
artifact evidence, but callers still had to unpack the bundle before invoking
`workflows.downstream.run_downstream`. Unpacking made it easy to pass a
different tree or to return an analysed `ThetaData` without the source
artifact manifest.

## Decision

Add the artifact-bundle workflow. It forwards ordinary downstream
arguments, injects the bundle's loaded tree when `tree_aware=True`, reuses it
for UniFrac beta-rarefaction, rejects a different tree, and returns a new
the artifact-bundle value object with the analysed assay and the original artifact references.
`tree_aware=False` remains an explicit escape for analyses that do not use
phylogeny; explicit phylogenetic and beta-rarefaction tree overrides are
rejected and the tree is still retained on the returned bundle.

## Consequences

external artifact framework studies now have one discoverable path from validated artifacts to
ThetaVerse filtering, diversity, ordination, statistics and plots. Workflow
provenance and artifact provenance stay together, while the existing
`run_downstream` API remains unchanged. This is an orchestration adapter, not
a replacement for either the IO bridge or the downstream statistical methods;
full external artifact framework action execution and distributed scheduling remain separate work.

Compatibility impact: this adds the lazy the artifact-bundle workflow module module and does not
change existing function signatures.
