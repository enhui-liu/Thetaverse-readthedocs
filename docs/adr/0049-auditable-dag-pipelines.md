# ADR 0049: Auditable in-process DAG pipelines

## Context

The sequential `Pipeline` contract is sufficient for a linear recipe, but a
metagenomics analysis commonly branches after one normalization step into
alpha diversity, beta diversity, differential abundance and plots. Hand-copying
`ThetaData` objects makes the branch boundary implicit and allows one analysis
to mutate another branch. A full workflow engine or distributed scheduler
would add deployment semantics that ThetaVerse cannot yet verify across
external tools.

## Decision

Add `pipeline.DAGPipeline` and the `pipeline.dag` builder. Nodes have stable
names and explicit parent names. A root receives the input object, a
single-parent node receives that parent's result, and a multi-parent node
receives a mapping keyed by parent name for an explicit merge operation. The
default `copy_input=True` isolates every node invocation. Only ancestors of the
declared outputs execute, in a deterministic lexicographic topological order;
cycles, unknown dependencies and duplicate names fail at construction.

The graph records node-level dependencies, shapes, output types and elapsed
time in `DAGTrace`, and its canonical JSON plan has a SHA-256 fingerprint.
Trusted registered-action graphs can be saved and loaded through the existing
action-only boundary; arbitrary Python function paths remain rejected. The
executor is intentionally in-process and sequential. Its node-level cache
persists only data-object results through the text serializers, leaving opaque
terminal values executable but uncached. It does not claim parallel execution,
external-tool resumability or distributed scheduling.

## Consequences

Branching analyses become explicit, inspectable and safe against accidental
shared mutation while preserving the ordinary `ThetaData`/`MuThetaData`
semantics. Output pruning avoids running an unrequested branch, and the graph
trace gives a reproducible audit of the executed subgraph, and a failed
downstream node can resume from successfully persisted ancestors. Users who
need parallel or multi-day external workflows should continue to use a
dedicated workflow engine and land validated results back into ThetaVerse.
Future work can add measured parallel/resumable backends without changing the
graph contract.
