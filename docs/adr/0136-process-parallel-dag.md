# ADR 0136: Explicit spawned-process DAG execution

## Status

Accepted — 2026-09-01

## Context

ThetaVerse DAGs already have a deterministic serial runner and an opt-in
thread scheduler. Some CPU-bound Python extensions do not release the GIL, so
threads cannot improve throughput. The ecosystem roadmap therefore calls for
an explicit process boundary, but scientific plans must not silently import
arbitrary callables or inherit open file handles from a parent process.

## Decision

`DAGPipeline.run_parallel` accepts `backend="process"` in addition to its
default `"thread"`. The process scheduler:

- uses a spawned `ProcessPoolExecutor`,
- requires the graph's default `copy_input=True` isolation,
- reconstructs every node from its registered-action JSON configuration, and
- checks that the input and runtime keyword arguments are pickleable before
  workers are created.

Node outputs and exceptions cross the normal `Future` boundary; traces retain
the same deterministic topological order as serial and thread execution. A
raw `FunctionOperator` or closure is rejected because accepting an arbitrary
function import path in a worker would weaken the trusted plan boundary.

The functional `pipeline.run_process` alias and the CLI
`thetaverse pipeline run --backend process` expose the same contract. Cache
execution remains serial and independent: process scheduling is an invocation
parallelism feature, not a cross-process cache writer.

## Consequences

CPU-bound registered actions can use multiple interpreter processes without
changing result shape or audit ordering. Users must make the data boundary
pickleable and should account for process startup and serialization overhead;
interactive closures and non-pickleable optional-provider objects should use
the thread backend. Failure is explicit before scientific execution whenever
the plan or input cannot satisfy the process contract.

