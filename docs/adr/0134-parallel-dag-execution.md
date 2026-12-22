# ADR 0134: Explicit thread-parallel DAG execution

## Context

`DAGPipeline` already provides deterministic topological execution and node
level persistence, but independent alpha/beta/ordination branches were still
run serially. A hidden scheduler would change timing and failure semantics for
existing workflows, while a multiprocessing backend would introduce pickling,
optional-dependency and external-tool resource boundaries that the library
cannot safely infer.

## Decision

Add `DAGPipeline.run_parallel(..., max_workers=...)` as an explicit opt-in
thread-pool backend. Ready nodes are scheduled as soon as all required parents
finish. The method returns the same result shape and topological `DAGTrace`
ordering as `run()`. It requires `copy_input=True`, rejects invalid worker
counts, and does not participate in the persistence cache. Operations must be
thread-safe; external process runners retain responsibility for their own
resource limits.

## Consequences

Independent NumPy/SciPy-backed branches can overlap without changing the
serial reference semantics or trusted plan fingerprints. Branch isolation is
enforced instead of relying on users to avoid races. Wall-clock speedups are
workload- and backend-dependent, and Python-only operations may remain GIL
bound. Cross-process scheduling, parallel cache writes, cancellation policies
and distributed execution remain deliberately out of scope until measured
workloads justify a separate backend.

This is an additive API change; existing `run()`, `run_cached()` and saved plan
schemas are unchanged. The later `thetaverse pipeline run --workers N` flag is
only a thin route to this method and rejects linear or cached plans.
