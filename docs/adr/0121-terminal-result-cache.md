# ADR 0121: Opt-in cache for terminal analysis tables

- Status: accepted
- Date: 2026-09-01

## Context

The composable pipeline layer already caches `ThetaData` and
`MuThetaData` nodes with the text serializers used by the core I/O API.  Many
ThetaVerse-native analyses deliberately return a terminal table rather
than mutate an assay, however: feature-QC summaries, differential-abundance
tables and numeric diagnostics are useful branches in a project-level DAG.
Those branches were recomputed on every run even when their content was
deterministic, which made a cached functional-profile workflow less useful.

## Decision

`Pipeline.run_cached` and `DAGPipeline.run_cached` accept
`cache_terminal=False`.  When explicitly enabled, terminal `pandas.DataFrame`,
`pandas.Series` and `numpy.ndarray` results are persisted as canonical JSON,
with a SHA-256 result digest checked on load.  Existing data-object entries
continue to use `save_tdata`/`save_mtdata`; figures and arbitrary Python
objects remain runtime-only.  The option is part of the cache key and
manifest, so enabling it cannot accidentally reuse an entry created under a
different policy.

The default remains `False` for compatibility: a linear pipeline that returns
a terminal table still raises the historical guidance error, and DAGs still
recompute opaque terminal nodes.  No pickle or arbitrary import/deserialisation
boundary is introduced.

The linear `Pipeline` also permits a non-data result to feed a subsequent step
when that step declares an explicit `input_types` contract.  This makes a
quality or differential-abundance `DataFrame` composable with a plotting or
formatting operator while keeping untyped opaque chains rejected.

## Consequences

* Expensive table/array branches can now be resumed independently alongside
  their upstream aggregation and QC nodes.
* JSON decoding is deliberately narrow and fails closed on unknown markers or
  digest mismatches.  Pandas extension dtypes that cannot be reconstructed in
  a target environment fall back to readable values and are still covered by
  the cache identity.
* Plotting actions should remain uncached; callers can cache the data branch
  and render figures separately, preserving backend portability.
