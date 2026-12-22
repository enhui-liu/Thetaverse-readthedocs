# ADR 0046: Safe content-addressed pipeline cache

## Context

Composable operators make it useful to rerun the same analysis
plan over repeated batches. A cache must not turn Python object identity or an
unstable representation into a false scientific match, and it must not load
arbitrary pickle payloads from a shared results directory.

## Decision

Add `Pipeline.run_cached` and the functional `pipeline.run_cached` alias. The
cache key is SHA-256 over the `thetaverse.pipeline.cache/v1` namespace, the
declarative plan fingerprint, a canonical encoding of all table/annotation
state, runtime keyword arguments and the effective copy policy. Provenance
timestamps are excluded because they describe execution history rather than
input science.

`ThetaData` and `MuThetaData` inputs and outputs are cacheable when every
external artifact is typed and carries matching SHA-256/size evidence.
Entries contain a JSON manifest and a nested `.tvtdata` or
`.tvmtdata` directory written by the existing integrity-checked serializers;
temporary directories are installed with a same-filesystem rename. A missing,
malformed or mismatching manifest, unsafe symlink or failed payload integrity
check raises `PipelineError` instead of silently recomputing or returning
stale data. AnnData, opaque terminal values and untyped/unverified external
`Artifact` paths are deliberately rejected. External artifact references are
not copied into the cache; their path and digest are part of the key. Cache
entry installation is guarded by the per-namespace lock described in
ADR 0137, so independent processes cannot interleave the final rename.

The cache is an execution optimisation and audit aid. It is not a signature,
package-environment lock, database lock or proof that independently installed
scientific backends are equivalent. `refresh=True` is required to replace a
known entry after changing the environment or reference data.

## Consequences

Repeated table analyses can be resumed cheaply and carry a cache key in their
`PipelineTrace`. Plain-text payloads remain inspectable and protected by the
same checksum validation as ordinary persistence. The typed artifact boundary
lets verified external files participate without pretending a path alone is
scientific state. The lock prevents installation races but intentionally does
not deduplicate concurrent scientific computation; process scheduling and
external-tool resumability retain their own explicit contracts.
