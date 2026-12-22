# ADR 0040: Deterministic identities for action pipelines

## Context

ThetaVerse pipelines already compose callable operators, validate field
contracts and save trusted action-only JSON. A saved file could still be edited
between review and execution without a clear indication that its declarative
steps or parameters changed. A future cache or scheduler also needs a stable
plan identity, but it must not silently turn a plan digest into a claim that
two different package environments produce identical science.

## Decision

Add `Pipeline.fingerprint()` using canonical JSON and SHA-256 under the
`thetaverse.pipeline.fingerprint/v1` namespace. The digest covers the pipeline
schema, name, copy policy, ordered action references, contracts and bound
parameters. `save_pipeline` stores the digest as an optional top-level
`fingerprint`; `Pipeline.from_config` and `load_pipeline` recompute and verify
it when present. Configurations written before this field remain readable.

Set and frozenset values in provenance/configuration normalization are sorted by
their canonical JSON representation so hashes do not depend on Python hash
randomization.

The digest is an audit/cache key only. It is not a signature, does not grant
trust to an untrusted action registry, and does not pin package versions,
databases or input data. Those remain explicit provenance and environment
responsibilities.

## Consequences

Review systems and future execution backends can refer to one stable plan ID,
and accidental edits fail before an action executes. Existing action-only
configs remain compatible, while newly saved files gain a visible integrity
field. A malicious editor who can rewrite both the plan and its digest is not
stopped; signed catalogue and transparency mechanisms remain the trust boundary.
