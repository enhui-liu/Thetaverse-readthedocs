# ADR 0104: Action-level semantic output postconditions

## Context

ThetaVerse Actions already declared field presence and input semantic
requirements, but an implementation could return a field-compatible object
whose active matrix no longer had the promised scientific meaning. For
example, a normalization adapter could accidentally return negative values or
a non-closed composition while still providing `X`. Output checks existed in
some individual adapters, which made plugin behavior inconsistent and left
the reusable execution layer unable to verify a common postcondition.

## Decision

Add `ActionSpec.semantic_provides`, a tuple of semantic-profile expressions
resolved against the bound parameter values. `ActionOperator` validates these
profiles after the wrapped function returns, after the ordinary `provides`
field contract and for both ordinary and passthrough Actions. The declaration
is included in discovery manifests and serialized action configurations, so it
participates in deterministic pipeline fingerprints. The compatibility audit
reports a newly added semantic output contract as a breaking change because
previously accepted outputs may now fail validation.

Built-in preprocessing Actions use the shared profiles for the active output
matrix: total normalization declares `matrix.nonnegative`, relative abundance
declares `matrix.composition`, CLR/log/scale/ILR declare `matrix.finite`, rCLR
declares `matrix.finite_or_nan`, and rarefaction declares `matrix.counts`.
The core diversity/ordination chain also checks generated distance matrices,
sample graphs, finite embeddings, cluster labels and Faith's-PD numeric
metadata. Third-party Actions may use the same profiles or register namespaced
profiles through the existing semantic-profile registry.

## Consequences

Reusable plans and plugin conformance now check both the presence and meaning
of declared outputs, and a failed postcondition is surfaced as a structured
`ValidationError` instead of silently propagating invalid data. The same
profiles remain parameter-aware and work with dense, CSR-backed and AnnData
inputs through the existing validation boundary. This is a semantic invariant
check, not a proof of statistical validity or method suitability; richer typed
result/artifact contracts and distributed execution remain deliberately out of
scope. Adding a postcondition can reject data accepted by an older release, so
the change is visible in compatibility manifests and should be versioned as a
breaking contract.
