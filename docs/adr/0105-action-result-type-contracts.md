# ADR 0105: Typed action result contracts

## Context

external artifact framework plugins publish semantic output types before an action runs. ThetaVerse
actions historically exposed field and scientific contracts, but callers still
had to execute an action to discover whether it returned a `ThetaData`, table,
array or plotting object. That made plugin manifests less useful for planning
and allowed accidental return-type changes to pass unnoticed.

## Decision

Add the `thetaverse.result_types` registry and the `ActionSpec.result_types`
tuple. IDs are JSON-safe and resolve to importable Python classes; multiple IDs
are alternatives. Bound `ActionOperator` instances validate the returned value
after field and semantic postconditions. Static conformance resolves every
declared provider and checks installed version evidence. Plugin manifests publish
the referenced type metadata, and compatibility manifests detect removed or
newly constraining result contracts.

The built-in action catalogue declares `ThetaData` for data-producing methods,
`DataFrame` for terminal tabular methods, and `Axes`/`ndarray` for visualizers.
An empty declaration remains valid for older third-party actions that have not
yet adopted the vocabulary.

## Consequences

Pipelines and plugin catalogues can inspect output shape at the Python type
level before execution, and accidental incompatible return values fail with a
clear `ValidationError`. The registry does not serialize executable objects or
replace scientific semantic profiles; custom types still need importable,
versioned providers and real smoke evidence. A newly added contract can reject
outputs accepted by an older release, so compatibility review treats it as a
breaking change.
