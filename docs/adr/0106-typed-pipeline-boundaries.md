# ADR 0106: Typed pipeline input boundaries and static composition checks

## Context

Typed composition is useful only when an operation's output can be
checked against the next operation's input. ThetaVerse had output-side action
types after ADR 0105, but `Pipeline` and `DAGPipeline` still discovered an
incompatible table/ThetaData or branch mapping only after executing earlier
steps. That is especially costly for optional external artifact and external-tool
results, where setup and conversion can be expensive.

## Decision

Add optional `input_types` contracts to `ActionSpec`, `Operator` and
`FunctionOperator`, using the same stable registry IDs as `result_types`.
Built-in actions conservatively infer exact `ThetaData` and `DataFrame` input
IDs from their signatures; heterogeneous or path-based inputs remain open
unless a plugin declares a precise contract. `Pipeline.validate_plan()` and
`DAGPipeline.validate_plan()` compare declared type unions and propagate
structural fields without running user code. `validate()` raises a
`PipelineError` for an impossible boundary. Input types are included in action
manifests, plugin conformance and compatibility audits.

## Consequences

Saved and interactive workflows can be reviewed before expensive execution,
and plugin authors receive machine-readable errors for incompatible branches.
The checks are conservative: an absent optional provider is reported as an
unresolved issue, and no claim is made about scientific suitability or runtime
parameter-dependent fields. Existing operators with no declarations remain
backwards compatible, while adding a restrictive input contract is treated as
a breaking action change by the release audit.

