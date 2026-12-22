# ADR 0020: Machine-checked API compatibility and deprecation schedules

## Context

The action registry exposed a `stable/experimental/deprecated` label but a
deprecated action needed no removal version and emitted no warning. The legacy
`core.io` path used an ad hoc `DeprecationWarning`, which is hidden by default.
Nothing compared a candidate's public Python symbols, action parameters,
semantic profiles, CLI commands or storage read range with a prior release.

Unit tests could therefore stay green after silently deleting an action ID,
making an optional parameter required or dropping the ability to read an old
saved project. Those are ecosystem breaks even when internal implementation
tests pass.

## Decision

`thetaverse.compatibility` defines versioned `DeprecationSpec` records,
`ThetaVerseDeprecationWarning`, callable decoration and action execution
warnings. A stable schedule must name its target, since/removal versions and
reason, and provide at least two minor releases of notice. Deprecated actions
must use `kind="action"` and an exact matching action ID.

The deterministic `thetaverse.compatibility-manifest/v1` schema records:

- public namespace symbols and available callable signatures;
- built-in action schemas, contracts, semantics, stability and deprecations;
- built-in semantic profiles and CLI command identities;
- current write and minimum readable versions for both saved object formats.

`compare_compatibility` classifies differences as breaking, warning or info.
Unscheduled stable removals/signature changes, action contract narrowing,
profile/CLI removal and storage-read reduction fail the release. An
experimental removal or a removal whose schedule has matured is a warning.
The current surface is committed as `compatibility-baseline.json`; CI requires
exact equality so every surface change is review-visible.

## Consequences

Compatibility is now checked across notebook imports, generated action UIs,
shell automation and archived ThetaData projects. Deprecation metadata appears
in action manifests, and users see a future-facing warning on actual use.

The manifest proves structural compatibility, not equivalent scientific
meaning. Numerical references and semantic review remain mandatory. Signature
capture deliberately avoids forcing unresolved lazy attributes merely for
introspection, so some lazy symbols have presence but no signature record.

We rejected relying only on semantic version numbers because they do not reveal
what changed. We rejected hidden `DeprecationWarning` because normal users
would never see it. We rejected allowing `0.x` stable APIs to break freely
because an ecosystem cannot form around unknowable contracts.

This tightens creation of deprecated actions; stable and experimental action
construction remains source-compatible.
