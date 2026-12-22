# ADR 0114: Structured plugin discovery evidence

- Status: accepted
- Date: 2026-08-31

## Context

ThetaVerse already loads third-party entry points without importing optional
providers during `import thetaverse`. The loader intentionally catches one
plugin's exception so a broken annotation or visualisation extension cannot
disable the rest of the library. Its list-returning API, however, made a
failed provider indistinguishable from an environment with no provider at
all. That is unsafe for plugin authors and catalogue reviewers: registration
alone should never look like verified support.

## Decision

Add `PluginLoadReport` and `PluginLoadFailure` records plus
`load_entry_points_report()` / `load_all_plugins_report()`:

* discovery, target resolution and registration are separate recorded stages;
* failures include the entry-point group, name, distribution when available,
  exception type and message;
* successful provider names remain available through the existing
  `load_entry_points()` and `load_all_plugins()` return values;
* reports are idempotently cached just like the existing loader and can be
  refreshed explicitly with `force=True`.

Expose the evidence through `thetaverse plugins`, with JSON output and an
opt-in `--strict` non-zero exit for CI. The command does not sandbox or
approve code; catalogue conformance still requires isolated installation and
real smoke execution.

## Consequences

Plugin environments can now distinguish absence, success and failure and can
publish a reproducible discovery audit. Existing imports and callers retain
their non-raising behaviour. The report is intentionally limited to entry-point
discovery: scientific contracts and runtime support remain the responsibility
of `thetaverse.conformance`.
