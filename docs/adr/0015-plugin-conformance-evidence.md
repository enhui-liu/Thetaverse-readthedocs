# ADR 0015: Plugin conformance requires real execution evidence

- Status: accepted
- Date: 2026-08-28

## Context

Entry points and typed action metadata make an ecosystem extensible, but they
do not prove that a plugin actually works. Import success, executable presence
and dry-run plans can all pass while the real action fails on its first dataset.
ThetaVerse already applies this distinction to external tools; community
analysis plugins need the same evidence rule.

A central catalogue also needs deterministic machine-readable metadata,
installed distribution versions and a way to distinguish static inspection
from real runtime verification.

## Decision

Add a framework-independent `thetaverse.conformance` module:

* `check_action` verifies public summary, callable resolution, reproducible
  import path, explicit named signature, JSON schema, field-contract syntax and
  installed package version. Missing citations warn; a missing version fails.
* `ActionSmokeCase` constructs fresh data, binds the registered action, runs it
  for real and checks result type, postcondition fields and an optional custom
  assertion. Data-producing actions must leave `actions.execute` provenance.
* `check_plugin` requires one smoke case for every action by default. Static
  mode is explicit, records warnings and never populates `verified_actions`.
* `plugin_manifest` is deterministic and versioned. A conformance report can
  be embedded; the CLI's static manifest alone is not runtime evidence.
* The kit depends on no testing framework, so external packages can use it
  under pytest, unittest or a release script.

## Consequences

**Good.** “Supported” becomes an auditable claim. A catalogue can reject
unversioned implementations, incomplete schemas and actions that never ran.
Plugin authors receive one report containing every failure rather than a
sequence of registration-time surprises.

**Costs.** Plugin releases must maintain representative synthetic fixtures and
smoke parameters. Scientific equivalence is still stronger than a smoke test;
reference-result conformance remains separate future work.

**Rejected.** Treating import, dry-run or executable discovery as verification;
requiring pytest as a runtime dependency; automatically publishing every
installed entry point without namespace review.
