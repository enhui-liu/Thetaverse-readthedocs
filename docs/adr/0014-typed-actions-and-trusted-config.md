# ADR 0014: Typed actions and trusted configuration

- Status: accepted
- Date: 2026-08-28

## Context

ADR 0013 made ordinary functions composable, but deliberately did not rebuild
arbitrary callables from configuration. That left three ecosystem gaps:

* users could not ask one catalogue which analysis and visualisation
  capabilities were installed;
* an external package could register readers and tool runners, but not a
  discoverable analysis method with a parameter and data contract;
* a JSON pipeline either lacked an executable identity or had to trust an
  arbitrary Python import path.

External artifact action semantics demonstrate the value of named methods, visualizers and pipelines, while the
The AnnData/MuData ecosystem emphasizes common data
structures, stable APIs and interoperable ecosystem packages. ThetaVerse needs
those properties without introducing a second artifact container around
`ThetaData`, or requiring plugin authors to join a distribution.

## Decision

Add `thetaverse.actions`:

* `ActionSpec` identifies each action as `plugin.name`, points to one ordinary
  callable, derives a typed parameter schema from its signature, and records
  action kind, contracts, assay types, citations and stability.
* `ActionOperator` binds and validates parameters, materialises defaults for
  reproducibility, and uses the ADR 0013 operator protocol. Analysis functions
  that store a result but return a table use explicit pass-through semantics.
  Data-producing actions append their stable action ID and complete parameters
  to object provenance.
* Built-in methods and high-level plots are registered without importing
  optional plotting libraries until a visualizer actually runs.
* External packages extend the catalogue through the
  `thetaverse.actions` entry-point group.
* `Pipeline.from_config()` and JSON load/save accept registered action IDs
  only. Raw `module:function` configurations remain descriptive audit output
  and are never treated as trusted executable configuration.
* `thetaverse actions` exposes the same catalogue and schemas for humans or
  generated interfaces.

## Consequences

**Good.** Notebooks keep the direct Python API, while applications can build
validated interfaces and reproducible plans from one catalogue. Third-party
packages own a namespace instead of patching the core. Saved plans retain
explicit defaults and cannot select an arbitrary import path.

**Costs.** Action metadata must stay aligned with the implementation and needs
tests that resolve every built-in action. Field tokens validate structural
presence, not full biological semantics. Plugins still execute Python when
their installed entry point is loaded, so package installation remains the
trust decision.

**Deliberately not done.** ThetaVerse does not clone external artifact framework artifacts,
semantic-type algebra, provenance archives or automatic interface generators.
`ThetaData` / `MuThetaData` and their provenance remain the shared objects.
Distributed scheduling and cache invalidation remain outside this layer.

**Rejected.** Deserialising a `FunctionOperator.function` import path would be
convenient but makes an unreviewed config a code-loading mechanism. Requiring a
registered action is a smaller, inspectable trust boundary.
