# ADR 0016: Semantic validation profiles without artifact wrapping

- Status: accepted
- Date: 2026-08-28

## Context

Field contracts can prove that `obsp:braycurtis` or `obs:group` exists, but not
that the first is a valid distance matrix or the second is complete and has
multiple levels. `assay_type` labels the biological domain but does not say
whether the active matrix contains raw counts, a composition, CLR values or an
invalid mixture.

External artifact semantic types show why scientific meaning should be checked before an action runs. ThetaVerse
also needs to preserve its ThetaVerse-native shared object and direct Python API;
wrapping every `ThetaData` in a second archive/container would split that
contract.

## Decision

Add an extensible `thetaverse.semantics` registry:

* profiles validate existing `ThetaData`, AnnData or `MuThetaData` objects and
  raise before the implementation callable runs;
* action requirements use `profile.id[:argument-template]`, so a bound
  `distance_key`, `group_key`, metric, transform or layer participates in the
  check;
* exact `{parameter}` arguments preserve Python values such as `None` rather
  than stringifying them;
* built-ins cover finite feature tables, non-negative/integer/positive/
  compositional matrices, beta-metric compatibility, distance matrices,
  grouping/optional metadata and sample minima;
* third parties register versioned namespaced profiles through
  `thetaverse.semantic_profiles` entry points;
* action conformance resolves the profile's reproducible import path and
  provider version, and plugin manifests include every referenced profile.
* pipeline execution performs each action's semantic validation once; distance
  and other potentially quadratic checks are not duplicated by the outer
  pipeline loop.

## Consequences

**Good.** Scientifically invalid inputs fail early with a requirement-specific
message. Direct functions keep their existing validation; actions add an
inspectable interface layer. Plugins can share meanings without sharing a
distribution or replacing the data model.

**Costs.** Profiles validate necessary input properties, not the correctness of
an algorithm or biological interpretation. Dynamic rules must be encoded and
tested deliberately. Direct `pp` / `tl` calls do not automatically pass through
the action profile layer and still rely on their function-level validation.

**Rejected.** Duplicating the external artifact framework's artifact/type algebra wholesale; deriving
semantics only from `assay_type`; silently coercing fractional or negative data
to make an action pass.
