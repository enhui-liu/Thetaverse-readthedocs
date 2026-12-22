# ADR 0107: Typed external artifacts with content evidence

## Context

`MuThetaData` must reference reads, assemblies, external artifact framework archives and tool
outputs without copying them. A path and a free-form kind are useful for
navigation, but they cannot prove that a `.qza` has the semantic type a
downstream action expects or that an external output has not changed since a
cache key was made.

## Decision

Add the `thetaverse.artifact_types` registry with exact, parameterised IDs for
the external artifact framework families supported by the official bridge. `Artifact` stores the
type and SHA-256/size/scope evidence in reserved metadata keys. The official
`io.inspect_qza` helper validates an archive through the external artifact SDK before
creating this evidence; filename suffixes alone never establish a type.

`MuThetaData.validate_artifacts()` is an explicit project gate. Pipeline field
contracts may require `artifact_type:<id>`. `ActionSpec` also exposes explicit
`artifact_inputs`/`artifact_outputs` contracts, so an action can require or
produce a semantic artifact without encoding the requirement as an ad-hoc
field token. Content-addressed caches accept external artifacts only when
their registered type and digest verify. Caches store references and
evidence, not copies of the external files.

## Consequences

External artifact and third-party tool boundaries are inspectable in manifests, plans and
artifact tables, and a changed external file naturally selects a new cache key.
Legacy path-only projects remain loadable and usable for exploratory work;
release/export and cache boundaries can fail closed with a clear validation
error. This does not attempt to implement a external artifact framework runtime or parse `.qza` ZIP
members; unsupported semantic families still require an official bridge or a
plugin-registered artifact type.
