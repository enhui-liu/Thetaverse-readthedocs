# ADR 0094: Local content-addressed classifier registry

## Context

Portable classifier files can move between assays, but a project using several
models still needs stable aliases, tags and review metadata. A directory of
manually named JSON files is easy to overwrite or point at the wrong model;
an HTTP service would introduce deployment and access-control concerns beyond
the scientific library.

## Decision

Add `io.ClassifierRegistry` as a filesystem-only registry. Each verified model
is stored at `models/<model_id>.json`, where `model_id` is the artifact's
SHA-256 identity. `registry.json` stores aliases, sorted tags, JSON-safe
metadata and an independent `registry_id`; reads verify the manifest, enforce
the expected content-addressed path, and then call `load_classifier` for model
integrity verification. Alias collisions and unsafe names are rejected unless
an explicit overwrite is requested.

## Consequences

Local workflows can resolve a model by immutable ID or human alias and retain
machine-readable deployment metadata without pickle or a network dependency.
The registry is not a serving endpoint, authorization layer, version rollout
controller or drift monitor; those concerns remain future extensions and must
not be inferred from this API.
