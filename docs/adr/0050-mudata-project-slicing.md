# ADR 0050: MuData-style project slicing

## Context

`MuThetaData` already exposed `obs` and `mod` aliases and could select samples
with `subset_samples`, but a multi-assay analysis still needed a different call
for selecting modalities. That makes code copied from MuData/AnnData awkward and
encourages callers to slice one assay at a time, risking inconsistent sample
sets and unfiltered per-sample artifacts.

## Decision

Add `MuThetaData.subset(samples=..., assays=..., missing=...)` and support the
two-axis form `mtdata[obs, mod]`. Sample selectors accept labels, integer
positions, boolean masks and Python slices; modality selectors accept the same
forms over `mod_names`. A string-only lookup remains `mtdata["taxonomy"]` for
backward compatibility. The result is a new project: selected assays carry
their aligned fields, project metadata is reindexed, and per-sample artifacts
are filtered. `missing="ignore"` preserves the existing permissive behavior;
`missing="raise"` enforces complete membership for each selected assay.

The project-level operation records a `core.subset_project` provenance event.
It is deliberately in-process and eager, matching `ThetaData.subset`; it does
not introduce views or lazy backing files.

## Consequences

Cross-assay sample/modality selection now reads like the surrounding MuData
ecosystem while retaining ThetaVerse's explicit sample-subset policy. Deep
copies prevent sibling analyses from sharing mutable frames or artifact
metadata. Integer and boolean selectors are validated early, and unknown
sample labels remain available to the permissive policy so existing workflows
that request future/absent samples continue to produce empty assay rows.

The result is not a full MuData implementation: modality-level feature slicing
still belongs to `ThetaData`, and a future lazy/view API may be added only with
explicit mutation and persistence semantics.
