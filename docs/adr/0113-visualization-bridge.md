# ADR 0113: Official external artifact framework visualization bridge

## Context

ThetaVerse already exchanges external artifact framework data artifacts (`.qza`) through the
official SDK. external artifact framework visualizers produce a different archive type (`.qzv`)
whose HTML and asset layout is version-specific. Treating a `.qzv` as a ZIP or
copying an HTML file would lose semantic validation and make a project appear
reproducible without proving that the source came from external artifact framework.

## Decision

Add two optional I/O boundaries:

* `io.inspect_qzv` calls the external visualization loader and its validator when
  available. It returns an `Artifact` with the exact `Visualization` semantic
  type, external artifact framework UUID, archive size and SHA-256 evidence.
* `io.export_qzv` calls `Visualization.export_data` into a temporary sibling
  directory and renames the directory only after a non-empty export exists.
  Existing destinations require an explicit `overwrite=True`.

Register `Visualization` as a `.qzv` artifact type so it participates in
`MuThetaData` validation and content-addressed pipeline identities. The external artifact
2 SDK remains optional: without it both boundaries raise
`MissingDependencyError`, and no archive inspection is attempted by a generic
artifact view.

## Consequences

external artifact framework visualizer results can travel with the same typed artifact and
integrity model as feature tables, taxonomy, trees and ordinations. Exported
reports remain in the format chosen by the official SDK, so the bridge does
not depend on private archive members. The limitation is intentional: creating
a new `.qzv` still belongs to a external artifact framework visualizer plugin; ThetaVerse only
validates and exports an existing visualization.

