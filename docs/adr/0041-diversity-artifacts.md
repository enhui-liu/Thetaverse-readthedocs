# ADR 0041: Official-API external artifact framework diversity-result artifacts

## Context

The first external artifact framework bridge covered feature tables, taxonomy annotations and
phylogenies. That still left the most reusable outputs of a diversity workflow
inside `ThetaData`: alpha-diversity vectors in `obs`/`uns` and beta-diversity
matrices in `obsp`. external artifact framework treats these as distinct semantic artifacts,
`SampleData[AlphaDiversity]` and `DistanceMatrix`, rather than as feature
tables. The official Artifact API exposes alpha diversity as a
sample-indexed `pandas.Series` and distance matrices through scikit-bio.

## Decision

Add four optional helpers:

* `io.read_qza_alpha` / `io.write_qza_alpha` use the official Series view and
  import API. Multi-column ThetaVerse results require an explicit `metric`;
  values must have unique non-empty sample IDs and finite numeric values.
* `io.read_qza_distance` / `io.write_qza_distance` use the official
  `skbio.stats.distance.DistanceMatrix` view and import API. Frames must be
  square with matching ordered IDs, finite non-negative values, symmetry and a
  zero diagonal. A `ThetaData` input selects an existing `obsp` matrix through
  `distance_key`.

All readers call `Artifact.load` and `validate`; all writers call
`Artifact.import_data`, `validate` and atomic `save`. No ZIP member is parsed
directly, and the external artifact framework SDK remains a lazy, external dependency. The exact
artifact type is checked on read; alpha types may retain external artifact framework property
suffixes while distance matrices require `DistanceMatrix`.

## Consequences

Alpha and beta diversity results can be handed from ThetaVerse to external artifact framework
visualizers and significance methods without flattening them into a feature
table or manufacturing sample metadata. Validation makes sample alignment and
distance geometry explicit before the artifact boundary. Outside a external artifact framework
environment the functions fail with `MissingDependencyError`, and tests use
mocked SDK calls only as glue coverage; real round-trip evidence remains an
environment-dependent gate.

The bridge intentionally does not claim PCoA, metadata, sequence or
visualization-artifact coverage. Those semantic types require separate view
contracts and independent official-environment tests.

