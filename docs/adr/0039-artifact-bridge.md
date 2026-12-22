# ADR 0039: Official-API external artifact framework feature-table artifact bridge

## Context

ThetaVerse already reads/writes BIOM and can exchange AnnData/MuData, but a
external artifact framework `FeatureTable[...]` is not just a ZIP file. Its semantic type,
validation and provenance are managed by the external artifact framework SDK. The SDK is not
available in the normal ThetaVerse environment and is distributed through
external artifact framework environments rather than the project's lightweight package index extras.

## Decision

Add optional `io.read_qza`/`io.write_qza` helpers for feature tables,
`io.read_qza_taxonomy`/`io.write_qza_taxonomy` helpers for annotation-only
artifacts, and `io.read_qza_tree`/`io.write_qza_tree` helpers for phylogenies.
All import optional backends lazily and delegate artifact operations to the
official APIs:

* `read_qza` calls `Artifact.load`, requires a `FeatureTable[...]` semantic
  type, optionally checks an exact `expected_type`, views it as `biom.Table`,
  and converts samples, features and metadata to `ThetaData`;
* `write_qza` writes a temporary HDF5 BIOM view, calls
  `Artifact.import_data(artifact_type, ...)`, and atomically installs the
  resulting `.qza` file;
* `read_qza_taxonomy` calls `Artifact.load`/`validate`, requires the exact
  `FeatureData[Taxonomy]` semantic type, views it as a pandas `DataFrame`, and
  returns feature-indexed annotations;
* `write_qza_taxonomy` validates a feature-indexed DataFrame (or a selected
  `ThetaData.var` column), calls
  `Artifact.import_data('FeatureData[Taxonomy]', frame)`, and atomically saves
  the official artifact;
* `read_qza_tree` calls `Artifact.load`/`validate`, requires exactly
  `Phylogeny[Rooted]` or `Phylogeny[Unrooted]`, views the artifact as a
  scikit-bio `TreeNode`, and checks labelled unique tips;
* `write_qza_tree` accepts a Newick path/string or `TreeNode`, passes the
  requested rootedness semantic type to `Artifact.import_data`, validates the
  result and atomically saves the artifact;
* both functions fail with an explicit missing-dependency error outside a
  external artifact framework environment, and neither accepts a hand-crafted archive;
* the ThetaVerse provenance log records the artifact path and semantic type,
  while the external artifact framework's own provenance remains owned by the artifact.

## Consequences

Feature-table, taxonomy and phylogeny artifacts can now cross the external artifact
2/ThetaVerse boundary without reimplementing external artifact framework archive validation. Count
versus relative-frequency mistakes can be blocked with
`expected_type`/`artifact_type`, taxonomy annotations can be joined without
manufacturing an abundance matrix, and rootedness is retained as a semantic
type for phylogenetic analysis. The SDK remains an explicit external
environment: the base install stays small and CI reports the bridge as
optional/unverified when the external artifact SDK is unavailable. Future artifact families
still require a separate type-specific reader and independent external artifact framework
round-trip evidence.

We reject parsing arbitrary ZIP members or claiming full external artifact framework provenance
round-tripping; both approaches would create a plausible but semantically
untrusted substitute for the official artifact model.
