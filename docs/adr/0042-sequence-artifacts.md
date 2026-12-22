# ADR 0042: Official-API external artifact framework feature-sequence artifacts

## Context

Amplicon and metagenomic feature tables are commonly accompanied by a
representative-sequence artifact. external artifact framework models this mapping as
`FeatureData[Sequence]` (unaligned) or `FeatureData[AlignedSequence]`, not as a
numeric feature table. Without a bridge, a ThetaVerse user could exchange
counts and taxonomy but would have to export FASTA manually before using external artifact
2 sequence actions such as `tabulate-seqs` or filtering.

## Decision

Add `io.read_qza_sequences` and `io.write_qza_sequences` using the official
external artifact framework `Artifact.load`/`validate`/`view(pd.Series)` and
`Artifact.import_data` APIs. The public ThetaVerse representation is a
feature-indexed string `Series`; the external artifact framework's Series values are scikit-bio DNA
objects, and the writer creates those objects only at the import boundary.

Both semantic types are supported with explicit type checks. Validation
requires unique non-empty feature IDs, non-empty sequences and valid DNA
symbols (including IUPAC ambiguity codes). Unaligned sequences cannot contain
gap characters; aligned sequences must all have equal lengths. Writers save
through a temporary artifact and atomically install the requested `.qza` path.

## Consequences

Representative sequences can now be joined to `ThetaData.var` or passed back
to external artifact framework sequence workflows without manufacturing an abundance table. The
base installation remains free of external artifact framework and scikit-bio imports until a
bridge is called; missing environments fail explicitly. Mock SDK tests cover
the delegation boundary, while real round-trips remain an optional
environment-dependent gate.

The bridge deliberately does not import demultiplexed read collections,
quality scores or external artifact framework visualizations. Those formats need separate sample
read manifests and lifecycle contracts.

