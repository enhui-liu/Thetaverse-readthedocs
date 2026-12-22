# ADR 0115: Official external artifact framework sequence-artifact export boundary

## Context

external artifact framework demultiplexed read artifacts are directory-shaped semantic data. Their
sample manifest, paired-end naming and quality encoding are owned by the external artifact
2 SDK and are not stable ZIP members that ThetaVerse should parse. Pretending
that a `.qza` suffix or a guessed FASTQ glob is sufficient would make a
ThetaVerse/external artifact hand-off look reproducible without proving its semantic type.

## Decision

Register the common read artifact types

* `SampleData[SequencesWithQuality]`
* `SampleData[PairedEndSequencesWithQuality]`
* `SampleData[JoinedSequencesWithQuality]`

and add `io.export_qza(path, destination, expected_type=..., overwrite=False)`.
The helper loads and validates the artifact with the external artifact SDK, requires
the exact type to be present in ThetaVerse's external artifact registry, and delegates
directory creation to `Artifact.export_data`. A temporary sibling directory is
renamed only after a non-empty export is present; existing directories and
symlinks are protected by the same overwrite policy as the QZV bridge.

## Consequences

ThetaVerse can hand demultiplexed reads to external tools without inventing a
parser or losing external artifact's manifest semantics. `inspect_qza` now returns typed,
UUID- and SHA-256-evidenced `Artifact` references for these types as well. The
SDK remains an optional environment dependency, and ThetaVerse deliberately
does not claim to materialise quality-score reads into an in-memory table.
Direct ZIP-member parsing and a ThetaVerse-owned FASTQ glob were rejected
because neither proves the semantic type or preserves SDK-version-specific
manifest rules. This is an additive API change: existing `.qza` readers and
writers retain their signatures and behaviour.
