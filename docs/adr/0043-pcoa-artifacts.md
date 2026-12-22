# ADR 0043: Official-API external artifact framework PCoA result artifacts

## Context

the external artifact framework's core diversity workflows produce three reusable result families:
alpha-diversity vectors, distance matrices and `PCoAResults`. ThetaVerse could
already compute PCoA coordinates, but it only retained sample scores and
proportion explained. Exporting those values alone would discard the positive
eigenvalues required by an ordination result and could create a misleading,
partially specified artifact.

## Decision

`ordination.pcoa` now stores positive eigenvalues in
`uns[f"{key_added}_eigenvalues"]` alongside coordinates and explained
proportions. Add `io.read_qza_pcoa` and `io.write_qza_pcoa` using the official
external artifact framework `Artifact.load`/`validate`/`view` and `Artifact.import_data` APIs with
scikit-bio `OrdinationResults`.

The reader validates finite sample scores, unique sample and axis IDs,
eigenvalues and explained proportions. The writer accepts an existing
`OrdinationResults` or a `ThetaData`; the latter requires all three stored PCoA
components and fails explicitly when an old/incomplete result cannot be
represented faithfully. `attach_qza_pcoa` puts a result back on a
`ThetaData`, requiring an exact sample-ID set and preserving eigenvalues and
explained proportions. Artifact files are saved atomically and no ZIP member
is inspected directly.

## Consequences

ThetaVerse PCoA outputs can move into external artifact framework ordination visualizers and
downstream actions without losing axis metadata or manufacturing a distance
matrix. A external artifact result can be attached to an existing assay without silently
mixing cohorts. The official SDK and scikit-bio remain lazy optional
dependencies. Mock tests exercise delegation and invalid-result handling; an
official external artifact environment is still required for a real round-trip gate.

The bridge deliberately does not infer missing eigenvalues from proportions,
claim that coordinate signs are canonical across implementations, or cover
external artifact visualizations and metadata artifacts.

[scikit-bio `OrdinationResults`](https://scikit.bio/docs/latest/generated/skbio.stats.ordination.OrdinationResults.html).
