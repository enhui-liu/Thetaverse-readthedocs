# Multi-assay projects

Use this track when a study contains several feature tables, genome-resolved
annotations, or file artifacts that must remain connected. `MuThetaData` keeps
assays, entities, relations, evidence, and provenance in one project.

## Data model and object anatomy

- [Data model and objects](objects.md)
- [ThetaData and input preparation](ThetaData/index.md)
- [ThetaData: Measurement units, layers, and provenance](ThetaData/measurement-layers-and-provenance.ipynb)

## Build and inspect a project

- [Multi-assay projects](project.md)
- [MuThetaData projects and interoperability](MuThetaData/index.md)
- [Trace gene–contig–MAG relations in MuThetaData](MuThetaData/inspect-gene-contig-mag-evidence.ipynb)
- [Trace CAZyme evidence in a public activated-sludge MAG](MuThetaData/trace-cazyme-evidence-in-a-public-mag.ipynb)

## Cross-assay questions

- [End-to-end study](end_to_end.md)
- [Round-trip ThetaVerse data through AnnData and MuData](MuThetaData/exchange-anndata-and-mudata.ipynb)

Cross-assay tests require compatible observation entities and enough shared
samples. A Mantel or Procrustes result describes computational association, not
mechanistic contribution.

## Integration across cohorts

- [Cohort integration](integrate.md)
- [Sample and community analysis](community-analysis.md)

Preserve source cohort labels, feature-overlap decisions, uncorrected matrices,
and the group-by-cohort structure alongside any corrected branch.

## Managed execution

- [Harness: managed execution for ThetaVerse](harness.md)

Use Harness when you need durable jobs, bounded previews, dataset contracts, and
request-level manifests around the same Python backend.

## Next track

Continue to [Case studies](case-studies.md) for complete examples that combine
several of these steps.
