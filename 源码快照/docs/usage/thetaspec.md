# ThetaSpec 1.0: entities, relations, evidence and lineage

ThetaSpec was frozen at 1.0 on 2026-11-26. The decision record is
{doc}`../developer/thetaspec-freeze-decision`. `THETASPEC_VERSION` is `1.0`.
Known draft.1 and draft.2 artifacts migrate through an explicit chain. Vocabulary
changes after the freeze require registered migrations and lineage events.

Arbitrary historical or future schema migration, lazy/backed relation queries,
automatic workflow lineage and exact replay are not yet delivered.

## Observations and measurements

Observed entities such as Sample and MAG are explicit; matrix rows are not all
treated as biological samples.

```python
import pandas as pd
import thetaverse as tv

mag_content = tv.ThetaData(
    pd.DataFrame([[2]], index=["MAG_A"], columns=["ARG_family_A"]),
    entity_type="MAG",
    measurement_type="genomic_content",
    unit="gene_copies",
)
assert mag_content.entity_type == "MAG"
assert mag_content.unit == "gene_copies"
```

New declarations must provide `entity_type`, `measurement_type` and `unit`
together. Existing undeclared objects remain readable, but they are not
implicitly certified as strict ThetaSpec conformant. Common `pp` transforms
update typed units, layer measurements and conversion history. Reading a layer
with an undeclared unit fails explicitly. Semantic propagation across every
legacy statistical or exchange interface has not been fully audited.

## Stores and dependency graph

`MuThetaData(..., entities=..., relations=..., evidence=..., provenance_graph=...)`
composes these objects without requiring MuData inheritance:

- `EntityStore` — unique `(entity_type, entity_id)` with external IDs and
  sample/assembly/contig scope.
- `RelationStore` — explicit source and target types/IDs, relation type, scope,
  evidence, status and provenance.
- `EvidenceStore` — raw assay, tool/database version, score and evidence type.
- `ProvenanceGraph` — explicit dependency nodes and edges. `project.provenance`
  remains the compatible historical event log.
- `LossReport` — unnormalised fields, unknown versions and relations or units
  that cannot be inferred safely.

Use canonical namespaces such as `assembly_A:gene1` and `assembly_B:gene1`.
ThetaVerse does not infer that identical bare strings such as `gene1` denote the
same entity. `GeneLocus`, `ARGLocus`, `CAZymeLocus` and `MGERegion` use explicit
contig and 0-based half-open coordinates. Native inclusive or protein-domain
coordinates must be converted explicitly rather than presented as contig
coordinates.

Structural validation rejects duplicate IDs, dangling endpoints, evidence or
provenance references, out-of-range coordinates, contradictory contigs,
cross-assembly links and promotion of imported host predictions to observed
hosts. `validate_semantics(strict=False)` returns unresolved context;
`strict=True` rejects unknown annotation databases or versions, undeclared assays
and unresolved loss reports.

## Queries and restricted interpretation

The following interfaces accept an explicitly constructed relational project.
They do not recover all biological relations from raw hits.

<!-- docs-test: skip requires an explicitly constructed relational project -->
```python
edges = tv.integrate.query_relations(project, evidence_type="external_host_prediction")
context = tv.integrate.mag_feature_context(project, feature_type="ARGConcept")
trace = tv.integrate.trace_entity(project, "ARGLocus", locus_id)
```

MAG context follows locus → contig → bin membership → MAG and annotation paths.
It does not construct a dense MAG × all-genes tensor. Every evidence ID is
retained. The result implies inferred MAG membership, not confirmed host,
actual transfer or HGT.

## Subset and merge

<!-- docs-test: skip requires typed project inputs -->
```python
samples = project.subset_samples(["sample_A"])
mags = project.subset_entities({"MAG": ["MAG_A"]})
combined = tv.integrate.merge_projects({"cohort_A": left, "cohort_B": right})
```

Subset updates canonical stores, explicitly owned child entities, relations,
evidence and typed assay axes. All contributing samples of a shared coassembly
remain as context-only entities; unselected contributors are not recounted as
samples. Subset does not claim that assembly was re-executed. Current tables
with explicit `table_contracts` are cropped by foreign key. Undeclared ordinary
tables and archival inputs retain their original content; active relations are
queried through stores or current tables.

`merge_projects` namespaces each source explicitly and preserves independent
assays, original IDs, units, versions, artifacts, parent metadata, all project
tables and inherited conflicts. Only declared current foreign keys are rewritten
with the namespace; original local IDs are not changed. Identical strings from
different sources are not forced into one biological concept.

`merge_tdata` is limited to compatible numerical matrices. Conflicting typed
units/types or feature database versions are rejected. Cross-version quantitative
harmonisation requires a later explicit mapping.

## Persistence and exchange boundary

Native `.tvmtdata` and project JSON round trips preserve stores, loss reports,
scores and the DAG. Native sparse saves remain CSR. JSON convenience export
materialises matrices and is not intended for large-scale exchange. Legacy
`.tvmtdata` files without a relational section load as legacy data; relations are
not inferred from strings.

`project.provenance_graph.to_ro_crate()` provides contextual JSON-LD following the
[RO-Crate 1.1 structure](https://www.researchobject.org/ro-crate/specification/1.1/structure.html).
Raw payload files remain references. The output is not certified as a complete
Workflow Run RO-Crate profile and does not provide executable replay. The legacy
event log is not upgraded into a dependency graph from chronological order.

`tv.integrate.build_project` accepts explicit contig, gene, MAG, membership and
annotation tables. Duplicate local IDs are disambiguated by `assembly_id`;
ambiguous scope is rejected. Coordinates accept explicit 0-based half-open or
1-based inclusive conventions. Raw tables and unknown fields are retained as
archival input.

`tv.io.write_project_bundle` and `tv.io.read_project_bundle` use the bundle extra
to save Parquet tables, Zarr matrices, explicit JSON metadata and a file
integrity index. Unknown Python objects fail by default; explicit report mode
records omissions field by field. Artifacts remain external references by default
and can be included explicitly. Matrices load in memory; the bundle does not
claim lazy/backed relation access or executable replay.

Relevant tests include `tests/test_thetaspec_relations.py` and
`tests/test_s2_relational_project.py`. The full research boundary is in
{doc}`../developer/framework-alignment-review`.
