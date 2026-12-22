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
print(mag_content.entity_type, mag_content.measurement_type, mag_content.unit)
print(mag_content.uns["thetaspec_measurement"])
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
They do not recover all biological relations from raw hits. A small project is
built from explicit tables first: two samples, two assemblies, a contig name
reused across assemblies, three genes, two MAGs and two annotation layers.

```python
import hashlib

import pandas as pd


def annotation_context(database, feature_type, **extra):
    """What a real run supplies for one annotation layer."""
    def digest(text):
        return hashlib.sha256(text.encode()).hexdigest()

    return {
        "database": database,
        "database_version": "fixture-v1",
        "source_tool": "documentation-fixture",
        "tool_version": "fixture-1",
        "parameter_hash": digest("parameters"),
        "input_hash": digest(database + "-input"),
        "output_hash": digest(database + "-output"),
        "assay_status": "performed",
        "feature_type": feature_type,
        **extra,
    }


inputs = {
    "samples": pd.DataFrame(
        {"sample_id": ["sample_A", "sample_B"], "site": ["upstream", "downstream"]}
    ),
    "assemblies": pd.DataFrame(
        {
            "assembly_id": ["assembly_A", "assembly_B"],
            "strategy": ["per_sample", "per_sample"],
            "sample_id": ["sample_A", "sample_B"],
        }
    ),
    "contigs": pd.DataFrame(
        {"contig_id": ["ctg_1", "ctg_1"], "assembly_id": ["assembly_A", "assembly_B"], "length": [100, 80]}
    ),
    "genes": pd.DataFrame(
        {
            "gene_id": ["gene_1", "gene_2", "gene_1"],
            "contig_id": ["ctg_1"] * 3,
            "assembly_id": ["assembly_A", "assembly_A", "assembly_B"],
            "start": [1, 50, 0],
            "end": [10, 100, 30],
            "strand": ["+", "-", "+"],
            "coordinate_system": [
                "1-based-inclusive",
                "1-based-inclusive",
                "0-based-half-open",
            ],
        }
    ),
    "mags": pd.DataFrame(
        {"genome_id": ["MAG_A", "MAG_B"], "assembly_id": ["assembly_A", "assembly_B"]}
    ),
    "membership": pd.DataFrame(
        {
            "contig_id": ["ctg_1", "ctg_1"],
            "genome_id": ["MAG_A", "MAG_B"],
            "assembly_id": ["assembly_A", "assembly_B"],
        }
    ),
    "annotations": {
        "function": pd.DataFrame(
            {
                "gene_id": ["gene_1", "gene_2", "gene_1"],
                "assembly_id": ["assembly_A", "assembly_A", "assembly_B"],
                "feature_id": ["K00001", "K00002", "K00001"],
                "native_id": ["001", "002", "003"],
            }
        ),
        "arg": pd.DataFrame(
            {
                "gene_id": ["gene_1"],
                "assembly_id": ["assembly_A"],
                "feature_id": ["ARO:3003936"],
                "score": [1e-20],
            }
        ),
    },
    "annotation_contexts": {
        "function": annotation_context("KEGG", "FunctionConcept"),
        "arg": annotation_context("CARD", "ARGConcept", score_column="score", score_type="evalue"),
    },
}
project = tv.integrate.build_project("cohort", **inputs)
print(project.validate_semantics(strict=False))
print(len(project.entities), "entities")
print(project.entities.table["entity_type"].value_counts().to_dict())
```

The canonical ID of one MAG is read from the store; subsetting takes these IDs,
not the bare source name.

```python
entity_table = project.entities.table
mag_id = entity_table.loc[entity_table["entity_type"].eq("MAG"), "entity_id"].iloc[0]
print(mag_id)
```

```python
edges = tv.integrate.query_relations(project, evidence_type="external_host_prediction")
print(edges.shape)  # no host prediction was supplied, so no edge is returned
annotated = tv.integrate.query_relations(project, relation_type="annotated_as")
print(annotated[["source_id", "relation_type", "target_type"]])

context = tv.integrate.mag_feature_context(project, feature_type="ARGConcept")
print(context[["source_id", "feature_id", "contig_id", "mag_id", "annotation_status"]])
locus_id = context["source_id"].iloc[0]
trace = tv.integrate.trace_entity(project, "GeneLocus", locus_id)
print(sorted(trace), len(trace["entities"]), "entities in the component")
```

MAG context follows locus → contig → bin membership → MAG and annotation paths.
It does not construct a dense MAG × all-genes tensor. Every evidence ID is
retained. The result implies inferred MAG membership, not confirmed host,
actual transfer or HGT.

## Subset and merge

```python
samples = project.subset_samples(["sample_A"])
mags = project.subset_entities({"MAG": [mag_id]})
print(len(samples.entities), len(mags.entities), "entities kept, of", len(project.entities))

right = tv.integrate.build_project("cohort_B", **inputs)
combined = tv.integrate.merge_projects({"cohort_A": project, "cohort_B": right})
print(len(combined.entities), "entities after the merge")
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
