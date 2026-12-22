# Relational project roundtrip

## Objective

Demonstrate saving and restoring `MuThetaData` entities, relations, evidence,
and the provenance graph via H5MU, and verify on a synthetic project that
adding assay data alone does not rewrite project relations.

## Input contract

This page builds a **local synthetic contract example** from the minimal
archived-assembly structure used in existing tests, writes an H5MU file in a
temporary directory, and reads it back. It is not an S2 constructed project and
does not represent real scientific evidence. `MuThetaData` holds the relation
store: assay layers can move freely across the ecosystem while the project layer
remains in ThetaVerse.

## Minimal code

The project, assay, and H5MU file exist only inside the current cell's
temporary directory and are deleted automatically after execution; assertions
cover the three relation tables, the provenance graph, and semantic validation.

```python
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from IPython.display import display
from pandas.testing import assert_frame_equal

import thetaverse as tv

pd.set_option("display.max_columns", None)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    project = tv.integrate.build_project(
        "contract_demo",
        assemblies=pd.DataFrame(
            {
                "assembly_id": ["assembly_1"],
                "strategy": ["archived"],
                "bin_status": ["not_assessed"],
            }
        ),
        contigs=pd.DataFrame(
            {"contig_id": ["contig_1"], "assembly_id": ["assembly_1"], "length": [100]}
        ),
        genes=pd.DataFrame(
            {
                "gene_id": ["gene_1"],
                "contig_id": ["contig_1"],
                "assembly_id": ["assembly_1"],
                "start": [0],
                "end": [9],
                "strand": ["+"],
                "coordinate_system": ["0-based-half-open"],
            }
        ),
        mags=pd.DataFrame({"genome_id": ["mag_1"], "assembly_id": ["assembly_1"]}),
        membership=pd.DataFrame(
            {"contig_id": ["contig_1"], "genome_id": ["mag_1"], "assembly_id": ["assembly_1"]}
        ),
        annotations={
            "function": pd.DataFrame(
                {
                    "gene_id": ["gene_1"],
                    "assembly_id": ["assembly_1"],
                    "feature_id": ["K00001"],
                }
            )
        },
        annotation_contexts={
            "function": {
                "database": "fixture",
                "database_version": "v1",
                "source_tool": "fixture",
                "tool_version": "v1",
                "parameter_hash": "a" * 64,
                "input_hash": "b" * 64,
                "output_hash": "c" * 64,
                "assay_status": "performed",
                "feature_type": "FunctionConcept",
            }
        },
        name="local synthetic contract example",
    )
    mag_id = tv.integrate.canonical_id(
        "contract_demo", "MAG", "mag_1", scope="assembly_1"
    )
    assay = tv.ThetaData(
        pd.DataFrame(
            [[1.0, 0.0]],
            index=pd.Index([mag_id], name="genome_id"),
            columns=["K00001", "K00002"],
        ),
        obs=pd.DataFrame(index=pd.Index([mag_id], name="genome_id")),
        entity_type="MAG",
        measurement_type="gene_count",
        unit="gene_copies",
        assay_type="function",
    )

    before = [
        store.table.copy(deep=True)
        for store in [project.entities, project.relations, project.evidence]
    ]
    project.add_tdata("function", assay)
    for store, frame in zip([project.entities, project.relations, project.evidence], before):
        assert_frame_equal(store.table, frame)

    path = root / "project.h5mu"
    tv.io.write_h5mu(project, path)
    restored = tv.io.read_h5mu(path)
    roundtrip_rows = []
    for name in ("entities", "relations", "evidence"):
        original = getattr(project, name).table
        observed = getattr(restored, name).table
        assert_frame_equal(
            observed.where(observed.notna(), None),
            original.where(original.notna(), None),
        )
        roundtrip_rows.append({"object": name, "rows": len(original), "equal": True})

    assert restored.provenance_graph.to_dict() == project.provenance_graph.to_dict()
    assert restored.validate_semantics().issues == []
    assert restored["function"].X.equals(assay.X)

    entity_counts = (
        project.entities.table["entity_type"]
        .value_counts()
        .rename_axis("entity_type")
        .reset_index(name="count")
    )
    relation_view = restored.relations.table[
        ["source_type", "relation_type", "target_type", "relation_status"]
    ]
    print("Local synthetic contract example: relational project entities and H5MU roundtrip")
    display(entity_counts)
    display(pd.DataFrame(roundtrip_rows))
    display(relation_view)
    display(restored["function"].X.rename_axis("genome_id"))
```

## Expected output

Running the cell displays entity-type counts, round-trip verification of the
three relational tables, the relation-type summary, and the restored assay. The
local synthetic contract example produces 5 entities, 4 relations, and 4
evidence rows; after restoration, the entity, relation, and evidence tables
match cell-for-cell, the provenance graph dictionary matches, and semantic
validation reports no issues.

## Scope and limitations

This example validates only the serialization contract and is neither an S2
constructed project nor scientific evidence. Reading back an assay after
externally deleting samples or features is rejected; subsetting or merging
should be performed on `MuThetaData` first. `None` and `NaN` values in object
columns are normalized via JSON, and missingness remains missing. A single-assay
H5AD omits parent project relations; the open bundle remains the complete project
format.

## Evidence pointers

`tests/test_io_interop.py` and `tests/test_io_anndata.py` cover relation
snapshots, project round-trips, and fault atomicity.
