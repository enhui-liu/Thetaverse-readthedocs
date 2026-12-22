"""Independent, hand-sized competence cases from Framework plan E1/E2/E7.

This is a draft conformance subset, not completion of the full benchmark plan.
"""

import json

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import (
    THETASPEC_VERSION,
    EntityStore,
    EvidenceStore,
    LossReport,
    ProvenanceGraph,
    RelationalState,
    RelationStore,
    SparseThetaData,
)
from thetaverse.core.exceptions import ValidationError


@pytest.fixture
def components():
    rows = [
        {"entity_type": "Sample", "entity_id": "s1"},
        {"entity_type": "Sample", "entity_id": "s2"},
        {"entity_type": "Assembly", "entity_id": "a1", "sample_id": "s1", "strategy": "per_sample"},
        {"entity_type": "Assembly", "entity_id": "a2", "sample_id": "s2", "strategy": "per_sample"},
        {
            "entity_type": "Contig",
            "entity_id": "a1:c",
            "sample_id": "s1",
            "assembly_id": "a1",
            "length": 1000,
        },
        {
            "entity_type": "Contig",
            "entity_id": "a2:c",
            "sample_id": "s2",
            "assembly_id": "a2",
            "length": 800,
        },
        {"entity_type": "MAG", "entity_id": "m1", "sample_id": "s1", "assembly_id": "a1"},
        {"entity_type": "MAG", "entity_id": "m2", "sample_id": "s2", "assembly_id": "a2"},
        {
            "entity_type": "ARGLocus",
            "entity_id": "a1:arg",
            "external_id": "gene1",
            "contig_id": "a1:c",
            "assembly_id": "a1",
            "start": 20,
            "end": 50,
            "strand": "+",
            "coordinate_system": "0-based-half-open",
        },
        {
            "entity_type": "ARGLocus",
            "entity_id": "a2:arg",
            "external_id": "gene1",
            "contig_id": "a2:c",
            "assembly_id": "a2",
            "start": 10,
            "end": 40,
            "strand": "-",
            "coordinate_system": "0-based-half-open",
        },
        {
            "entity_type": "MGERegion",
            "entity_id": "a1:mge",
            "contig_id": "a1:c",
            "assembly_id": "a1",
            "start": 0,
            "end": 100,
            "coordinate_system": "0-based-half-open",
        },
        {
            "entity_type": "ARGConcept",
            "entity_id": "ARO:1",
            "database": "CARD",
            "database_version": "test-v1",
        },
    ]
    graph = ProvenanceGraph()
    graph.add("raw", "raw_input", sha256="a" * 64)
    graph.add("db-v1", "database", sha256="b" * 64, database_version="test-v1")
    graph.add("annotation-run", "operation", parents=["raw", "db-v1"], parameters={"mode": "test"})
    graph.add("output", "tool_output", parents=["annotation-run"], sha256="c" * 64)
    graph.add("figure", "figure", parents=["output"])
    evidence = pd.DataFrame(
        [
            {"evidence_id": "import", "evidence_type": "imported_metadata"},
            {"evidence_id": "bin", "evidence_type": "binning"},
            {
                "evidence_id": "annotation",
                "evidence_type": "sequence_annotation",
                "source_tool": "reference-caller",
                "tool_version": "1",
                "database": "CARD",
                "database_version": "test-v1",
                "original_score": 1e-20,
                "score_type": "evalue",
                "assay_status": "performed",
            },
            {"evidence_id": "overlap", "evidence_type": "coordinate_overlap"},
            {
                "evidence_id": "host",
                "evidence_type": "external_host_prediction",
                "source_tool": "external-tool",
                "tool_version": "2",
                "database": "reference",
                "database_version": "v3",
                "original_score": 0.87,
                "score_type": "tool_score",
            },
        ]
    )
    evidence["parameter_hash"] = "e" * 64
    evidence["input_hash"] = "a" * 64
    evidence["output_hash"] = "c" * 64
    links = [
        ("Sample", "s1", "contains", "Assembly", "a1", "import", "observed"),
        ("Sample", "s2", "contains", "Assembly", "a2", "import", "observed"),
        ("Assembly", "a1", "contains", "Contig", "a1:c", "import", "observed"),
        ("Assembly", "a2", "contains", "Contig", "a2:c", "import", "observed"),
        ("Contig", "a1:c", "binned_into", "MAG", "m1", "bin", "inferred_membership"),
        ("Contig", "a2:c", "binned_into", "MAG", "m2", "bin", "inferred_membership"),
        ("ARGLocus", "a1:arg", "located_on", "Contig", "a1:c", "import", "observed"),
        ("ARGLocus", "a2:arg", "located_on", "Contig", "a2:c", "import", "observed"),
        ("MGERegion", "a1:mge", "located_on", "Contig", "a1:c", "import", "observed"),
        (
            "ARGLocus",
            "a1:arg",
            "annotated_as",
            "ARGConcept",
            "ARO:1",
            "annotation",
            "imported_prediction",
        ),
        (
            "ARGLocus",
            "a2:arg",
            "annotated_as",
            "ARGConcept",
            "ARO:1",
            "annotation",
            "imported_prediction",
        ),
        ("ARGLocus", "a1:arg", "overlaps", "MGERegion", "a1:mge", "overlap", "mapped"),
        ("MGERegion", "a1:mge", "predicted_host", "MAG", "m1", "host", "imported_prediction"),
    ]
    relations = pd.DataFrame(
        [
            dict(
                zip(
                    [
                        "source_type",
                        "source_id",
                        "relation_type",
                        "target_type",
                        "target_id",
                        "evidence_id",
                        "relation_status",
                    ],
                    values,
                )
            )
            | {"relation_id": f"r{i}", "scope": "assembly", "provenance_id": "output"}
            for i, values in enumerate(links)
        ]
    )
    return {
        "entities": pd.DataFrame(rows),
        "relations": relations,
        "evidence": evidence,
        "provenance_graph": graph,
    }


@pytest.fixture
def project(components):
    assay = SparseThetaData(
        [[4], [2]],
        obs_names=["s1", "s2"],
        var_names=["ARO:1"],
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
    )
    return tv.MuThetaData({"arg": assay}, **components)


def test_draft_contract_and_complete_hand_sized_project(project):
    assert THETASPEC_VERSION == "1.0"
    assert project.validate_semantics().issues == []
    assert project.samples == ["s1", "s2"]
    assert len(project.entities) == 12
    assert project.provenance_graph.ancestors("figure").keys() == {
        "raw",
        "db-v1",
        "annotation-run",
        "output",
        "figure",
    }


def test_native_numeric_strings_and_identifiers_survive_project_roundtrip(project, tmp_path):
    native = pd.DataFrame(
        {"local_id": ["001", "002"], "evalue": ["1e-30", "0.0"], "length": ["347", "426"]}
    )
    project.tables["native"] = native
    path = tv.io.save_mtdata(project, tmp_path / "native-text")
    restored = tv.io.load_mtdata(path)
    pd.testing.assert_frame_equal(native, restored.tables["native"], check_dtype=False)


@pytest.mark.parametrize(
    "fault",
    [
        "endpoint",
        "evidence",
        "lineage",
        "duplicate_id",
        "coordinate",
        "contig",
        "assembly",
        "prediction",
    ],
)
def test_structural_errors_are_rejected_not_silently_dropped(components, fault):
    if fault == "endpoint":
        components["relations"].loc[0, "source_id"] = "absent"
    elif fault == "evidence":
        components["relations"].loc[0, "evidence_id"] = "absent"
    elif fault == "lineage":
        components["relations"].loc[0, "provenance_id"] = "absent"
    elif fault == "duplicate_id":
        components["entities"].loc[9, "entity_id"] = "a1:arg"
    elif fault == "coordinate":
        components["entities"].loc[8, "end"] = 1001
    elif fault == "contig":
        components["relations"].loc[6, "target_id"] = "a2:c"
    elif fault == "assembly":
        components["entities"].loc[6, "assembly_id"] = "a2"
    elif fault == "prediction":
        components["relations"].loc[12, "relation_status"] = "observed"
    with pytest.raises(ValidationError):
        RelationalState(**components)


def test_unknown_annotation_versions_preserved_but_not_certified(components):
    components["evidence"].loc[2, "database_version"] = None
    state = RelationalState(**components)
    report = state.validate(strict=False)
    assert any(x["field"] == "database_version" for x in report.issues)
    with pytest.raises(ValidationError, match="incomplete"):
        state.validate()
    assert state.evidence.table.loc[2, "original_score"] == 1e-20


def test_unperformed_assay_cannot_be_a_negative():
    frame = pd.DataFrame(
        {
            "evidence_id": ["e"],
            "evidence_type": ["hi_c"],
            "assay_status": ["not_performed"],
            "outcome": [None],
        }
    )
    assert pd.isna(EvidenceStore(frame).table.outcome.iloc[0])
    frame["outcome"] = "negative"
    with pytest.raises(ValidationError, match="unperformed"):
        EvidenceStore(frame)


@pytest.mark.parametrize("method", ["subset", "subset_samples"])
def test_sample_subset_cascades_loci_relations_and_keeps_source_lineage(project, method):
    selected = getattr(project, method)(samples=["s1"])
    assert selected.samples == ["s1"]
    assert ("ARGLocus", "a2:arg") not in selected.entities.keys
    assert ("Contig", "a2:c") not in selected.entities.keys
    assert ("MAG", "m2") not in selected.entities.keys
    assert selected.validate_semantics().issues == []
    assert "raw" in selected.provenance_graph.nodes
    assert len(project.entities) == 12


def test_mag_subset_uses_membership_without_relabelling_mag_as_sample(project):
    selected = project.subset_entities({"MAG": ["m1"]})
    assert ("ARGLocus", "a1:arg") in selected.entities.keys
    assert ("ARGLocus", "a2:arg") not in selected.entities.keys
    assert tv.integrate.mag_feature_context(selected).mag_id.tolist() == ["m1"]
    assert selected.validate_semantics().issues == []


def test_coassembly_subset_preserves_shared_assembly_scope(components):
    entities, relations = components["entities"], components["relations"]
    entities.loc[entities.entity_id.eq("a1"), "strategy"] = "coassembly"
    entities.loc[entities.entity_id.eq("a1"), "sample_id"] = None
    entities.loc[entities.assembly_id.eq("a1"), "sample_id"] = None
    extra = relations.iloc[[0]].copy()
    extra["relation_id"], extra["source_id"] = "co-input", "s2"
    extra["relation_type"] = "contributes_to"
    components["relations"] = pd.concat([relations, extra], ignore_index=True)
    selected = RelationalState(**components).subset({"Sample": ["s2"]})
    assert ("Assembly", "a1") in selected.entities.keys
    assert ("Contig", "a1:c") in selected.entities.keys
    assert ("ARGLocus", "a1:arg") in selected.entities.keys
    selected.validate()


def test_native_and_json_roundtrip_preserve_stores_scores_and_graph(project, tmp_path):
    project.loss_report.add(
        "legacy_field", "not expressible", disposition="retained_as_external_reference"
    )
    path = tv.io.save_mtdata(project, tmp_path / "typed")
    variants = [
        tv.io.load_mtdata(path),
        tv.MuThetaData.from_dict(json.loads(json.dumps(project.to_dict()))),
    ]
    for loaded in variants:
        assert loaded.entities.keys == project.entities.keys
        assert loaded.provenance_graph.to_dict() == project.provenance_graph.to_dict()
        assert loaded.evidence.table.original_score.dropna().tolist() == [1e-20, 0.87]
        assert loaded.loss_report.to_dict() == project.loss_report.to_dict()
        assert isinstance(loaded["arg"], SparseThetaData)
        assert loaded["arg"].unit == "reads"


def test_original_host_score_remains_tool_specific(project):
    result = tv.integrate.query_relations(project, evidence_type="external_host_prediction")
    assert result.original_score.tolist() == [0.87]
    assert result.score_type.tolist() == ["tool_score"]
    assert result.relation_status.tolist() == ["imported_prediction"]
    context = tv.integrate.mag_feature_context(project)
    assert list(zip(context.mag_id, context.feature_id)) == [("m1", "ARO:1"), ("m2", "ARO:1")]
    trace = tv.integrate.trace_entity(project, "ARGLocus", "a1:arg")
    assert "db-v1" in trace["lineage"] and "raw" in trace["lineage"]


def test_graph_rejects_cycles_dangling_and_reused_ids():
    graph = ProvenanceGraph()
    graph.add("raw", "raw_input", sha256="a" * 64)
    with pytest.raises(ValidationError, match="already exists"):
        graph.add("raw", "raw_input", sha256="b" * 64)
    with pytest.raises(ValidationError, match="dangling"):
        graph.add("out", "result", parents=["missing"])
    with pytest.raises(ValidationError, match="cycle"):
        ProvenanceGraph(
            {"a": {"kind": "operation"}, "b": {"kind": "result"}}, [("a", "b"), ("b", "a")]
        )
    assert set(graph.nodes) == {"raw"}  # failed mutations are atomic
    crate = graph.to_ro_crate()
    assert crate["@graph"][0]["@id"] == "ro-crate-metadata.json"


def test_relational_merge_preserves_namespaced_unit_and_database_conflicts(
    project, monkeypatch, tmp_path
):
    other = project.copy()
    other["arg"].uns["thetaspec_measurement"]["unit"] = "CPM"
    other["arg"].uns["thetaspec_measurement"]["measurement_type"] = "normalized_abundance"
    entities = other.entities.table
    entities.loc[entities.entity_type.eq("ARGConcept"), "database_version"] = "test-v2"
    other.relational.entities = EntityStore(entities)
    evidence = other.evidence.table
    evidence.loc[evidence.evidence_type.eq("sequence_annotation"), "database_version"] = "test-v2"
    other.relational.evidence = EvidenceStore(evidence)
    other.provenance_graph.add("db-v2", "database", sha256="d" * 64, database_version="test-v2")
    other.provenance_graph.add("updated-run", "operation", parents=["raw", "db-v2"])
    other.provenance_graph.add("updated-output", "tool_output", parents=["updated-run"])
    relations = other.relations.table
    relations.loc[relations.relation_type.eq("annotated_as"), "provenance_id"] = "updated-output"
    other.relational.relations = RelationStore(relations)
    from scipy.sparse import csr_matrix

    monkeypatch.setattr(
        csr_matrix, "toarray", lambda *a, **kw: pytest.fail("merge densified sparse matrix")
    )
    merged = tv.integrate.merge_projects({"cohort-A": project, "cohort-B": other})
    assert ("ARGLocus", "cohort-A::a1:arg") in merged.entities.keys
    assert ("ARGLocus", "cohort-B::a1:arg") in merged.entities.keys
    assert merged["cohort-A::arg"].unit == "reads"
    assert merged["cohort-B::arg"].unit == "CPM"
    assert set(merged.relational.conflicts.kind) == {"measurement", "concept_context"}
    assert merged.validate_semantics().issues == []
    saved = tv.io.save_mtdata(merged, tmp_path / "merged")
    loaded = tv.io.load_mtdata(saved)
    assert loaded.entities.keys == merged.entities.keys
    assert len(loaded.relational.conflicts) == 2


@pytest.mark.parametrize("sparse", [False, True])
@pytest.mark.parametrize("inplace", [False, True])
def test_measurement_conversion_is_traced_and_raw_units_retained(sparse, inplace):
    cls = SparseThetaData if sparse else tv.ThetaData
    source = cls([[1, 3]], entity_type="Sample", measurement_type="read_count", unit="reads")
    result = tv.pp.relative_abundance(source, copy=not inplace)
    assert result.unit == "fraction"
    assert result.uns["layer_measurements"]["counts"]["unit"] == "reads"
    assert result.uns["measurement_history"][-1]["input"]["unit"] == "reads"
    if not inplace:
        assert source.unit == "reads"
    assert result.X.shape == (1, 2)


def test_typed_merge_refuses_unknown_or_incompatible_units_and_preserves_known(project):
    first = project["arg"]
    second = first.copy()
    second.uns["thetaspec_measurement"]["unit"] = "CPM"
    with pytest.raises(ValidationError, match="unit conflict"):
        tv.integrate.merge_tdata([first, second], sample_prefix=True)
    second.uns.pop("thetaspec_measurement")
    with pytest.raises(ValidationError, match="unit conflict"):
        tv.integrate.merge_tdata([first, second], sample_prefix=True)
    result = tv.integrate.merge_tdata([first, first], sample_prefix=True, sparse=True)
    assert result.unit == "reads"


def test_catalogue_has_mag_entities_not_fabricated_biological_samples(tmp_path):
    c = tv.catalogue.Catalogue(
        pd.DataFrame({"genome_id": ["m1", "m2"], "catalogue_name": ["cold", "hot"]})
    )
    c.add_annotations(
        "arg",
        pd.DataFrame({"genome_id": ["m1"], "entity_id": ["gene"], "feature_id": ["ARO:1"]}),
        complete_genomes=["m1", "m2"],
    )
    p = c.to_mtdata()
    assert p.samples == [] and p.sample_metadata.empty
    assert p["arg"].entity_type == "MAG"
    assert p.entities.keys == {("MAG", "m1"), ("MAG", "m2")}
    selected = p.subset_entities({"MAG": ["m1"]})
    assert selected["arg"].obs_names.tolist() == ["m1"]
    restored = tv.catalogue.Catalogue.from_mtdata(selected)
    assert restored.genomes.index.tolist() == ["m1"]


def test_framework_scope_is_machine_readable_without_support_inflation() -> None:
    rows = {row["component"]: row for row in tv.capabilities.framework_inventory()}
    assert rows["bgc"]["role"] == rows["defense"]["role"] == "extension"
    assert rows["GCMeta"]["role"] == "interoperability_case"
    assert rows["wastewater_case"]["role"] == "primary_case"
    assert rows["numerical methods"]["formal_support"] is True
    assert rows["ThetaSpec"]["formal_support"] is False
    assert rows["mag"]["formal_support"] is False
    assert all(row["publication_allowed"] == row["formal_support"] for row in rows.values())
    assert tv.workflow.Workflow is tv.workflows.Workflow
    assert tv.stats.alpha_diversity is tv.diversity.alpha_diversity


def test_dbcan_unmapped_columns_and_native_input_survive_project_roundtrip(tmp_path):
    path = tmp_path / "overview.txt"
    path.write_text(
        "Gene ID\tHMMER\t#ofTools\textra_native_field\ngene1\tGH5(1-20)\t1\tretained-value\n"
    )
    evidence = tv.cazyme.read_dbcan_annotations(path, genome_id="m1")
    assert "extra_native_field" in evidence.attrs["native_table"]["columns"]
    assert any(
        issue["field"] == "extra_native_field" for issue in evidence.attrs["loss_report"]["issues"]
    )
    c = tv.catalogue.Catalogue(pd.DataFrame({"genome_id": ["m1"], "catalogue_name": ["cold"]}))
    c.add_annotations("cazyme", evidence, complete_genomes=["m1"])
    saved = tv.io.save_mtdata(c.to_mtdata(), tmp_path / "native")
    restored = tv.catalogue.Catalogue.from_mtdata(tv.io.load_mtdata(saved))
    assert restored.native_annotations["cazyme"].extra_native_field.tolist() == ["retained-value"]
    assert restored.annotation_import_reports["cazyme"]["source"]["sha256"]


def test_gcmeta_mag_identity_sets_are_separate_from_species_clusters():
    c = tv.catalogue.Catalogue(
        pd.DataFrame(
            {
                "genome_id": ["m1", "m1", "m2", "m3"],
                "catalogue_name": ["cold", "hot", "cold", "hot"],
                "global_species_cluster": ["S", "S", "S", "T"],
            }
        )
    )
    result = tv.catalogue.compare_biomes(c)
    assert result.shared_mags == ("m1",)
    assert result.unique_mags == {"cold": ("m2",), "hot": ("m3",)}
    assert result.shared == ("S",)
    assert tv.catalogue.core_prevalent_genes is not None


def test_reported_retained_native_fields_are_distinct_from_unresolved_losses():
    report = LossReport()
    report.add("native_extra", "outside projection", disposition="retained_in_native_table")
    state = RelationalState(loss_report=report)
    assert len(state.validate().issues) == 1
    report.add("unit", "unknown")
    state = RelationalState(loss_report=report)
    with pytest.raises(ValidationError, match="incomplete"):
        state.validate()


def test_unperformed_evidence_does_not_support_observed_relation(components):
    components["evidence"].loc[0, "assay_status"] = "not_performed"
    with pytest.raises(ValidationError, match="unperformed assay"):
        RelationalState(**components)


def test_unknown_schema_requires_migration_and_legacy_data_is_not_relabelled():
    with pytest.raises(ValidationError, match="migration"):
        RelationalState(schema_version="9.0")
    legacy = tv.MuThetaData({"legacy": tv.ThetaData([[1]])})
    restored = tv.MuThetaData.from_dict(legacy.to_dict())
    assert len(restored.entities) == len(restored.relations) == 0
    assert restored["legacy"].entity_type is None
    with pytest.raises(ValidationError, match="incomplete"):
        restored.validate_semantics()


def test_unknown_nested_metadata_is_detached_and_measurement_history_is_immutable():
    raw = pd.DataFrame({"entity_type": ["MAG"], "entity_id": ["m"], "extra": [{"labels": ["A"]}]})
    store = EntityStore(raw)
    raw.extra.iloc[0]["labels"].append("B")
    view = store.table
    assert view.extra.iloc[0] == {"labels": ["A"]}
    view.extra.iloc[0]["labels"].append("C")
    assert store.table.extra.iloc[0] == {"labels": ["A"]}
    source = tv.ThetaData(
        [[1, 3]], entity_type="Sample", measurement_type="read_count", unit="reads"
    )
    converted = tv.pp.relative_abundance(source)
    converted.uns["thetaspec_measurement"]["unit"] = "changed-by-user"
    assert converted.uns["measurement_history"][0]["output"]["unit"] == "fraction"
