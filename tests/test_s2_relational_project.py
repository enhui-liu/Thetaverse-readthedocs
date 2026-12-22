"""Independent S2 competence cases; synthetic evidence is never biological proof."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import EntityStore, SparseThetaData
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.core.spec import THETASPEC_VERSION


@pytest.fixture
def inputs():
    return {
        "samples": pd.DataFrame({"sample_id": ["s1", "s2"], "site": ["upstream", "downstream"]}),
        "assemblies": pd.DataFrame(
            {
                "assembly_id": ["a1", "a2"],
                "strategy": ["per_sample", "per_sample"],
                "sample_id": ["s1", "s2"],
            }
        ),
        "contigs": pd.DataFrame(
            {"contig_id": ["c", "c"], "assembly_id": ["a1", "a2"], "length": [100, 80]}
        ),
        "genes": pd.DataFrame(
            {
                "gene_id": ["g", "g2", "g"],
                "contig_id": ["c", "c", "c"],
                "assembly_id": ["a1", "a1", "a2"],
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
        "mags": pd.DataFrame({"genome_id": ["m1", "m2"], "assembly_id": ["a1", "a2"]}),
        "membership": pd.DataFrame(
            {"contig_id": ["c", "c"], "genome_id": ["m1", "m2"], "assembly_id": ["a1", "a2"]}
        ),
        "annotations": {
            "function": pd.DataFrame(
                {
                    "gene_id": ["g", "g2", "g"],
                    "assembly_id": ["a1", "a1", "a2"],
                    "feature_id": ["K00001", "K00002", "K00001"],
                    "native_id": ["001", "002", "003"],
                }
            ),
            "arg": pd.DataFrame(
                {
                    "gene_id": ["g"],
                    "assembly_id": ["a1"],
                    "feature_id": ["ARO:fixture"],
                    "score": [1e-20],
                }
            ),
        },
        "annotation_contexts": {
            label: {
                "database": db,
                "database_version": "fixture-v1",
                "source_tool": "fixture-only",
                "tool_version": "fixture-1",
                "parameter_hash": "a" * 64,
                "input_hash": "b" * 64,
                "output_hash": "c" * 64,
                "assay_status": "performed",
                "feature_type": kind,
                **({"score_column": "score", "score_type": "evalue"} if label == "arg" else {}),
            }
            for label, db, kind in [
                ("function", "KEGG", "FunctionConcept"),
                ("arg", "CARD", "ARGConcept"),
            ]
        },
    }


@pytest.fixture
def project(inputs):
    return tv.integrate.build_project("cohort", **inputs)


def cid(kind, natural, scope="project"):
    return tv.integrate.canonical_id("cohort", kind, natural, scope=scope)


@pytest.mark.parametrize("fault", [None, "missing_id", "coordinate_mismatch", "unused_protein"])
def test_native_prodigal_bridge_uses_explicit_ids_not_name_parsing(tmp_path, fault):
    gff, proteins = tmp_path / "genes.gff", tmp_path / "proteins.faa"
    gff.write_text(
        "##gff-version 3\ncontig_with_underscores\tProdigal\tCDS\t1\t9\t.\t+\t0\tID=local;partial=00\n"
    )
    header_id = "different" if fault == "missing_id" else "local"
    end = 12 if fault == "coordinate_mismatch" else 9
    text = f">protein_name_is_unrelated # 1 # {end} # 1 # ID={header_id};partial=00\nMKK\n"
    if fault == "unused_protein":
        text += ">extra # 1 # 9 # 1 # ID=unused;partial=00\nMKK\n"
    proteins.write_text(text)
    if fault:
        with pytest.raises(ValidationError):
            tv.io.read_prodigal_gene_map(gff, proteins)
    else:
        native = tv.io.read_prodigal_gene_map(gff, proteins, tool_version="fixture")
        assert native.gene_id.tolist() == ["protein_name_is_unrelated"]
        assert native.contig_id.tolist() == ["contig_with_underscores"]
        assert native.prodigal_id.tolist() == ["local"]
        assert native.start.iloc[0] == 1
        assert tv.integrate.normalize_gene_coordinates(native).start.iloc[0] == 0
        assert native.attrs["sources"][0]["sha256"] == hashlib.sha256(gff.read_bytes()).hexdigest()


def test_golden_paths_coordinates_and_independent_counts(project):
    assert project.entities.table.entity_type.value_counts().to_dict() == {
        "GeneLocus": 3,
        "Sample": 2,
        "Assembly": 2,
        "Contig": 2,
        "MAG": 2,
        "FunctionConcept": 2,
        "ARGConcept": 1,
    }
    entities = project.entities.table.set_index(["entity_type", "entity_id"])
    assert entities.loc[("GeneLocus", cid("GeneLocus", "g", "a1")), "start"] == 0
    assert entities.loc[("GeneLocus", cid("GeneLocus", "g2", "a1")), "end"] == 100
    functions = tv.integrate.mag_feature_context(project, feature_type="FunctionConcept")
    assert functions.mag_id.tolist().count(cid("MAG", "m1", "a1")) == 2
    assert functions.mag_id.tolist().count(cid("MAG", "m2", "a2")) == 1
    arg = tv.integrate.mag_feature_context(project)
    assert arg.mag_id.tolist() == [cid("MAG", "m1", "a1")]
    assert project.validate_semantics().issues == []
    assert project.tables["raw::annotations::function"].native_id.tolist() == ["001", "002", "003"]
    assert not project.relations.table.relation_type.eq("predicted_host").any()


@pytest.mark.parametrize(
    "fault",
    [
        "ambiguous",
        "duplicate",
        "out_of_bounds",
        "unknown_coordinates",
        "empty_interval",
        "missing_contig",
        "conflicting_gene_keys",
        "unperformed_hit",
        "source_hash",
        "file_hash",
        "input_file_hash",
    ],
)
def test_invalid_inputs_fail_without_mutating_inputs(inputs, fault, tmp_path):
    before = inputs["genes"].copy(deep=True)
    if fault == "ambiguous":
        inputs["annotations"]["function"] = inputs["annotations"]["function"].drop(
            columns="assembly_id"
        )
    elif fault == "duplicate":
        inputs["genes"] = pd.concat([inputs["genes"], inputs["genes"].iloc[[0]]], ignore_index=True)
    elif fault == "out_of_bounds":
        inputs["genes"].loc[0, "end"] = 101
    elif fault == "unknown_coordinates":
        inputs["genes"].loc[0, "coordinate_system"] = "guessed"
    elif fault == "empty_interval":
        inputs["genes"].loc[2, "end"] = 0
    elif fault == "missing_contig":
        inputs["genes"].loc[0, "contig_id"] = "absent"
    elif fault == "conflicting_gene_keys":
        inputs["annotations"]["arg"]["entity_id"] = "different_gene"
    elif fault == "unperformed_hit":
        inputs["annotation_contexts"]["arg"]["assay_status"] = "not_performed"
    elif fault == "file_hash":
        path = tmp_path / "annotation.tsv"
        path.write_text("native fixture")
        inputs["annotation_contexts"]["arg"]["output_file"] = path
    elif fault == "input_file_hash":
        path = tmp_path / "proteins.faa"
        path.write_text(">fixture\nMKK\n")
        inputs["annotation_contexts"]["arg"]["input_files"] = [path]
    else:
        inputs["annotation_contexts"]["arg"]["parameters"] = {"fixture": True}
    invalid = inputs["genes"].copy(deep=True)
    with pytest.raises(ValidationError):
        tv.integrate.build_project("cohort", **inputs)
    pd.testing.assert_frame_equal(inputs["genes"], invalid)
    assert before.iloc[0]["start"] == 1


def test_unknown_context_and_unperformed_are_not_negative(inputs):
    inputs["annotations"]["not_measured"] = pd.DataFrame(columns=["feature_id"])
    inputs["annotation_contexts"]["not_measured"] = {"assay_status": "not_performed"}
    inputs["annotation_contexts"]["arg"].pop("database_version")
    project = tv.integrate.build_project("cohort", **inputs)
    with pytest.raises(ValidationError, match="incomplete"):
        project.validate_semantics()
    runs = project.tables["annotation_runs"].set_index("annotation")
    assert pd.isna(runs.loc["not_measured", "hit_rows"])
    assert not project.relations.table.evidence_id.str.contains("not_measured").any()
    assert project.evidence.table.original_score.dropna().tolist() == [1e-20]


@pytest.mark.parametrize("fault", ["wrong_genome", "duplicate_membership"])
def test_explicit_membership_is_checked(inputs, fault):
    if fault == "wrong_genome":
        inputs["annotations"]["arg"]["genome_id"] = "m2"
    else:
        inputs["membership"] = pd.concat(
            [inputs["membership"], inputs["membership"].iloc[[0]]], ignore_index=True
        )
    with pytest.raises(ValidationError):
        tv.integrate.build_project("cohort", **inputs)


def test_subset_current_tables_and_archival_inputs_are_distinct(project):
    selected = project.subset(samples=[cid("Sample", "s1")])
    assert selected.samples == [cid("Sample", "s1")]
    assert len(selected.tables["gene_map"]) == 2
    assert len(selected.tables["annotations::function"]) == 2
    assert len(selected.tables["raw::genes"]) == 3
    assert selected.validate_semantics().issues == []
    assert len(project.tables["gene_map"]) == 3
    selected.tables["raw::genes"].loc[0, "gene_id"] = "changed"
    assert project.tables["raw::genes"].gene_id.iloc[0] == "g"


def test_nested_pandas_metadata_is_detached_during_subset_and_merge(project):
    source = pd.DataFrame({"value": [{"tokens": ["001"]}]})
    project.uns["nested_frame"] = source
    project.tables["custom_native"] = source
    project.tables["custom_native"].attrs["original"] = pd.DataFrame({"x": [{"parts": [1]}]})
    selected = project.subset_entities({"MAG": [cid("MAG", "m1", "a1")]})
    selected.uns["nested_frame"].loc[0, "value"]["tokens"].append("changed")
    selected.tables["custom_native"].attrs["original"].loc[0, "x"]["parts"].append(2)
    assert project.uns["nested_frame"].loc[0, "value"]["tokens"] == ["001"]
    assert project.tables["custom_native"].attrs["original"].loc[0, "x"]["parts"] == [1]
    merged = tv.integrate.merge_projects({"one": project})
    merged.uns["merge_source_metadata"]["one"]["nested_frame"].loc[0, "value"]["tokens"].append(
        "also changed"
    )
    assert project.uns["nested_frame"].loc[0, "value"]["tokens"] == ["001"]


def test_coassembly_keeps_all_contributors_as_context_without_new_samples(inputs):
    inputs["assemblies"] = pd.DataFrame({"assembly_id": ["a1"], "strategy": ["coassembly"]})
    inputs["assembly_samples"] = pd.DataFrame(
        {"sample_id": ["s1", "s2"], "assembly_id": ["a1", "a1"]}
    )
    for table in ("contigs", "genes", "mags", "membership"):
        inputs[table] = inputs[table].loc[inputs[table].assembly_id.eq("a1")].copy()
    inputs["annotations"]["function"] = inputs["annotations"]["function"].iloc[:2].copy()
    project = tv.integrate.build_project("cohort", **inputs)
    selected = project.subset(samples=[cid("Sample", "s1")])
    assert selected.samples == [cid("Sample", "s1")]
    assert set(selected.entities.ids("Sample")) == {cid("Sample", "s1"), cid("Sample", "s2")}
    assert len(selected.relations.table.query("relation_type == 'contributes_to'")) == 2
    selected.validate_semantics()


def test_archived_assembly_has_contains_relation_without_sample_or_mag_claim():
    project = tv.integrate.build_project(
        "archive",
        assemblies=pd.DataFrame(
            {
                "assembly_id": ["GCA_ARCHIVE"],
                "strategy": ["archived"],
                "bin_status": ["not_assessed"],
            }
        ),
        contigs=pd.DataFrame(
            {"contig_id": ["c1"], "assembly_id": ["GCA_ARCHIVE"], "length": [100]}
        ),
        genes=pd.DataFrame(
            {
                "gene_id": ["g1"],
                "contig_id": ["c1"],
                "assembly_id": ["GCA_ARCHIVE"],
                "start": [0],
                "end": [9],
                "strand": ["+"],
                "coordinate_system": ["0-based-half-open"],
            }
        ),
        annotations={
            "function": pd.DataFrame(
                {"gene_id": ["g1"], "assembly_id": ["GCA_ARCHIVE"], "feature_id": ["GH1"]}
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
    )
    assert project.samples == []
    assert project.entities.ids("MAG") == []
    assert set(project.relations.table.relation_type) == {"contains", "located_on", "annotated_as"}
    assert not project.relations.table.relation_type.eq("binned_into").any()
    project.validate_semantics()


def test_merge_preserves_tables_conflicts_namespaces_and_sparse(project, monkeypatch):
    first = project
    mag = cid("MAG", "m1", "a1")
    first.add_tdata(
        "mag",
        SparseThetaData(
            [[4]],
            obs_names=[mag],
            var_names=["feature"],
            entity_type="MAG",
            measurement_type="gene_count",
            unit="gene_copies",
        ),
    )
    second = first.copy()
    second["mag"].uns["thetaspec_measurement"]["measurement_type"] = "abundance"
    second["mag"].uns["thetaspec_measurement"]["unit"] = "TPM"
    entities = second.entities.table
    entities.loc[entities.entity_type.eq("FunctionConcept"), "database_version"] = "fixture-v2"
    second.relational.entities = EntityStore(entities)
    second.relational.conflicts = pd.DataFrame(
        {"kind": ["existing-conflict"], "detail": [{"kept": ["001"]}]}
    )
    from scipy.sparse import csr_matrix

    monkeypatch.setattr(
        csr_matrix, "toarray", lambda *a, **kw: pytest.fail("unexpected dense conversion")
    )
    merged = tv.integrate.merge_projects({"one": first, "two": second})
    assert set(merged.table_names) == {
        prefix + name for prefix in ["one::", "two::"] for name in first.table_names
    }
    assert (
        merged.tables["one::gene_map"].gene_id.iloc[0]
        == "one::" + first.tables["gene_map"].gene_id.iloc[0]
    )
    assert merged.tables["one::raw::genes"].gene_id.iloc[0] == "g"
    assert "existing-conflict" in set(merged.relational.conflicts.kind)
    assert "measurement" in set(merged.relational.conflicts.kind)
    assert "concept_context" in set(merged.relational.conflicts.kind)
    assert set(merged.evidence.table.project_source_table.dropna()) <= set(merged.table_names)
    merged.validate_semantics(strict=False)
    again = tv.integrate.merge_projects({"combined": merged})
    assert again.entities.table.merge_history.dropna().map(bool).all()
    assert len(again.relational.conflicts) >= len(merged.relational.conflicts)


def test_separately_constructed_catalogue_versions_remain_distinct(inputs):
    first = tv.integrate.build_project("first", **inputs)
    inputs["annotation_contexts"]["function"]["database_version"] = "fixture-v2"
    second = tv.integrate.build_project("second", **inputs)
    merged = tv.integrate.merge_projects({"old": first, "new": second})
    conflicts = merged.relational.conflicts
    assert len(conflicts.query("kind == 'concept_context' and field == 'database_version'")) == 2
    assert len(tv.integrate.mag_feature_context(merged, feature_type="FunctionConcept")) == 6
    assert set(
        merged.entities.table.loc[
            merged.entities.table.entity_type.eq("FunctionConcept"), "database_version"
        ]
    ) == {"fixture-v1", "fixture-v2"}


def test_known_draft_migration_is_explicit_lossless_and_unknown_version_rejected(project, tmp_path):
    source = project.relational.to_payload()
    source["schema_version"] = "1.0-draft.1"
    from thetaverse.core.migration import migrate_relational_payload

    migrated = migrate_relational_payload(source)
    assert source["schema_version"] == "1.0-draft.1"
    assert migrated["schema_version"] == THETASPEC_VERSION == "1.0"
    pd.testing.assert_frame_equal(migrated["entities"], source["entities"])
    pd.testing.assert_frame_equal(migrated["evidence"], source["evidence"])
    assert migrated["provenance_graph"] != source["provenance_graph"]
    again = migrate_relational_payload(migrated)
    assert again["provenance_graph"] == migrated["provenance_graph"]
    pd.testing.assert_frame_equal(again["entities"], migrated["entities"])
    source["schema_version"] = "future-version"
    with pytest.raises(ValidationError, match="no registered"):
        migrate_relational_payload(source)
    legacy = tv.MuThetaData(
        {"legacy": tv.ThetaData(pd.DataFrame([[1]], index=["m"], columns=["f"]))}
    )
    unchanged = tv.io.migrate_project_schema(legacy)
    assert unchanged["legacy"].entity_type is None
    typed = tv.io.migrate_project_schema(
        legacy,
        measurement_declarations={
            "legacy": {
                "entity_type": "MAG",
                "measurement_type": "gene_count",
                "unit": "gene_copies",
            }
        },
    )
    assert typed.samples == [] and typed["legacy"].entity_type == "MAG"
    assert legacy["legacy"].entity_type is None
    typed.validate_semantics()


def test_freeze_migration_from_draft2_is_one_explicit_lineage_hop(project):
    source = project.relational.to_payload()
    source["schema_version"] = "1.0-draft.2"
    from thetaverse.core.migration import migrate_relational_payload

    migrated = migrate_relational_payload(source)
    assert migrated["schema_version"] == THETASPEC_VERSION == "1.0"
    assert source["schema_version"] == "1.0-draft.2"
    pd.testing.assert_frame_equal(migrated["entities"], source["entities"])
    freeze_nodes = [
        n for n in migrated["provenance_graph"]["nodes"].values() if n["kind"] == "schema_freeze"
    ]
    assert len(freeze_nodes) == 1
    assert freeze_nodes[0]["changes"] == ["draft_to_frozen_tag"]
    assert freeze_nodes[0]["interpretation"] == "no biological reinterpretation or database upgrade"
    again = migrate_relational_payload(migrated)
    assert again["provenance_graph"] == migrated["provenance_graph"]


def test_deep_draft1_artifacts_walk_the_chain_to_the_freeze(project):
    source = project.relational.to_payload()
    source["schema_version"] = "1.0-draft.1"
    from thetaverse.core.migration import migrate_relational_payload

    migrated = migrate_relational_payload(source)
    kinds = {n["kind"] for n in migrated["provenance_graph"]["nodes"].values()}
    assert {"schema_migration", "schema_freeze"} <= kinds
    assert migrated["schema_version"] == "1.0"

    from thetaverse.core.migration import migrate_measurement

    legacy_measurement = {
        "entity_type": "Sample",
        "measurement_type": "read_count",
        "unit": "reads",
        "schema_version": "1.0-draft.1",
    }
    walked = migrate_measurement(legacy_measurement)
    assert walked["schema_version"] == "1.0"
    shallow = migrate_measurement({"schema_version": "1.0-draft.2"})
    assert shallow["schema_version"] == "1.0"
    with pytest.raises(ValidationError, match="no registered"):
        migrate_measurement({"schema_version": "0.9-rc1"})


def test_existing_save_load_api_migrates_known_draft_and_retains_native_attrs(project, tmp_path):
    from thetaverse.io._serialize import _integrity_index

    source = tv.io.save_mtdata(project, tmp_path / "old")
    manifest_path = source / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["relational"]["schema_version"] = "1.0-draft.1"
    manifest["integrity"] = _integrity_index(source)
    manifest_path.write_text(json.dumps(manifest))
    before = manifest_path.read_bytes()
    loaded = tv.io.load_mtdata(source)
    assert loaded.schema_version == THETASPEC_VERSION
    assert any(n["kind"] == "schema_migration" for n in loaded.provenance_graph.nodes.values())
    assert loaded.entities.keys == project.entities.keys
    migrated_path = tv.io.migrate_mtdata(source, tmp_path / "current")
    assert tv.io.load_mtdata(migrated_path).schema_version == THETASPEC_VERSION
    assert manifest_path.read_bytes() == before
    native = pd.DataFrame({"label": ["001"]})
    native.attrs["native_output"] = {"tool_version": "fixture", "extra": ["001"]}
    project.tables["attrs_case"] = native
    roundtrip = tv.io.load_mtdata(tv.io.save_mtdata(project, tmp_path / "with_attrs"))
    assert roundtrip.tables["attrs_case"].attrs == native.attrs


def test_legacy_layer_declarations_migrate_without_rewriting_history():
    declaration = {
        "entity_type": "Sample",
        "measurement_type": "read_count",
        "unit": "reads",
        "schema_version": "1.0-draft.1",
        "missing_value_semantics": "unmeasured_is_missing",
    }
    uns = {
        "thetaspec_measurement": declaration,
        "layer_measurements": {"counts": declaration},
        "measurement_history": [{"input": declaration}],
        "schema_migrations": [],
    }
    data = tv.ThetaData(
        [[1, 3]],
        obs_names=["s0"],
        var_names=["f0", "f1"],
        uns=uns,
        layers={"counts": pd.DataFrame([[1.0, 3.0]], index=["s0"], columns=["f0", "f1"])},
    )
    assert data.schema_version == THETASPEC_VERSION
    assert data.uns["layer_measurements"]["counts"]["schema_version"] == THETASPEC_VERSION
    assert data.uns["measurement_history"][0]["input"]["schema_version"] == "1.0-draft.1"
    assert uns["schema_migrations"] == [] and declaration["schema_version"] == "1.0-draft.1"
    explicit = tv.ThetaData(
        [[1]],
        entity_type="MAG",
        measurement_type="gene_count",
        unit="gene_copies",
        schema_version="1.0-draft.1",
    )
    assert explicit.schema_version == THETASPEC_VERSION


def test_bundle_preserves_native_fields_types_slots_and_sparse(project, tmp_path, monkeypatch):
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")
    mag = cid("MAG", "m1", "a1")
    assay = SparseThetaData(
        [[4, 0]],
        obs_names=[mag],
        var_names=["x", "y"],
        entity_type="MAG",
        measurement_type="gene_count",
        unit="gene_copies",
    )
    assay.layers["raw"] = assay.X.copy()
    assay.obsm["embedding"] = pd.DataFrame(
        [[1.5, 2.5]], index=assay.obs_names, columns=["PC1", "PC2"]
    )
    project.add_tdata("mag", assay)
    native = pd.DataFrame(
        {
            "id": ["001", "002"],
            "extra": [{"token": ["01", None]}, {"unknown_field": True}],
            "nullable": pd.Series([1, pd.NA], dtype="Int64"),
            "category": pd.Categorical(["low", "high"], categories=["high", "low"], ordered=True),
        }
    )
    native.attrs = {"native": pd.DataFrame({"id": ["001"]}), "types": ("tuple", np.array([1, 2]))}
    project.tables["extra_native"] = native
    project.uns["nested"] = {
        "array": np.array([np.nan, np.inf]),
        "series": pd.Series(["001"], index=pd.Index(["x"], name="external")),
    }
    project.provenance_graph.add(
        "metadata-path", "metadata", path=tmp_path, native={"$theta": "literal user value"}
    )
    from scipy.sparse import csr_matrix

    monkeypatch.setattr(
        csr_matrix, "toarray", lambda *a, **kw: pytest.fail("bundle densified sparse matrix")
    )
    saved = tv.io.write_project_bundle(project, tmp_path / "open")
    digest = hashlib.sha256((saved / "manifest.json").read_bytes()).hexdigest()
    loaded = tv.io.read_project_bundle(saved, expected_manifest_sha256=digest)
    assert loaded.entities.keys == project.entities.keys
    expected_graph = project.provenance_graph.to_dict()
    # Tagged Path metadata still unpacks as Path; only its local prefix is lost.
    expected_graph["nodes"]["metadata-path"]["path"] = Path(tmp_path.name)
    assert loaded.provenance_graph.to_dict() == expected_graph
    assert any(
        issue["disposition"] == "local-only"
        and issue["field"].startswith("project/provenance_graph")
        for issue in loaded.loss_report.issues
    )
    pd.testing.assert_frame_equal(loaded.relations.table, project.relations.table)
    pd.testing.assert_frame_equal(loaded.tables["extra_native"], native)
    pd.testing.assert_frame_equal(
        loaded.tables["extra_native"].attrs["native"], native.attrs["native"]
    )
    assert isinstance(loaded["mag"], SparseThetaData)
    assert (loaded["mag"].to_scipy() != assay.to_scipy()).nnz == 0
    pd.testing.assert_frame_equal(loaded["mag"].obsm["embedding"], assay.obsm["embedding"])
    np.testing.assert_equal(loaded.uns["nested"]["array"], project.uns["nested"]["array"])
    assert list(saved.glob("entities/*.parquet")) and list(saved.glob("data/*.zarr"))
    assert not list(saved.rglob("*.pickle"))


@pytest.mark.parametrize(
    "fault", ["payload", "omitted_checksum", "traversal", "unknown_schema", "unknown_codec"]
)
def test_bundle_rejects_corruption_before_loading(project, tmp_path, fault):
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")
    saved = tv.io.write_project_bundle(project, tmp_path / "open")
    path = saved / "manifest.json"
    manifest = json.loads(path.read_text())
    if fault == "payload":
        (saved / "entities/entities.parquet").write_bytes(b"corrupt")
    elif fault == "omitted_checksum":
        manifest["integrity"]["files"].pop("entities/entities.parquet")
    elif fault == "traversal":
        manifest["entities"]["path"] = "../outside.parquet"
    elif fault == "unknown_schema":
        manifest["schema_version"] = "999"
    else:
        manifest["value_codec"] = "executable-code"
    path.write_text(json.dumps(manifest))
    with pytest.raises(ParserError):
        tv.io.read_project_bundle(saved)


def test_bundle_loss_report_and_atomic_failed_overwrite(project, tmp_path):
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")
    saved = tv.io.write_project_bundle(project, tmp_path / "open")
    before = (saved / "manifest.json").read_bytes()
    project.uns["unsupported"] = object()
    project.provenance_graph.add("unsupported-node", "metadata", original_value=object())
    with pytest.raises(ValidationError, match="unsupported metadata"):
        tv.io.write_project_bundle(project, saved, overwrite=True)
    assert (saved / "manifest.json").read_bytes() == before
    reported = tv.io.write_project_bundle(project, tmp_path / "reported", on_loss="report")
    loaded = tv.io.read_project_bundle(reported)
    assert loaded.uns["unsupported"] is None
    assert any(
        i["disposition"] == "omitted" and i["field"].endswith("unsupported")
        for i in loaded.loss_report.issues
    )


def test_dense_bundle_empty_tables_axes_and_artifact_payload(project, tmp_path):
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")
    sample_ids = project.samples
    data = tv.ThetaData(
        pd.DataFrame([[0.0, np.nan], [3.0, 4.0]], index=sample_ids, columns=["f1", "f2"]),
        entity_type="Sample",
        measurement_type="abundance",
        unit="TPM",
    )
    data.obsp["distance"] = pd.DataFrame(
        [[0.0, 1.0], [1.0, 0.0]], index=sample_ids, columns=sample_ids
    )
    data.varm["loadings"] = pd.DataFrame([[1], [2]], index=data.var_names, columns=["axis"])
    project.add_tdata("dense", data)
    project.tables["empty_columns"] = pd.DataFrame(index=pd.Index(["001", "002"], name="preserve"))
    project.tables["multi"] = pd.DataFrame(
        {"id": ["001", "002"]},
        index=pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["cohort", "replicate"]),
    )
    project.tables["time_axis"] = pd.DataFrame(
        {"id": ["001", "002"]},
        index=pd.date_range("2024-01-01", periods=2, freq="D", tz="UTC", name="time"),
    )
    artifact = tmp_path / "source.txt"
    artifact.write_text("fixture source")
    project.add_artifact("source", artifact, sample=sample_ids[1])
    selected = project.subset(samples=[sample_ids[0]])
    assert "source" not in selected.artifacts
    saved = tv.io.write_project_bundle(project, tmp_path / "dense", include_artifacts=True)
    loaded = tv.io.read_project_bundle(saved)
    assert loaded.artifacts["source"].path != artifact
    assert loaded.artifacts["source"].path.read_text() == artifact.read_text()
    pd.testing.assert_frame_equal(loaded["dense"].X, data.X)
    pd.testing.assert_frame_equal(loaded["dense"].obsp["distance"], data.obsp["distance"])
    pd.testing.assert_frame_equal(loaded["dense"].varm["loadings"], data.varm["loadings"])
    pd.testing.assert_frame_equal(loaded.tables["empty_columns"], project.tables["empty_columns"])
    pd.testing.assert_frame_equal(loaded.tables["multi"], project.tables["multi"])
    pd.testing.assert_frame_equal(loaded.tables["time_axis"], project.tables["time_axis"])
    merged = tv.integrate.merge_projects({"dense-source": project})
    assert merged["dense-source::dense"].obsp["distance"].index.tolist() == [
        "dense-source::" + name for name in sample_ids
    ]
    assert merged["dense-source::dense"].varm["loadings"].columns.tolist() == ["axis"]
