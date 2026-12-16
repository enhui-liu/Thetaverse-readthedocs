"""The published comparison must point to real APIs, adapters and test evidence."""

from __future__ import annotations

import copy
import hashlib
import importlib
import json
import runpy
from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.capabilities import (
    SOURCES,
    agent_catalog,
    capability_contracts,
    capability_matrix,
    check_capability_contract,
    get_capability_contract,
    plan_tool,
)
from thetaverse.core.exceptions import ValidationError
from thetaverse.external import PYECO_BRIDGES, RUNNERS

ROOT = Path(__file__).resolve().parents[1]


def test_all_capabilities_resolve_to_implemented_interfaces_and_tests():
    rows = capability_matrix()
    assert len(rows) == len({r["id"] for r in rows}) == 40
    for row in rows:
        for path in row["apis"]:
            module, symbol = path.rsplit(".", 1)
            obj = importlib.import_module(module)
            assert symbol in obj.__all__, path
            assert callable(getattr(obj, symbol)), path
        assert set(row["runners"]) <= set(RUNNERS)
        assert set(row["bridges"]) <= set(PYECO_BRIDGES)
        assert set(row["sources"]) <= set(SOURCES)
        for test in row["tests"]:
            assert (ROOT / "tests" / test).is_file(), test
    rows[0]["apis"].clear()
    assert capability_matrix()[0]["apis"]


def test_agent_catalog_and_planning_do_not_execute_programs(monkeypatch):
    import subprocess

    monkeypatch.setattr(
        subprocess, "run", lambda *a, **kw: pytest.fail("planning executed a process")
    )
    catalog = agent_catalog()
    assert len(catalog["runners"]) == len(RUNNERS)
    assert len(catalog["contracts"]) == len(capability_contracts())
    json.dumps(catalog)
    plan = plan_tool("megahit", {"reads_1": "reads with spaces.fq", "output_dir": "result"})
    assert "reads with spaces.fq" in plan["argv"]
    assert not plan["executed"] and not plan["verified"]
    with pytest.raises(ValueError):
        plan_tool("megahit", {}, builder="run")


def test_mag_capability_contracts_are_versioned_and_honest():
    contracts = capability_contracts()
    assert len(contracts) == len({row["id"] for row in contracts}) == 12
    for row in contracts:
        assert row["version"]
        assert row["input_state"]
        assert row["output_state"]
        assert row["failure_modes"]
        assert row["evidence_boundary"]
    assert get_capability_contract("mag.dereplicate")["reference_profile_support"] is False
    assert get_capability_contract("mag.abundance")["reference_profile_support"] is False
    assert "drep" in get_capability_contract("mag.dereplicate")["required_tools"]
    assert "coverm" in get_capability_contract("mag.abundance")["required_tools"]
    with pytest.raises(KeyError):
        get_capability_contract("mag.not_real")


def test_contract_enforcement_status_and_declared_only_fail_closed():
    enforced = {"mag.validate_inputs", "mag.qc", "mag.relations", "mag.bundle"}
    for row in capability_contracts():
        expected = "enforced" if row["id"] in enforced else "declared_only"
        assert row["enforcement_status"] == expected
    assert check_capability_contract("mag.assemble", {}) == ["contract_not_enforced_declared_only"]
    assert check_capability_contract("mag.unknown", {}) == ["contract_not_enforced_declared_only"]


def _valid_input_state(tmp_path):
    inputs = []
    for role, sequence in (("R1", "ACGT"), ("R2", "TGCA")):
        path = tmp_path / f"reads_{role}.fastq"
        path.write_text(f"@read1/{role[-1]}\n{sequence}\n+\nIIII\n", encoding="utf-8")
        inputs.append(
            {
                "path": str(path),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "size_bytes": path.stat().st_size,
                "role": role,
            }
        )
    return {
        "inputs": inputs,
        "data_license": "CC-BY-4.0",
        "pairing_valid": True,
        "input_hashes_valid": True,
        "pairing_report": {
            "method": "full_fastq_records",
            "full_pairing_checked": True,
            "record_count": 1,
            "pairing_valid": True,
        },
    }


def test_validate_inputs_contract_independently_verifies_files_and_pairing_report(tmp_path):
    state = _valid_input_state(tmp_path)
    assert check_capability_contract("mag.validate_inputs", state) == []

    for method in ("full_fastq_records", "fastq_header_ids"):
        candidate = copy.deepcopy(state)
        candidate["pairing_report"]["method"] = method
        assert check_capability_contract("mag.validate_inputs", candidate) == []

    without_sizes = copy.deepcopy(state)
    for record in without_sizes["inputs"]:
        record.pop("size_bytes")
    assert check_capability_contract("mag.validate_inputs", without_sizes) == []

    assert "data_license_placeholder" in check_capability_contract(
        "mag.validate_inputs", {**state, "data_license": "REPLACE_ME"}
    )
    assert "pairing_valid_required" in check_capability_contract(
        "mag.validate_inputs", {**state, "pairing_valid": False}
    )
    assert "input_hashes_valid_required" in check_capability_contract(
        "mag.validate_inputs", {**state, "input_hashes_valid": False}
    )


def test_validate_inputs_contract_rejects_bad_files_hashes_sizes_roles_and_paths(tmp_path):
    state = _valid_input_state(tmp_path)

    missing = copy.deepcopy(state)
    missing["inputs"][1]["path"] = str(tmp_path / "missing.fastq")
    assert "input_file_missing:1" in check_capability_contract("mag.validate_inputs", missing)

    directory = copy.deepcopy(state)
    directory["inputs"][1]["path"] = str(tmp_path)
    assert "input_not_regular_file:1" in check_capability_contract("mag.validate_inputs", directory)

    empty_path = tmp_path / "empty.fastq"
    empty_path.write_bytes(b"")
    empty = copy.deepcopy(state)
    empty["inputs"][1].update(
        path=str(empty_path),
        sha256=hashlib.sha256(b"").hexdigest(),
        size_bytes=0,
    )
    assert "input_file_empty:1" in check_capability_contract("mag.validate_inputs", empty)

    wrong_hash = copy.deepcopy(state)
    wrong_hash["inputs"][1]["sha256"] = "c" * 64
    assert "input_sha256_mismatch:1" in check_capability_contract("mag.validate_inputs", wrong_hash)

    wrong_size = copy.deepcopy(state)
    wrong_size["inputs"][1]["size_bytes"] += 1
    assert "input_size_mismatch:1" in check_capability_contract("mag.validate_inputs", wrong_size)

    invalid_size = copy.deepcopy(state)
    invalid_size["inputs"][1]["size_bytes"] = True
    assert "input_size_invalid:1" in check_capability_contract("mag.validate_inputs", invalid_size)

    wrong_roles = copy.deepcopy(state)
    wrong_roles["inputs"][1]["role"] = "R1"
    role_errors = check_capability_contract("mag.validate_inputs", wrong_roles)
    assert "input_role_duplicate:R1" in role_errors
    assert "r1_r2_roles_required" in role_errors

    duplicate_path = copy.deepcopy(state)
    duplicate_path["inputs"][1].update(
        path=duplicate_path["inputs"][0]["path"],
        sha256=duplicate_path["inputs"][0]["sha256"],
        size_bytes=duplicate_path["inputs"][0]["size_bytes"],
    )
    path_errors = check_capability_contract("mag.validate_inputs", duplicate_path)
    assert "input_path_duplicate:1" in path_errors
    assert "at_least_two_distinct_input_sha256_required" in path_errors

    one_input = copy.deepcopy(state)
    one_input["inputs"] = one_input["inputs"][:1]
    assert "inputs_count_invalid" in check_capability_contract("mag.validate_inputs", one_input)

    three_inputs = copy.deepcopy(state)
    three_inputs["inputs"].append(copy.deepcopy(three_inputs["inputs"][0]))
    assert "inputs_count_invalid" in check_capability_contract("mag.validate_inputs", three_inputs)


@pytest.mark.parametrize(
    ("updates", "error"),
    [
        ({"method": "header_only"}, "pairing_report_method_invalid"),
        ({"full_pairing_checked": False}, "pairing_report_full_pairing_checked_required"),
        ({"record_count": 0}, "pairing_report_record_count_invalid"),
        ({"record_count": True}, "pairing_report_record_count_invalid"),
        ({"record_count": "1"}, "pairing_report_record_count_invalid"),
        ({"pairing_valid": False}, "pairing_report_pairing_valid_required"),
    ],
)
def test_validate_inputs_contract_requires_complete_pairing_report(tmp_path, updates, error):
    state = _valid_input_state(tmp_path)
    state["pairing_report"].update(updates)
    assert error in check_capability_contract("mag.validate_inputs", state)


def test_validate_inputs_contract_rejects_missing_or_invalid_pairing_report(tmp_path):
    state = _valid_input_state(tmp_path)
    missing = copy.deepcopy(state)
    missing.pop("pairing_report")
    assert "pairing_report_missing" in check_capability_contract("mag.validate_inputs", missing)
    assert "pairing_report_invalid" in check_capability_contract(
        "mag.validate_inputs", {**state, "pairing_report": "passed"}
    )


def test_qc_contract_validates_quality_and_requires_explicit_mimag_evidence():
    quality = pd.DataFrame(
        {
            "genome": ["m1", "m2"],
            "completeness": [95.0, 90.0],
            "contamination": [2.0, 1.0],
        }
    )
    assert (
        check_capability_contract(
            "mag.qc", {"quality_table": quality, "marker_evidence_complete": True}
        )
        == []
    )
    assert (
        check_capability_contract(
            "mag.qc",
            {"quality_table": quality.to_dict("records"), "marker_evidence_complete": True},
        )
        == []
    )
    assert check_capability_contract(
        "mag.qc", {"quality_table": quality, "marker_evidence_complete": False}
    ) == ["mimag_evidence_incomplete"]
    assert "mimag_evidence_incomplete" in check_capability_contract(
        "mag.qc", {"quality_table": quality}
    )

    invalid = quality.copy()
    invalid.loc[0, "completeness"] = float("nan")
    invalid.loc[1, "contamination"] = 101
    assert "completeness_invalid" in check_capability_contract(
        "mag.qc", {"quality_table": invalid, "marker_evidence_complete": True}
    )
    assert "contamination_invalid" in check_capability_contract(
        "mag.qc", {"quality_table": invalid, "marker_evidence_complete": True}
    )

    duplicate = quality.copy()
    duplicate.loc[1, "genome"] = " m1 "
    assert "genome_id_duplicate" in check_capability_contract(
        "mag.qc", {"quality_table": duplicate, "marker_evidence_complete": True}
    )
    empty = quality.copy()
    empty.loc[0, "genome"] = " "
    assert "genome_id_invalid" in check_capability_contract(
        "mag.qc", {"quality_table": empty, "marker_evidence_complete": True}
    )


@pytest.mark.parametrize("value", [None, "", " ", 7])
def test_qc_contract_rejects_invalid_genome_ids(value):
    quality = pd.DataFrame(
        {
            "genome": [value, "m2"],
            "completeness": [95.0, 90.0],
            "contamination": [2.0, 1.0],
        }
    )
    assert "genome_id_invalid" in check_capability_contract(
        "mag.qc", {"quality_table": quality, "marker_evidence_complete": True}
    )


@pytest.mark.parametrize("column", ["completeness", "contamination"])
@pytest.mark.parametrize("value", ["not-numeric", -1, 101, float("inf"), True])
def test_qc_contract_rejects_nonnumeric_and_out_of_range_metrics(column, value):
    quality = pd.DataFrame(
        {
            "genome": ["m1", "m2"],
            "completeness": [95.0, 90.0],
            "contamination": [2.0, 1.0],
        }
    )
    quality[column] = quality[column].astype(object)
    quality.loc[0, column] = value
    assert f"{column}_invalid" in check_capability_contract(
        "mag.qc", {"quality_table": quality, "marker_evidence_complete": True}
    )


def test_relations_contract_uses_non_strict_semantics_and_reports_blocking_losses():
    project = tv.MuThetaData({})
    assert check_capability_contract("mag.relations", {"project": project}) == []

    project.loss_report.add("annotation_context", "missing", disposition="unresolved")
    errors = check_capability_contract("mag.relations", {"project": project})
    assert any(error.startswith("loss_report_blocking:annotation_context") for error in errors)

    retained = tv.MuThetaData({})
    retained.loss_report.add(
        "native_field", "retained elsewhere", disposition="retained_in_native_table"
    )
    assert check_capability_contract("mag.relations", {"project": retained}) == []

    class DanglingProject:
        loss_report = None

        def validate_semantics(self, *, strict):
            assert strict is False
            raise ValidationError("dangling evidence/provenance reference: relation-1")

    errors = check_capability_contract("mag.relations", {"project": DanglingProject()})
    assert len(errors) == 1
    assert errors[0].startswith("project_semantics_invalid:ValidationError:")
    assert "dangling evidence/provenance reference" in errors[0]


def test_relations_contract_rejects_missing_invalid_blocking_and_dangling_projects():
    assert check_capability_contract("mag.relations", {}) == ["project_missing"]
    assert check_capability_contract("mag.relations", {"project": object()}) == ["project_invalid"]

    class ReportProject:
        def __init__(self, report, loss_report=None):
            self.report = report
            self.loss_report = loss_report

        def validate_semantics(self, *, strict):
            assert strict is False
            return self.report

    assert check_capability_contract("mag.relations", {"project": ReportProject(None)}) == [
        "project_semantics_report_invalid"
    ]
    assert "project_semantics_report_invalid" in check_capability_contract(
        "mag.relations",
        {"project": ReportProject({"blocking_issues": "invalid", "issues": []})},
    )

    blocking = ReportProject(
        {
            "blocking_issues": [{"field": "annotation_context", "reason": "missing"}],
            "issues": [],
        }
    )
    assert "loss_report_blocking:annotation_context: missing" in check_capability_contract(
        "mag.relations", {"project": blocking}
    )

    dangling = ReportProject(
        {"blocking_issues": [], "issues": [{"code": "dangling_reference", "id": "r1"}]}
    )
    assert "dangling_reference:dangling_reference" in check_capability_contract(
        "mag.relations", {"project": dangling}
    )

    class RetainedDanglingLoss:
        def __init__(self):
            self.blocking_issues = []
            self.issues = [
                {
                    "field": "evidence",
                    "reason": "dangling evidence reference",
                    "disposition": "retained_in_native_table",
                }
            ]

    retained_dangling = ReportProject(
        {"blocking_issues": [], "issues": []}, loss_report=RetainedDanglingLoss()
    )
    assert "dangling_reference:evidence: dangling evidence reference" in check_capability_contract(
        "mag.relations", {"project": retained_dangling}
    )


@pytest.fixture
def contained_bundle(tmp_path):
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")
    source = tmp_path / "artifact.txt"
    source.write_text("self-contained fixture", encoding="utf-8")
    project = tv.MuThetaData({}, artifacts={"artifact": tv.Artifact("artifact", source)})
    contained = tv.io.write_project_bundle(
        project, tmp_path / "contained", bundle_mode="self-contained"
    )
    return contained, source


def _bundle_state(path, **extra):
    return {"bundle_path": path, "self_contained": True, **extra}


def _read_bundle_manifest(path):
    return json.loads((path / "manifest.json").read_text(encoding="utf-8"))


def _write_bundle_manifest(path, manifest):
    (path / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def test_bundle_contract_requires_self_contained_payloads_and_integrity(contained_bundle, tmp_path):
    contained, source = contained_bundle
    source.unlink()
    assert (
        check_capability_contract(
            "mag.bundle", _bundle_state(contained, required_files=["artifact"])
        )
        == []
    )
    manifest = _read_bundle_manifest(contained)
    assert (
        check_capability_contract(
            "mag.bundle",
            _bundle_state(contained, required_files=[manifest["artifact_payloads"]["artifact"]]),
        )
        == []
    )

    metadata_source = tmp_path / "metadata.txt"
    metadata_source.write_text("metadata fixture", encoding="utf-8")
    project = tv.MuThetaData({}, artifacts={"artifact": tv.Artifact("artifact", metadata_source)})
    metadata_only = tv.io.write_project_bundle(
        project, tmp_path / "metadata-only", bundle_mode="metadata-only"
    )
    assert check_capability_contract("mag.bundle", _bundle_state(metadata_only)) == [
        "bundle_not_self_contained"
    ]
    assert check_capability_contract(
        "mag.bundle", {"bundle_path": contained, "self_contained": False}
    ) == ["bundle_not_self_contained"]


def test_bundle_contract_rejects_payload_tampering(contained_bundle):
    contained, _ = contained_bundle
    manifest = _read_bundle_manifest(contained)
    payload = contained / manifest["artifact_payloads"]["artifact"]
    payload.write_bytes(b"x" * payload.stat().st_size)
    errors = check_capability_contract("mag.bundle", _bundle_state(contained))
    assert "artifact_payload_sha256_mismatch:artifact" in errors
    assert any(error.startswith("bundle_read_failed:") for error in errors)


@pytest.mark.parametrize(
    ("field", "value", "error"),
    [
        ("size_bytes", 0, "artifact_payload_size_mismatch:artifact"),
        ("sha256", "0" * 64, "artifact_payload_sha256_mismatch:artifact"),
        ("size_bytes", True, "artifact_payload_integrity_invalid:artifact"),
    ],
)
def test_bundle_contract_rejects_bad_recorded_integrity(contained_bundle, field, value, error):
    contained, _ = contained_bundle
    manifest = _read_bundle_manifest(contained)
    manifest["artifact_payload_integrity"]["artifact"][field] = value
    _write_bundle_manifest(contained, manifest)
    assert error in check_capability_contract("mag.bundle", _bundle_state(contained))


def test_bundle_contract_rejects_directory_payloads_and_required_directories(contained_bundle):
    contained, _ = contained_bundle
    manifest = _read_bundle_manifest(contained)
    payload = contained / manifest["artifact_payloads"]["artifact"]
    payload.unlink()
    payload.mkdir()
    errors = check_capability_contract(
        "mag.bundle", _bundle_state(contained, required_files=["artifact"])
    )
    assert "artifact_payload_not_regular_file:artifact" in errors
    assert "required_file_not_regular:artifact" in errors


def test_bundle_contract_rejects_missing_payloads_and_integrity(contained_bundle):
    contained, _ = contained_bundle
    manifest = _read_bundle_manifest(contained)
    payload = contained / manifest["artifact_payloads"]["artifact"]
    payload.unlink()
    errors = check_capability_contract("mag.bundle", _bundle_state(contained))
    assert "artifact_payload_missing:artifact" in errors

    manifest["artifact_payload_integrity"].pop("artifact")
    _write_bundle_manifest(contained, manifest)
    errors = check_capability_contract("mag.bundle", _bundle_state(contained))
    assert "artifact_payload_integrity_missing:artifact" in errors


@pytest.mark.parametrize(
    "relative",
    [
        "../outside.txt",
        "/artifacts/item-0",
        "artifacts/../manifest.json",
        "artifacts//item-0",
        "artifacts/C:/item-0",
    ],
)
def test_bundle_contract_rejects_unsafe_payload_paths(contained_bundle, relative):
    contained, _ = contained_bundle
    manifest = _read_bundle_manifest(contained)
    manifest["artifact_payloads"]["artifact"] = relative
    _write_bundle_manifest(contained, manifest)
    assert "artifact_payload_path_invalid:artifact" in check_capability_contract(
        "mag.bundle", _bundle_state(contained)
    )


def test_bundle_contract_required_files_must_exist_as_regular_files(contained_bundle):
    contained, _ = contained_bundle
    assert "required_file_missing:absent" in check_capability_contract(
        "mag.bundle", _bundle_state(contained, required_files=["absent"])
    )
    required_directory = contained / "artifacts" / "required-directory"
    required_directory.mkdir()
    assert "required_file_not_regular:artifacts/required-directory" in check_capability_contract(
        "mag.bundle",
        _bundle_state(contained, required_files=["artifacts/required-directory"]),
    )


def test_bundle_contract_requires_successful_reload(contained_bundle):
    contained, _ = contained_bundle
    (contained / "entities" / "entities.parquet").write_bytes(b"invalid parquet")
    errors = check_capability_contract("mag.bundle", _bundle_state(contained))
    assert any(error.startswith("bundle_read_failed:") for error in errors)


def test_batch_adjustment_is_exposed_on_public_task_namespace():
    from thetaverse import integrate
    from thetaverse.integrate import _integrate

    assert integrate.correct_batch_effect is _integrate.correct_batch_effect
    assert integrate.batch_summary is _integrate.batch_summary


def test_published_matrix_artifacts_match_the_runtime_catalog():
    module = runpy.run_path(str(ROOT / "docs/_scripts/build_capability_matrix.py"))
    for path, expected in module["artifacts"]().items():
        assert path.read_text(encoding="utf-8") == expected, f"regenerate capability matrix: {path}"


def test_readme_matches_the_required_frozen_text():
    readme = (ROOT / "README.md").read_bytes()
    assert (
        hashlib.sha256(readme).hexdigest()
        == "1146f80b29f37627ece45f72ffc5915667e76fbe83735f0ffd9fc636b9678c86"
    )
    text = readme.decode("utf-8")
    legacy_download = "mosh" + "pit-comparison"
    assert "[Full comparison and validation](docs/usage/capability-matrix.md)" in text
    assert f"[CSV](docs/_static/capabilities/{legacy_download}.csv)" in text
    assert f"[JSON](docs/_static/capabilities/{legacy_download}.json)" in text
