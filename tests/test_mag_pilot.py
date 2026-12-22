from __future__ import annotations

import copy
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest
from tools.evidence import mag_pilot

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONTAINER_DIGEST = "sha256:" + "0123456789abcdef" * 4


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _database_sha256(path: Path) -> str:
    return mag_pilot._sha256_database(path)[0]


def _write_inputs(tmp_path: Path) -> tuple[Path, Path]:
    r1 = tmp_path / "reads_R1.fastq"
    r2 = tmp_path / "reads_R2.fastq"
    r1.write_text("@read1/1\nACGT\n+\nIIII\n@read2/1\nTGCA\n+\nJJJJ\n", encoding="utf-8")
    r2.write_text("@read1/2\nACGT\n+\nIIII\n@read2/2\nTGCA\n+\nJJJJ\n", encoding="utf-8")
    return r1, r2


def _write_command(tmp_path: Path) -> Path:
    script = tmp_path / "fixture_command.py"
    script.write_text(
        """from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, __SOURCE_ROOT__)

mode = sys.argv[1]
if mode == "negative":
    print(sys.argv[2] if len(sys.argv) > 2 else "expected-failure", file=sys.stderr)
    raise SystemExit(7)
if mode == "nonzero":
    raise SystemExit(4)
kind, output_name, output_format = sys.argv[2:5]
output = pathlib.Path(output_name)
if mode == "missing":
    raise SystemExit(0)
if mode == "malformed":
    output.write_text("{not-json", encoding="utf-8")
    raise SystemExit(0)
if output_format == "json":
    values = {"direct_cli": 1.0, "thetaverse_adapter": 1.0005, "independent_baseline": 0.9995}
    output.write_text(json.dumps({"value": values[kind], "id": "mag-1"}), encoding="utf-8")
elif output_format == "text":
    suffix = {"direct_cli": "  \\r\\n", "thetaverse_adapter": "\\r\\n", "independent_baseline": " \\r\\n"}[kind]
    output.write_bytes(("same" + suffix).encode())
elif output_format == "table":
    value = {"direct_cli": "1.0", "thetaverse_adapter": "1.0005", "independent_baseline": "0.9995"}[kind]
    output.write_text(f"id\\tvalue\\nmag-1\\t{value}\\n", encoding="utf-8")
else:
    raise SystemExit(9)
if kind == "thetaverse_adapter":
    import thetaverse as tv

    bundle_dir = pathlib.Path("project.thetaverse")
    payload = pathlib.Path("synthetic-payload.txt")
    payload.parent.mkdir(parents=True, exist_ok=True)
    payload.write_text("synthetic bundle payload\\n", encoding="utf-8")
    artifact = tv.Artifact("synthetic_payload", payload).record_integrity()
    project = tv.MuThetaData(artifacts={"synthetic_payload": artifact}, name="synthetic-mag-contract")
    tv.io.write_project_bundle(project, bundle_dir, bundle_mode="self-contained")
    pathlib.Path("quality.csv").write_text(
        "genome,completeness,contamination\\nmag-1,95.0,2.0\\n", encoding="utf-8"
    )
""".replace("__SOURCE_ROOT__", repr(str(PROJECT_ROOT / "src"))),
        encoding="utf-8",
    )
    return script


def _make_spec(
    tmp_path: Path,
    *,
    output_format: str = "json",
    text_normalization: list[str] | None = None,
) -> tuple[Path, dict]:
    r1, r2 = _write_inputs(tmp_path)
    script = _write_command(tmp_path)
    databases = []
    for name in mag_pilot.REQUIRED_DATABASES:
        path = tmp_path / f"{name}.db"
        path.mkdir(exist_ok=True)
        (path / "marker.txt").write_bytes(f"database-{name}".encode())
        (path / "taxonomy").mkdir(exist_ok=True)
        databases.append(
            {
                "name": name,
                "path": path.name,
                "sha256": _database_sha256(path),
                "version": "fixture-1",
                "structure_check": {
                    "kind": "required_files",
                    "files": [{"path": "marker.txt", "min_bytes": 1}],
                    "required_directories": ["taxonomy"],
                },
            }
        )
    tools = [
        {
            "name": name,
            "path": str(Path(sys.executable).resolve()),
            "sha256": _sha256(Path(sys.executable).resolve()),
            "version": f"python-{sys.version.split()[0]}",
        }
        for name in mag_pilot.REQUIRED_TOOLS
    ]
    tools.append(
        {
            "name": "fixture_script",
            "path": script.name,
            "sha256": _sha256(script),
            "version": "synthetic-fixture-1",
        }
    )
    paths = {}
    for kind in mag_pilot.PATH_KINDS:
        output_name = f"{kind}.{output_format}"
        declaration = {
            "name": "summary",
            "path": output_name,
            "comparison": {
                "json": "json_tolerance",
                "text": "text_normalization",
                "table": "table_tolerance",
            }[output_format],
            "unit": "synthetic_units",
            "schema": {"type": "object", "fixture": output_format},
        }
        if output_format == "table":
            declaration.update(
                {
                    "columns": ["id", "value"],
                    "key": ["id"],
                    "numeric_columns": ["value"],
                    "delimiter": "\t",
                }
            )
        paths[kind] = {
            "argv": [
                str(Path(sys.executable).resolve()),
                str(script.resolve()),
                "positive",
                kind,
                output_name,
                output_format,
            ],
            "outputs": [declaration],
        }
    paths["independent_baseline"]["implementation"] = {
        "name": "synthetic-independent-baseline",
        "version": "1.0",
        "source": "test_mag_pilot.py",
    }
    spec = {
        "schema": mag_pilot.SCHEMA,
        "run_id": "synthetic-mag-contract",
        "contract_id": "mag.validate_inputs",
        "required_contract_ids": list(mag_pilot.ENFORCED_CONTRACT_IDS),
        "data_state": "synthetic_contract_test",
        "execution_mode": "host",
        "profile": "short_read_single",
        "sample_accession": "SYNTHETIC000001",
        "data_license": "CC0-1.0",
        "inputs": [
            {"path": r1.name, "sha256": _sha256(r1), "role": "R1"},
            {"path": r2.name, "sha256": _sha256(r2), "role": "R2"},
        ],
        "pairing": {
            "layout": "paired_end",
            "sample_accession": "SYNTHETIC000001",
            "r1_role": "R1",
            "r2_role": "R2",
            "method": "full_fastq_records",
        },
        "quality_table": {
            "path": "quality.csv",
            "format": "csv",
            "marker_evidence_complete": True,
        },
        "container": None,
        "tools": tools,
        "databases": databases,
        "parameters": {"threads": 1, "seed": 17},
        "paths": paths,
        "normalization": {"text": text_normalization or []},
        "tolerances": {"absolute": 0.001, "relative": 0.0},
        "acceptance": {
            "output_comparison": "all_declared_outputs",
            "negative_controls": "all_nonzero",
            "tolerances_locked": True,
        },
        "negative_controls": [
            {
                "name": "missing-input",
                "argv": [
                    str(Path(sys.executable).resolve()),
                    str(script.resolve()),
                    "negative",
                    "missing_input",
                ],
                "expected_nonzero": True,
                "expected_reason": "missing_input",
            },
            {
                "name": "invalid-pairing",
                "argv": [
                    str(Path(sys.executable).resolve()),
                    str(script.resolve()),
                    "negative",
                    "invalid_pairing",
                ],
                "expected_nonzero": True,
                "expected_reason": "invalid_pairing",
            },
            {
                "name": "tamper-resume",
                "kind": "harness",
                "expected_reason": "artifact checksum mismatch",
            },
            {
                "name": "corrupt-bundle",
                "kind": "harness",
                "expected_reason": "ProjectBundleIntegrityFailed",
            },
        ],
        "project_bundle": {
            "path": "thetaverse_adapter/project.thetaverse",
            "self_contained": True,
        },
    }
    spec_path = tmp_path / "pilot.json"
    spec_path.write_text(json.dumps(spec, indent=2), encoding="utf-8")
    return spec_path, spec


def _read_report(output_dir: Path) -> dict:
    return json.loads((output_dir / "mag_pilot_report.json").read_text(encoding="utf-8"))


def _reject_execution(*args, **kwargs) -> None:
    raise AssertionError(f"subprocess must not be executed: {args!r} {kwargs!r}")


def test_gate_names_are_p1a_prefixed() -> None:
    assert tuple(f"P1a-G{number}" for number in range(8)) == mag_pilot.GATE_NAMES


def test_validate_inventory_complete_never_executes_and_is_inventory_only(
    tmp_path, monkeypatch
) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert mag_pilot.validate_pilot(spec_path, output_dir) == 0

    report = _read_report(output_dir)
    assert report["status"] == "inventory_complete"
    assert list(report["gates"]) == list(mag_pilot.GATE_NAMES)
    assert report["gates"]["P1a-G0"]["status"] == "pass"
    assert report["gates"]["P1a-G1"]["status"] == "pass"
    assert all(report["gates"][f"P1a-G{number}"]["status"] == "not_run" for number in range(2, 7))
    assert report["pass_scope"] == "inventory_gates_only"
    assert report["evidence_level"] == "inventory_only"
    assert report["execution_authorized"] is False
    assert report["scientific_evidence"] is False
    assert report["synthetic_contract_test"] is True
    assert report["effective_data_state"] == "synthetic_contract_test"
    assert report["e4_closed"] is False
    assert report["execution_mode"] == "host"
    assert report["execution_environment"] == "host_subprocess"
    assert report["pairing"]["full_pairing_checked"] is True
    assert report["pairing"]["record_count"] == 2
    assert all(db["structure_check"]["status"] == "passed" for db in report["databases"])
    assert all(db["structure_check"]["checked_entries"] for db in report["databases"])
    assert report["capability_contract"]["enforcement_status"] == "pending_postconditions"
    assert report["capability_contract"]["gate_passed"] is True
    statuses = {
        contract_id: item["enforcement_status"]
        for contract_id, item in report["capability_contract"]["required_contracts"].items()
    }
    assert statuses == {
        "mag.validate_inputs": "passed",
        "mag.qc": "pending_postcondition",
        "mag.relations": "pending_postcondition",
        "mag.bundle": "pending_postcondition",
    }
    assert report["quality_table_check"]["status"] == "pending"
    assert report["paths"]["independent_baseline"]["implementation"]["name"]
    assert (
        report["paths"]["independent_baseline"]["stage_graph_equivalence"]
        == "not_proven_by_harness"
    )
    assert (output_dir / mag_pilot.TERMINAL_SIDECAR).is_file()
    assert report["project_bundle_check"]["status"] == "declared"
    assert (output_dir / "blockers.tsv").read_text(encoding="utf-8").splitlines() == [
        "gate\tcode\tsubject\tmessage"
    ]


def test_missing_inventory_blocks_run_and_writes_raw_blockers(tmp_path, monkeypatch) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["data_license"] = "REPLACE_ME"
    spec["tools"].pop(0)
    spec["databases"].pop()
    spec["paths"].pop("independent_baseline")
    spec["inputs"][0]["sha256"] = "bad"
    spec.pop("pairing")
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    output_dir = tmp_path / "evidence"
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 2
    )

    report = _read_report(output_dir)
    assert report["status"] == "blocked"
    assert report["failure_class"] == "InventoryBlocked"
    assert report["gates"]["P1a-G0"]["status"] == "fail"
    assert report["gates"]["P1a-G1"]["status"] == "fail"
    assert not (output_dir / "direct_cli").exists()
    assert all(item["gate"].startswith("P1a-G") for item in report["blockers"])
    blocker_text = (output_dir / "blockers.tsv").read_text(encoding="utf-8")
    for code in (
        "missing_license",
        "required_tools_missing",
        "required_databases_missing",
        "missing_path",
        "invalid_checksum",
        "missing_field",
    ):
        assert code in blocker_text


def test_duplicate_input_content_hashes_are_blocked(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    r2 = tmp_path / "reads_R2.fastq"
    r2.write_bytes((tmp_path / "reads_R1.fastq").read_bytes())
    spec["inputs"][1]["sha256"] = _sha256(r2)
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "duplicate_input_contents" for item in report["blockers"])


def test_contract_id_is_not_invented_when_absent_and_rejects_unknown_ids(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec.pop("contract_id")
    spec.pop("required_contract_ids")
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "ready") == 0
    report = _read_report(tmp_path / "ready")
    assert report["capability_contract"]["status"] == "not_declared"
    assert report["capability_contract"]["gate_passed"] is None

    spec["contract_id"] = "mag.not-a-stage"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "blocked") == 2
    report = _read_report(tmp_path / "blocked")
    assert any(item["code"] == "invalid_contract_id" for item in report["blockers"])


def test_multiple_contract_ids_are_preserved_and_deduplicated(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec.pop("contract_id")
    spec["contract_ids"] = ["mag.validate_inputs", "mag.assemble", "mag.assemble"]
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "blocked") == 2
    report = _read_report(tmp_path / "blocked")
    assert any(item["code"] == "duplicate_contract_ids" for item in report["blockers"])

    spec["contract_ids"] = ["mag.validate_inputs", "mag.assemble"]
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "ready") == 0
    report = _read_report(tmp_path / "ready")
    assert report["capability_contract"]["contract_ids"] == ["mag.validate_inputs", "mag.assemble"]
    assert report["capability_contract"]["status"] == "declared"
    statuses = {
        item["contract_id"]: item["enforcement_status"]
        for item in report["capability_contract"]["declared_contracts"]
    }
    assert statuses["mag.validate_inputs"] == "passed"
    assert statuses["mag.assemble"] == "declared_only"
    assert (
        report["capability_contract"]["required_contracts"]["mag.qc"]["enforcement_status"]
        == "pending_postcondition"
    )


def test_required_contracts_must_include_four_enforced_ids(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["required_contract_ids"] = ["mag.validate_inputs"]
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "required_contracts_missing" for item in report["blockers"])


def test_required_contract_checker_errors_block_g1(tmp_path, monkeypatch) -> None:
    spec_path, _ = _make_spec(tmp_path)

    def check(contract_id, state):
        return ["synthetic contract failure"] if contract_id == "mag.validate_inputs" else []

    monkeypatch.setattr(mag_pilot.capabilities, "check_capability_contract", check)
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert report["gates"]["P1a-G1"]["status"] == "fail"
    assert report["capability_contract"]["required_contracts"]["mag.validate_inputs"][
        "enforcement_status"
    ] == ("failed")
    assert any(item["code"] == "capability_contract_failed" for item in report["blockers"])


def test_declared_only_contract_is_not_reported_as_passed(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec.pop("required_contract_ids")
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 0
    report = _read_report(tmp_path / "evidence")
    assert report["capability_contract"]["enforcement_status"] == "declared_only"
    assert report["capability_contract"]["gate_passed"] is None


def test_full_pairing_rejects_a_later_mate_mismatch(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    r2 = tmp_path / "reads_R2.fastq"
    r2.write_text("@read1/2\nACGT\n+\nIIII\n@different/2\nTGCA\n+\nJJJJ\n", encoding="utf-8")
    spec["inputs"][1]["sha256"] = _sha256(r2)
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert report["pairing"]["full_pairing_checked"] is False
    assert any(item["code"] == "pairing_validation_failed" for item in report["blockers"])


@pytest.mark.parametrize(
    "r2_text",
    [
        "@read1/2\nACGT\n+\nIIII\n",
        "@read1/2\nACGT\n+\nIII\n@read2/2\nTGCA\n+\nJJJJ\n",
        "@read1/2\n\n+\n\n@read2/2\nTGCA\n+\nJJJJ\n",
        "@read1\nACGT\n+\nIIII\n@read2/2\nTGCA\n+\nJJJJ\n",
    ],
)
def test_full_pairing_rejects_count_length_empty_and_mate_errors(tmp_path, r2_text: str) -> None:
    spec_path, spec = _make_spec(tmp_path)
    r2 = tmp_path / "reads_R2.fastq"
    r2.write_text(r2_text, encoding="utf-8")
    spec["inputs"][1]["sha256"] = _sha256(r2)
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "pairing_validation_failed" for item in report["blockers"])


def test_full_pairing_supports_gzip_fastq_and_fq(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    for index, suffix in enumerate(("fastq.gz", "fq.gz")):
        source = tmp_path / f"reads_R{index + 1}.fastq"
        target = tmp_path / f"reads_R{index + 1}.{suffix}"
        with gzip.open(target, "wt", encoding="utf-8") as handle:
            handle.write(source.read_text(encoding="utf-8"))
        spec["inputs"][index]["path"] = target.name
        spec["inputs"][index]["sha256"] = _sha256(target)

    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 0
    report = _read_report(tmp_path / "evidence")
    assert report["pairing"]["full_pairing_checked"] is True
    assert report["pairing"]["record_count"] == 2


@pytest.mark.parametrize(
    ("r1_text", "r2_text"),
    [
        (
            "@read1\nACGT\n+\nIIII\n",
            "@read2\nACGT\n+\nIIII\n",
        ),
        (
            "@read1 1:N:0:ACGT\nACGT\n+\nIIII\n@read2 1:N:0:TGCA\nTGCA\n+\nJJJJ\n",
            "@read1 2:N:0:ACGT\nACGT\n+\nIIII\n@read2 2:N:0:TGCA\nTGCA\n+\nJJJJ\n",
        ),
    ],
)
def test_full_pairing_accepts_trailing_and_illumina_mate_ids(
    tmp_path, r1_text: str, r2_text: str
) -> None:
    spec_path, spec = _make_spec(tmp_path)
    for index, text in enumerate((r1_text, r2_text)):
        path = tmp_path / f"reads_R{index + 1}.fastq"
        path.write_text(text, encoding="utf-8")
        spec["inputs"][index]["sha256"] = _sha256(path)
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 0
    assert _read_report(tmp_path / "evidence")["pairing"]["full_pairing_checked"] is True


def test_database_structure_check_is_required_and_non_placeholder(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["databases"][0].pop("structure_check")
    spec["databases"][1]["structure_check"] = "REPLACE_ME"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "missing_database_structure_check" for item in report["blockers"])
    assert any(item["code"] == "database_structure_check_not_run" for item in report["blockers"])


def test_database_structure_check_failure_blocks_g1(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["databases"][0]["structure_check"] = {
        "kind": "required_files",
        "files": ["missing-marker"],
    }
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert report["databases"][0]["structure_check"]["status"] == "failed"
    assert any(item["code"] == "database_structure_check_failed" for item in report["blockers"])


def test_real_workflow_requires_container_execution(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["data_state"] = "real_workflow_pilot"
    spec["execution_mode"] = "host"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "container_enforcement_required" for item in report["blockers"])


def test_invalid_execution_mode_is_blocked(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["execution_mode"] = "host_and_container"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "invalid_execution_mode" for item in report["blockers"])


def test_unavailable_container_runtime_blocks_without_host_fallback(tmp_path, monkeypatch) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["data_state"] = "real_workflow_pilot"
    spec["execution_mode"] = "container"
    spec["container"] = {"runtime": "docker", "image_digest": CONTAINER_DIGEST}
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    monkeypatch.setattr(mag_pilot.shutil, "which", lambda runtime: None)
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "container_runtime_unavailable" for item in report["blockers"])
    assert report["execution_environment"] == "container_runtime"


@pytest.mark.parametrize("runtime", ["docker", "podman", "singularity", "apptainer"])
def test_container_command_prefix_executes_argv_inside_runtime(
    tmp_path, monkeypatch, runtime: str
) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["execution_mode"] = "container"
    spec["container"] = {
        "runtime": runtime,
        "image": "registry.example/mag@" + CONTAINER_DIGEST,
        "image_digest": CONTAINER_DIGEST,
    }
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    monkeypatch.setattr(mag_pilot.shutil, "which", lambda name: f"/usr/bin/{name}")
    validation = mag_pilot.validate_spec(spec, spec_path, spec_bytes=spec_path.read_bytes())
    assert validation["ready"] is True

    argv = mag_pilot._execution_argv(["tool", "--out", "result.json"], tmp_path / "run", validation)

    assert argv[0] == f"/usr/bin/{runtime}"
    assert argv[-3:] == ["tool", "--out", "result.json"]
    if runtime in {"docker", "podman"}:
        assert argv[1:3] == ["run", "--rm"]
        mounts = [argv[index + 1] for index, item in enumerate(argv) if item == "--mount"]
        assert any(
            f"source={tmp_path / 'run'}" in mount and "readonly" not in mount for mount in mounts
        )
        assert any("readonly" in mount for mount in mounts)
        assert all(
            "readonly" in mount for mount in mounts if f"source={tmp_path / 'run'}" not in mount
        )
    else:
        assert argv[1] == "exec"
        binds = [argv[index + 1] for index, item in enumerate(argv) if item == "--bind"]
        assert any(bind.endswith(":rw") for bind in binds)
        assert all(bind.endswith(":ro") for bind in binds if not bind.endswith(":rw"))


def test_container_prefix_never_falls_back_to_host(tmp_path, monkeypatch) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["execution_mode"] = "container"
    spec["container"] = {"runtime": "docker", "image_digest": CONTAINER_DIGEST}
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    monkeypatch.setattr(mag_pilot.shutil, "which", lambda name: f"/usr/bin/{name}")
    validation = mag_pilot.validate_spec(spec, spec_path, spec_bytes=spec_path.read_bytes())
    validation["context"]["container"]["resolved_runtime"] = None

    with pytest.raises(mag_pilot.PilotError, match="host fallback"):
        mag_pilot._execution_argv(["tool"], tmp_path / "run", validation)


def test_json_comparison_uses_preregistered_numeric_tolerance() -> None:
    tolerance = {"absolute": 0.001, "relative": 0.0}
    assert mag_pilot.compare_json_values({"x": 1.0}, {"x": 1.0005}, tolerance) == []
    assert mag_pilot.compare_json_values({"x": 1.0}, {"x": 1.01}, tolerance)
    assert mag_pilot.compare_json_values({"x": True}, {"x": 1}, tolerance)
    assert mag_pilot.compare_json_values({"x": 1}, {"x": 2}, tolerance)
    assert mag_pilot.compare_json_values({"x": 1}, {"x": 1.0}, tolerance)


def test_table_comparison_checks_schema_order_keys_and_numbers() -> None:
    declaration = {
        "columns": ["id", "value"],
        "key": ["id"],
        "numeric_columns": ["value"],
        "delimiter": "\t",
    }
    left = b"id\tvalue\na\t1.0\nb\t2.0\n"
    close = b"id\tvalue\na\t1.0005\nb\t2.0005\n"
    assert (
        mag_pilot.compare_table_contents(
            [left, close], declaration, {"absolute": 0.001, "relative": 0.0}
        )
        == []
    )
    with pytest.raises(ValueError, match="table schema differs"):
        mag_pilot.compare_table_contents(
            [left, b"value\tid\n1.0\ta\n2.0\tb\n"],
            declaration,
            {"absolute": 0.001, "relative": 0.0},
        )
    assert mag_pilot.compare_table_contents(
        [left, b"id\tvalue\nb\t2.0\na\t1.0\n"], declaration, {"absolute": 0.001, "relative": 0.0}
    )
    with pytest.raises(ValueError, match="duplicates row key"):
        mag_pilot.compare_table_contents(
            [left, b"id\tvalue\na\t1.0\na\t2.0\n"],
            declaration,
            {"absolute": 0.001, "relative": 0.0},
        )
    assert mag_pilot.compare_table_contents(
        [left, b"id\tvalue\na\t1.0\nb\t3.0\n"], declaration, {"absolute": 0.001, "relative": 0.0}
    )
    assert mag_pilot.compare_table_contents(
        [b"id\tvalue\na\t1\n", b"id\tvalue\na\t2\n"],
        declaration,
        {"absolute": 100.0, "relative": 100.0},
    )


def test_three_way_synthetic_contract_passes_but_is_not_real_evidence(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"

    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )

    report = _read_report(output_dir)
    assert report["status"] == "passed"
    assert report["synthetic_contract_test"] is True
    assert report["effective_data_state"] == "synthetic_contract_test"
    assert report["evidence_level"] == "synthetic_contract_test"
    assert report["pass_scope"] == "synthetic_three_path_software_contract_only"
    assert report["execution_authorized"] is True
    assert report["scientific_evidence"] is False
    assert report["e4_closed"] is False
    assert report["gates"]["P1a-G3"]["status"] == "pass"
    assert report["gates"]["P1a-G4"]["status"] == "pass"
    assert report["gates"]["P1a-G5"]["status"] == "pass"
    assert report["gates"]["P1a-G6"]["status"] == "pass"
    assert report["capability_contract"]["enforcement_status"] == "passed"
    assert report["quality_table_check"]["status"] == "passed"
    assert report["project_bundle_check"]["status"] == "passed"
    assert report["project_bundle_check"]["moved_reload"] is True
    assert report["project_bundle_check"]["moved_table_comparison"] == "identical"
    assert set(report["project_bundle_check"]["moved_artifact_integrity"][0]) >= {
        "name",
        "sha256",
        "integrity",
    }
    assert report["project_bundle_check"]["source_path"]
    assert report["project_bundle_check"]["temporary_path"]
    assert report["execution"]["negative_controls"]["missing-input"]["returncode"] != 0
    assert report["execution"]["negative_controls"]["tamper-resume"]["passed"] is True
    assert report["execution"]["negative_controls"]["corrupt-bundle"]["passed"] is True
    assert report["output_registration"]["disk_usage_bytes"] > 0
    assert report["output_registration"]["peak_rss_status"] in {"sampled", "unavailable"}
    assert report["raw_logs"]
    for kind in mag_pilot.PATH_KINDS:
        execution = report["execution"]["paths"][kind]
        assert execution["returncode"] == 0
        assert execution["duration_s"] >= 0
        assert execution["execution_environment"] == "host_subprocess"
        assert execution["resource_measurement"] in {"sampled", "unavailable"}
        assert execution["outputs"]["summary"]["sha256"]
        assert execution["logs"]["stdout"]["present"] is True
        assert execution["logs"]["stderr"]["present"] is True


def test_synthetic_spec_requires_explicit_synthetic_flag(tmp_path, monkeypatch) -> None:
    spec_path, _ = _make_spec(tmp_path)
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert mag_pilot.run_pilot(spec_path, tmp_path / "evidence", allow_execute=True) == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "synthetic_mode_mismatch" for item in report["blockers"])
    assert report["synthetic_contract_test"] is False
    assert report["e4_closed"] is False


def test_negative_control_zero_exit_fails_the_run(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["negative_controls"][0]["argv"][2] = "positive"
    spec["negative_controls"][0]["argv"].extend(["direct_cli", "unused.json", "json"])
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    assert report["status"] == "failed"
    assert report["gates"]["P1a-G6"]["status"] == "fail"
    assert "NegativeControlFailed" in report["failure_classes"]


@pytest.mark.parametrize(
    ("mode", "failure_class"),
    [
        ("nonzero", "NonZeroExit"),
        ("missing", "OutputMissing"),
        ("malformed", "OutputMalformed"),
    ],
)
def test_positive_failures_are_failed_with_raw_logs(
    tmp_path, mode: str, failure_class: str
) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["paths"]["direct_cli"]["argv"][2] = mode
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    output_dir = tmp_path / "evidence"

    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 1
    )
    report = _read_report(output_dir)
    assert report["status"] == "failed"
    assert failure_class in report["failure_classes"]
    assert report["pass_scope"] is None
    assert report["e4_closed"] is False
    assert (output_dir / "direct_cli" / "_logs" / "stdout.log").is_file()
    assert (output_dir / "direct_cli" / "_logs" / "stderr.log").is_file()


def test_preregistered_output_checksum_mismatch_fails(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["paths"]["direct_cli"]["outputs"][0]["expected_sha256"] = "a" * 64
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    assert report["status"] == "failed"
    assert "ChecksumMismatch" in report["failure_classes"]


def test_text_normalization_must_be_declared(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path, output_format="text", text_normalization=[])
    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "undeclared", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "undeclared")
    assert "UndeclaredNormalization" in report["failure_classes"]

    spec_path, _ = _make_spec(
        tmp_path,
        output_format="text",
        text_normalization=["normalize_newlines", "strip_trailing_whitespace"],
    )
    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "declared", allow_execute=True, synthetic_contract_test=True
        )
        == 0
    )
    report = _read_report(tmp_path / "declared")
    assert report["status"] == "passed"
    assert report["synthetic_contract_test"] is True


def test_resume_reuses_matching_identity_and_rejects_changed_inputs(tmp_path, monkeypatch) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert (
        mag_pilot.run_pilot(spec_path, output_dir, resume=True, synthetic_contract_test=True) == 0
    )

    (tmp_path / "reads_R1.fastq").write_text("@changed/1\nACGT\n+\nIIII\n", encoding="utf-8")
    with pytest.raises(mag_pilot.PilotError, match="identity changed"):
        mag_pilot.run_pilot(spec_path, output_dir, resume=True, synthetic_contract_test=True)


def test_resume_rejects_spec_hash_change(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    changed = copy.deepcopy(spec)
    changed["tolerances"]["absolute"] = 0.1
    spec_path.write_text(json.dumps(changed), encoding="utf-8")

    with pytest.raises(mag_pilot.PilotError, match="identity changed"):
        mag_pilot.run_pilot(spec_path, output_dir, resume=True, synthetic_contract_test=True)


def test_resume_tamper_negative_control_rejects_changed_output(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    output = output_dir / "direct_cli" / "direct_cli.json"
    output.write_text('{"value": 999, "id": "mag-1"}', encoding="utf-8")

    with pytest.raises(mag_pilot.PilotError, match="artifact checksum mismatch"):
        mag_pilot.run_pilot(spec_path, output_dir, resume=True, synthetic_contract_test=True)


def test_real_pilot_without_project_bundle_cannot_pass_g5(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec.pop("project_bundle")
    validation = mag_pilot.validate_spec(spec, spec_path, spec_bytes=json.dumps(spec).encode())
    report = mag_pilot._base_report(validation, spec_path, synthetic_contract_test=False)

    mag_pilot._check_project_bundle(report, tmp_path / "evidence")

    assert report["gates"]["P1a-G5"]["status"] == "blocked"
    assert report["project_bundle_check"]["status"] == "blocked"
    assert "ProjectBundleNotDeclared" in report["failure_classes"]


def test_project_bundle_requires_explicit_self_contained_policy(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["project_bundle"] = {"path": "thetaverse_adapter/project.thetaverse"}
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["subject"] == "project_bundle.self_contained" for item in report["blockers"])


def test_project_bundle_check_reloads_moved_copy_and_verifies_artifacts(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    report = _read_report(output_dir)

    mag_pilot._check_project_bundle(report, output_dir)

    assert report["gates"]["P1a-G5"]["status"] == "pass"
    assert report["project_bundle_check"]["artifact_integrity"] == "verified"
    assert report["project_bundle_check"]["moved_reload"] is True
    assert set(report["project_bundle_check"]["moved_table_counts"]) == {
        "entities",
        "relations",
        "evidence",
    }


def test_project_bundle_tamper_is_rejected(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    report = _read_report(output_dir)
    payload = output_dir / "thetaverse_adapter/project.thetaverse/artifacts/item-0"
    payload.write_text("tampered", encoding="utf-8")

    mag_pilot._check_project_bundle(report, output_dir)

    assert report["gates"]["P1a-G5"]["status"] == "fail"
    assert "ProjectBundleIntegrityFailed" in report["failure_classes"]


def test_quality_table_postcondition_failure_fails_g4(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["quality_table"]["path"] = "thetaverse_adapter.json"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    assert report["gates"]["P1a-G4"]["status"] == "fail"
    assert report["quality_table_check"]["status"] == "failed"
    assert (
        report["capability_contract"]["required_contracts"]["mag.qc"]["enforcement_status"]
        == "failed"
    )


@pytest.mark.parametrize(
    "image",
    [None, "registry.example/mag:latest", "registry.example/mag@sha256:" + "a" * 64],
)
def test_container_image_must_include_exact_declared_digest(tmp_path, monkeypatch, image) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["execution_mode"] = "container"
    spec["container"] = {"runtime": "docker", "image_digest": CONTAINER_DIGEST}
    if image is not None:
        spec["container"]["image"] = image
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    monkeypatch.setattr(mag_pilot.shutil, "which", lambda name: f"/usr/bin/{name}")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(
        item["code"] in {"missing_container_image", "container_image_digest_mismatch"}
        for item in report["blockers"]
    )


def test_container_probe_records_runtime_version_and_image_inspect(monkeypatch) -> None:
    calls = []

    def run(argv, **kwargs):
        calls.append(argv)
        if len(calls) == 1:
            return subprocess.CompletedProcess(argv, 0, "Docker version 27.0.0\n", "")
        return subprocess.CompletedProcess(
            argv, 0, '[{"RepoDigests": ["registry@' + CONTAINER_DIGEST + '"]}]', ""
        )

    monkeypatch.setattr(mag_pilot.subprocess, "run", run)
    container = {
        "runtime": "docker",
        "resolved_runtime": "/usr/bin/docker",
        "image": "registry.example/mag@" + CONTAINER_DIGEST,
        "image_digest": CONTAINER_DIGEST,
    }

    probe = mag_pilot._probe_container(container)

    assert probe["status"] == "verified"
    assert probe["runtime_version_probe"]["version"] == "Docker version 27.0.0"
    assert calls == [
        ["/usr/bin/docker", "--version"],
        ["/usr/bin/docker", "image", "inspect", container["image"]],
    ]


def test_container_probe_documents_version_fallback(monkeypatch) -> None:
    calls = []

    def run(argv, **kwargs):
        calls.append(argv)
        if len(calls) == 1:
            return subprocess.CompletedProcess(argv, 1, "", "unknown flag: --version")
        if len(calls) == 2:
            return subprocess.CompletedProcess(argv, 0, "apptainer version 1.3.0\n", "")
        return subprocess.CompletedProcess(argv, 0, "{}", "")

    monkeypatch.setattr(mag_pilot.subprocess, "run", run)
    container = {
        "runtime": "apptainer",
        "resolved_runtime": "/usr/bin/apptainer",
        "image": "registry.example/mag@" + CONTAINER_DIGEST,
        "image_digest": CONTAINER_DIGEST,
    }

    probe = mag_pilot._probe_container(container)

    assert probe["status"] == "verified"
    assert probe["runtime_version_probe"]["fallback"]["argv"] == [
        "/usr/bin/apptainer",
        "version",
    ]
    assert probe["runtime_version_probe"]["version"] == "apptainer version 1.3.0"


def test_container_probe_failure_blocks_before_positive_execution(tmp_path, monkeypatch) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["execution_mode"] = "container"
    spec["container"] = {
        "runtime": "docker",
        "image": "registry.example/mag@" + CONTAINER_DIGEST,
        "image_digest": CONTAINER_DIGEST,
    }
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    monkeypatch.setattr(mag_pilot.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(
        mag_pilot,
        "_probe_container",
        lambda container: {"status": "failed", "error": "synthetic probe failure"},
    )
    monkeypatch.setattr(mag_pilot.subprocess, "Popen", _reject_execution)

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 2
    )
    report = _read_report(tmp_path / "evidence")
    assert report["status"] == "blocked"
    assert report["execution"]["paths"] == {}
    assert any(item["code"] == "container_probe_failed" for item in report["blockers"])


@pytest.mark.parametrize("protected_kind", ["input", "tool", "database"])
def test_protected_content_is_rehashed_after_each_path(
    tmp_path, monkeypatch, protected_kind: str
) -> None:
    spec_path, _ = _make_spec(tmp_path)
    original_execute = mag_pilot._execute_command
    mutated = False

    def execute_and_mutate(*args, **kwargs):
        nonlocal mutated
        record = original_execute(*args, **kwargs)
        if not mutated:
            if protected_kind == "input":
                (tmp_path / "reads_R1.fastq").write_text(
                    "@changed/1\nACGT\n+\nIIII\n", encoding="utf-8"
                )
            elif protected_kind == "tool":
                script = tmp_path / "fixture_command.py"
                script.write_text(
                    script.read_text(encoding="utf-8") + "\n# changed\n", encoding="utf-8"
                )
            else:
                marker = tmp_path / "gtdbtk.db" / "marker.txt"
                marker.write_bytes(marker.read_bytes() + b"changed")
            mutated = True
        return record

    monkeypatch.setattr(mag_pilot, "_execute_command", execute_and_mutate)

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    assert list(report["execution"]["paths"]) == ["direct_cli"]
    assert report["protected_integrity_checks"][0]["stage"] == "after:direct_cli"
    assert report["protected_integrity_checks"][0]["status"] == "failed"
    assert report["protected_integrity_checks"][-1]["stage"] == "before:final"
    assert "ProtectedInputMismatch" in report["failure_classes"]


def test_protected_content_is_rehashed_before_final_pass(tmp_path, monkeypatch) -> None:
    spec_path, _ = _make_spec(tmp_path)

    def mutate_after_controls(*args, **kwargs):
        (tmp_path / "reads_R1.fastq").write_text("@changed/1\nACGT\n+\nIIII\n", encoding="utf-8")

    monkeypatch.setattr(mag_pilot, "_run_negative_controls", mutate_after_controls)
    monkeypatch.setattr(
        mag_pilot,
        "_run_corrupt_bundle_control",
        lambda report, output_dir: {"kind": "harness", "passed": True, "expected_reason": "x"},
    )
    monkeypatch.setattr(
        mag_pilot,
        "_run_tamper_resume_control",
        lambda *args, **kwargs: {"kind": "harness", "passed": True, "expected_reason": "x"},
    )

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    assert report["protected_integrity_checks"][-1]["stage"] == "before:final"
    assert report["protected_integrity_checks"][-1]["status"] == "failed"
    assert "ProtectedInputMismatch" in report["failure_classes"]


def test_unrelated_nonzero_exit_does_not_satisfy_expected_reason(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["negative_controls"][0]["argv"][2] = "nonzero"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert (
        mag_pilot.run_pilot(
            spec_path, tmp_path / "evidence", allow_execute=True, synthetic_contract_test=True
        )
        == 1
    )
    report = _read_report(tmp_path / "evidence")
    control = report["execution"]["negative_controls"]["missing-input"]
    assert control["returncode"] != 0
    assert control["passed"] is False
    assert report["gates"]["P1a-G6"]["status"] == "fail"


@pytest.mark.parametrize("mutation", ["empty", "identical", "placeholder", "implementation"])
def test_baseline_must_be_nonempty_independent_and_identified(tmp_path, mutation: str) -> None:
    spec_path, spec = _make_spec(tmp_path)
    baseline = spec["paths"]["independent_baseline"]
    if mutation == "empty":
        baseline["argv"] = []
    elif mutation == "identical":
        baseline["argv"] = list(spec["paths"]["direct_cli"]["argv"])
    elif mutation == "placeholder":
        baseline["argv"] = ["REPLACE_ME"]
    else:
        baseline["implementation"]["version"] = "REPLACE_ME"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(
        item["code"]
        in {
            "missing_baseline",
            "baseline_not_independent",
            "placeholder_baseline",
            "invalid_baseline_implementation",
        }
        for item in report["blockers"]
    )


def test_database_structure_rejects_plain_strings_and_nonempty_only(tmp_path) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["databases"][0]["structure_check"] = "required entries are present"
    spec["databases"][1]["structure_check"] = {"kind": "nonempty"}
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert (
        sum(item["code"] == "missing_database_structure_check" for item in report["blockers"]) == 2
    )


@pytest.mark.parametrize("mutation", ["empty-file", "missing-directory", "directory-as-file"])
def test_database_structure_checks_required_entry_types_and_sizes(tmp_path, mutation: str) -> None:
    spec_path, spec = _make_spec(tmp_path)
    database = tmp_path / "gtdbtk.db"
    if mutation == "empty-file":
        (database / "marker.txt").write_bytes(b"")
    elif mutation == "missing-directory":
        (database / "taxonomy").rmdir()
    else:
        spec["databases"][0]["structure_check"]["files"] = ["taxonomy"]
    spec["databases"][0]["sha256"] = _database_sha256(database)
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    structure = report["databases"][0]["structure_check"]
    assert structure["status"] == "failed"
    assert structure["checked_entries"]
    assert any(item["status"] == "failed" for item in structure["checked_entries"])


@pytest.mark.parametrize("mutation", ["extra-input", "duplicate-role"])
def test_paired_end_requires_exactly_two_r1_r2_inputs(tmp_path, mutation: str) -> None:
    spec_path, spec = _make_spec(tmp_path)
    if mutation == "extra-input":
        spec["inputs"].append(copy.deepcopy(spec["inputs"][0]))
        spec["inputs"][-1]["role"] = "R1"
    else:
        spec["inputs"][1]["role"] = "R1"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(
        item["code"] in {"invalid_pairing_input_count", "invalid_pairing_roles"}
        for item in report["blockers"]
    )


@pytest.mark.parametrize("field", ["unit", "schema"])
def test_comparison_declarations_must_match_across_paths(tmp_path, field: str) -> None:
    spec_path, spec = _make_spec(tmp_path)
    spec["paths"]["thetaverse_adapter"]["outputs"][0][field] = (
        "different_units" if field == "unit" else {"type": "different"}
    )
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert any(item["code"] == "comparison_declaration_mismatch" for item in report["blockers"])


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("data_state",), []),
        (("execution_mode",), {}),
        (("pairing", "method"), []),
        (("paths", "direct_cli", "outputs", 0, "comparison"), []),
        (("paths", "direct_cli", "outputs", 0, "delimiter"), []),
        (("databases", 0, "structure_check", "kind"), []),
        (("quality_table", "format"), []),
        (("negative_controls", 0, "kind"), []),
        (("paths", "independent_baseline", "implementation"), []),
        (("container", "runtime"), []),
    ],
)
def test_malformed_json_field_types_produce_blocked_reports(
    tmp_path, path: tuple, value: object
) -> None:
    spec_path, spec = _make_spec(tmp_path)
    if path == ("container", "runtime"):
        spec["execution_mode"] = "container"
        spec["container"] = {"runtime": value, "image_digest": CONTAINER_DIGEST}
    else:
        target = spec
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
    spec_path.write_text(json.dumps(spec), encoding="utf-8")

    assert mag_pilot.validate_pilot(spec_path, tmp_path / "evidence") == 2
    report = _read_report(tmp_path / "evidence")
    assert report["status"] == "blocked"
    assert report["blockers"]


def test_resume_rejects_report_gate_execution_and_sidecar_tampering(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    assert (
        mag_pilot.run_pilot(spec_path, output_dir, allow_execute=True, synthetic_contract_test=True)
        == 0
    )
    report_path = output_dir / "mag_pilot_report.json"
    sidecar_path = output_dir / mag_pilot.TERMINAL_SIDECAR
    output_path = output_dir / "direct_cli" / "direct_cli.json"
    originals = {
        report_path: report_path.read_bytes(),
        sidecar_path: sidecar_path.read_bytes(),
        output_path: output_path.read_bytes(),
    }

    def reject() -> None:
        with pytest.raises(mag_pilot.PilotError):
            mag_pilot.run_pilot(spec_path, output_dir, resume=True, synthetic_contract_test=True)

    try:
        report = json.loads(originals[report_path])
        report["gates"]["P1a-G3"]["status"] = "fail"
        report_path.write_text(json.dumps(report), encoding="utf-8")
        reject()

        report = json.loads(originals[report_path])
        report["execution"]["paths"]["direct_cli"]["returncode"] = 9
        report_path.write_text(json.dumps(report), encoding="utf-8")
        reject()

        report = json.loads(originals[report_path])
        del report["execution"]["paths"]["direct_cli"]["outputs"]["summary"]
        report_path.write_text(json.dumps(report), encoding="utf-8")
        reject()

        report = json.loads(originals[report_path])
        report["execution"] = []
        report_path.write_text(json.dumps(report), encoding="utf-8")
        reject()

        report_path.write_bytes(originals[report_path])
        sidecar = json.loads(originals[sidecar_path])
        sidecar["artifacts"].pop()
        sidecar_path.write_text(json.dumps(sidecar), encoding="utf-8")
        reject()

        sidecar_path.write_bytes(originals[sidecar_path])
        output_path.unlink()
        reject()
    finally:
        for path, content in originals.items():
            path.write_bytes(content)


def test_output_directory_collision_is_refused(tmp_path) -> None:
    spec_path, _ = _make_spec(tmp_path)
    output_dir = tmp_path / "evidence"
    output_dir.mkdir()
    (output_dir / "keep.txt").write_text("keep", encoding="utf-8")

    with pytest.raises(FileExistsError):
        mag_pilot.validate_pilot(spec_path, output_dir)
    assert (output_dir / "keep.txt").read_text(encoding="utf-8") == "keep"


def test_cli_help_is_runnable() -> None:
    completed = subprocess.run(
        [sys.executable, "-m", "tools.evidence.mag_pilot", "run", "--help"],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "run" in completed.stdout
    assert "--allow-execute" in completed.stdout
    assert "--synthetic-contract-test" in completed.stdout
