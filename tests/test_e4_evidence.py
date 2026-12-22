"""Focused tests for the executable synthetic E4 evidence harness."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from tools.evidence import e4
from tools.evidence.fastp_contract import (
    LOGICAL_OUTPUTS,
    create_fixture,
    install_fake_fastp,
    normalized_bytes,
    semantic_projection,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def evidence_bundle(tmp_path_factory):
    output_dir = tmp_path_factory.mktemp("e4_evidence") / "run"
    report = e4.run_harness(output_dir, discover_real_fastp=False)
    manifest = json.loads((output_dir / "manifest.json").read_text(encoding="utf-8"))
    failures = json.loads((output_dir / "failure-table.json").read_text(encoding="utf-8"))
    real_pilot = json.loads((output_dir / "real-pilot-report.json").read_text(encoding="utf-8"))
    return {
        "output_dir": output_dir,
        "report": report,
        "manifest": manifest,
        "failures": failures,
        "real_pilot": real_pilot,
    }


def test_public_module_and_cli_parser():
    assert callable(e4.main)
    assert callable(e4.run_harness)
    parsed = e4.build_parser().parse_args(["--output-dir", "evidence", "--no-real-pilot"])
    assert parsed.output_dir == Path("evidence")
    assert parsed.no_real_pilot is True


def test_module_help_is_runnable():
    completed = subprocess.run(
        [sys.executable, "-m", "tools.evidence.e4", "--help"],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "--output-dir" in completed.stdout
    assert "synthetic e4 contract harness" in completed.stdout.lower()


def test_fake_fastp_launcher_handles_non_ascii_paths(tmp_path):
    root = tmp_path / "推进" / "证据"
    fixture_dir = root / "inputs"
    create_fixture(fixture_dir)
    executable, record = install_fake_fastp(root / "bin")
    if os.name == "nt":
        launcher_text = executable.read_text(encoding="utf-8")
        assert '"%~dp0fake_fastp.py"' in launcher_text
        assert record["script"] not in launcher_text
        if not sys.executable.isascii():
            assert sys.executable not in launcher_text
    outcome = e4.run_direct_cli(root / "run", fixture_dir, executable)
    detail = outcome.error_message or (
        outcome.inspection.errors if outcome.inspection is not None else []
    )
    assert outcome.ok, detail
    assert outcome.argv_log is not None
    assert e4.main_invocations(outcome.argv_log)[0]["argv"] == outcome.argv[1:]


def test_non_ascii_failure_logs_are_utf8_across_paths(tmp_path):
    root = tmp_path / "推进" / "证据"
    fixture_dir = root / "inputs"
    create_fixture(fixture_dir)
    corrupt = fixture_dir / "R1.fastq"
    corrupt.chmod(0o600)
    corrupt.write_text("invalid fastp input\n", encoding="utf-8")
    executable, _ = install_fake_fastp(root / "bin")
    for path_kind in e4.PATH_KINDS:
        outcome = e4.run_path(path_kind, root / "runs" / path_kind, fixture_dir, executable)
        assert outcome.error_type in {"NonZeroExit", "ExternalToolError"}
        assert "fastq" in (outcome.error_message or "").casefold()
        if outcome.stderr_log is not None:
            assert outcome.stderr_log.read_text(encoding="utf-8")


def test_synthetic_three_way_contract_passes_but_e4_is_open(evidence_bundle):
    report = evidence_bundle["report"]
    assert report["status"] == "blocked"
    assert report["synthetic_contract_status"] == "passed"
    assert report["real_pilot_status"] == "blocked"
    assert report["e4_status"] == "open"
    assert report["e4_closed"] is False
    assert report["biological_validation"] is False
    assert report["maturity_claim"] == "none; not L3/L4 biological validation"
    assert report["pass_scope"] is None
    assert report["comparisons"]["synthetic_contract_passed"]["passed"] is True
    assert all(check["passed"] for check in report["comparisons"].values())
    assert set(report["comparisons"]["exit_codes"]["values"]) == {
        "direct_cli",
        "thetaverse_adapter",
        "independent_baseline",
    }


def test_manifest_records_required_audit_fields(evidence_bundle):
    manifest = evidence_bundle["manifest"]
    required = {
        "schema",
        "status",
        "started_at",
        "finished_at",
        "duration_s",
        "inputs",
        "parameters",
        "database",
        "normalization_spec",
        "environment",
        "versions",
        "runs",
        "comparisons",
        "negative_controls",
        "failure_table",
        "real_pilot",
        "limitations",
        "artifacts",
    }
    assert required <= set(manifest)
    assert manifest["inputs"]["shared_by_positive_paths"] is True
    assert manifest["inputs"]["immutable"] is True
    assert set(manifest["inputs"]["sha256"]) == {"R1.fastq", "R2.fastq"}
    assert all(len(value) == 64 for value in manifest["inputs"]["sha256"].values())
    assert manifest["parameters"]["fake_transform"] == "identity"
    assert manifest["parameters"]["seed"] is None
    assert manifest["database"]["applicable"] is False
    assert manifest["normalization_spec"]["declared_before_runs"] is True
    assert manifest["normalization_spec"]["json"]["remove_keys"] == []
    assert manifest["versions"]["fake_fastp"].startswith("fake-fastp 1.0.0")
    assert manifest["versions"]["real_fastp"] is None
    assert manifest["e4"] == {"status": "open", "closed": False}
    assert len(manifest["runs"]) == 3
    for run in manifest["runs"]:
        assert run["argv"]
        assert run["started_at"] and run["finished_at"]
        assert run["duration_s"] >= 0
        assert run["version"].startswith("fake-fastp")
        assert set(run["outputs"]) == set(LOGICAL_OUTPUTS)
        assert run["logs"]["stdout"]["present"] is True
        assert run["logs"]["stderr"]["present"] is True
        assert run["logs"]["argv_jsonl"]["present"] is True
        assert run["argv_log_matches_recorded_argv"] is True
        if run["path"] == "thetaverse_adapter":
            assert run["version_source"] == "derived_from_FastpRunner.version"
            assert run["version_raw_logs_captured"] is False
            assert run["logs"]["version_stdout"] is None
            assert run["logs"]["version_stderr"] is None
        else:
            assert run["version_source"] == "observed_subprocess"
            assert run["version_raw_logs_captured"] is True
            assert run["logs"]["version_stdout"]["present"] is True
            assert run["logs"]["version_stderr"]["present"] is True


def test_required_arguments_and_argv_logs_match_across_paths(evidence_bundle):
    manifest = evidence_bundle["manifest"]
    runs = {run["path"]: run for run in manifest["runs"]}
    expected = {
        "-i": "<INPUT_DIR>/R1.fastq",
        "-I": "<INPUT_DIR>/R2.fastq",
        "-o": "<RUN_DIR>/outputs/R1.clean.fastq",
        "-O": "<RUN_DIR>/outputs/R2.clean.fastq",
        "-h": "<RUN_DIR>/outputs/fastp.html",
        "-j": "<RUN_DIR>/outputs/fastp.json",
        "-w": "1",
    }
    comparison = manifest["comparisons"]["required_arguments"]
    assert comparison["passed"] is True
    assert all(value == expected for value in comparison["values"].values())
    assert runs["direct_cli"]["argv"][1] == "-i"
    assert runs["independent_baseline"]["argv"][1] == "-w"
    assert runs["thetaverse_adapter"]["argv"][1] == "-i"
    for run in runs.values():
        events = [
            json.loads(line)
            for line in Path(run["logs"]["argv_jsonl"]["path"])
            .read_text(encoding="utf-8")
            .splitlines()
        ]
        main_events = [
            event for event in events if event["event"] == "invoke" and "-i" in event["argv"]
        ]
        assert len(main_events) == 1
        assert main_events[0]["argv"] == run["argv"][1:]


def test_ids_order_shape_and_normalized_hashes_match(evidence_bundle):
    manifest = evidence_bundle["manifest"]
    shape_check = manifest["comparisons"]["ids_order_shape"]
    assert shape_check["passed"] is True
    assert shape_check["expected"]["records"] == 8
    assert shape_check["expected"]["bases"] == 96
    assert shape_check["expected"]["r1_ids"] == [
        "synthetic_pair_001/1",
        "synthetic_pair_002/1",
        "synthetic_pair_003/1",
        "synthetic_pair_004/1",
    ]
    normalized = manifest["comparisons"]["normalized_sha256"]
    assert normalized["passed"] is True
    for name in LOGICAL_OUTPUTS:
        values = normalized["outputs"][name]["values"]
        assert len(set(values.values())) == 1
    runs = {run["path"]: run for run in manifest["runs"]}
    raw_json_hashes = {run["outputs"]["json_report"]["raw_sha256"] for run in runs.values()}
    assert len(raw_json_hashes) == 3  # paths differ before declared normalization


def test_missing_value_and_unit_semantics_are_exact(evidence_bundle):
    check = evidence_bundle["manifest"]["comparisons"]["missing_value_unit_semantics"]
    assert check["passed"] is True
    for semantics in check["values"].values():
        assert semantics["duplication_rate"]["value"] is None
        assert semantics["duplication_rate"]["missing"] is True
        assert semantics["duplication_rate"]["unit"] == "fraction"
        assert semantics["adapter_trimmed_reads"]["value"] == 0
        assert semantics["adapter_trimmed_reads"]["missing"] is False
        assert semantics["adapter_trimmed_reads"]["unit"] == "reads"


def test_semantic_projection_requires_explicit_null(evidence_bundle):
    run = evidence_bundle["manifest"]["runs"][0]
    report_path = Path(run["outputs"]["json_report"]["path"])
    payload = json.loads(report_path.read_text(encoding="utf-8"))
    del payload["metrics"]["duplication_rate"]["value"]
    with pytest.raises(ValueError, match="missing explicit fields: value"):
        semantic_projection(payload)


def test_normalization_does_not_erase_metric_changes(evidence_bundle, tmp_path):
    output_dir = evidence_bundle["output_dir"]
    run_dir = output_dir / "runs" / "direct_cli"
    input_dir = output_dir / "inputs"
    source = run_dir / "outputs" / "fastp.json"
    payload = json.loads(source.read_text(encoding="utf-8"))
    original = normalized_bytes(source, "json", input_dir, run_dir)
    payload["metrics"]["total_reads"]["value"] = 9
    changed = tmp_path / "changed.json"
    changed.write_text(json.dumps(payload), encoding="utf-8")
    assert normalized_bytes(changed, "json", input_dir, run_dir) != original


def test_all_applicable_negative_controls_are_detected(evidence_bundle):
    controls = evidence_bundle["report"]["negative_controls"]
    by_id = {control["id"]: control for control in controls}
    expected_applicable = {
        "missing_reports",
        "missing_html_report",
        "missing_json_report",
        "empty_reports",
        "missing_output",
        "zero_exit_no_output",
        "corrupt_input",
        "missing_executable_resource",
        "changed_input_with_resume",
        "cache_provenance_mismatch",
        "cache_output_mismatch",
    }
    assert {name for name, control in by_id.items() if control["applicable"]} == expected_applicable
    assert all(by_id[name]["status"] == "pass" for name in expected_applicable)
    assert all(by_id[name]["detected"] is True for name in expected_applicable)
    assert by_id["missing_database"]["status"] == "not_applicable"
    assert by_id["missing_database"]["detected"] is None
    assert evidence_bundle["report"]["negative_control_summary"] == {
        "applicable": 11,
        "passed": 11,
        "not_applicable": 1,
    }


def test_zero_exit_controls_are_rejected_by_validation(evidence_bundle):
    entries = [
        entry
        for entry in evidence_bundle["failures"]
        if entry["control_id"] == "zero_exit_no_output"
    ]
    assert len(entries) == 3
    assert all(entry["returncode"] == 0 for entry in entries)
    assert all(entry["detected"] is True for entry in entries)
    assert all(entry["validation_errors"] for entry in entries)


def test_resume_controls_rerun_instead_of_trusting_cache(evidence_bundle):
    entries = {
        entry["control_id"]: entry
        for entry in evidence_bundle["failures"]
        if entry["control_id"]
        in {"changed_input_with_resume", "cache_provenance_mismatch", "cache_output_mismatch"}
    }
    assert set(entries) == {
        "changed_input_with_resume",
        "cache_provenance_mismatch",
        "cache_output_mismatch",
    }
    for entry in entries.values():
        assert entry["status"] == "pass"
        assert entry["detected"] is True
        second = entry["second_run"]
        assert second["executed"] is True
        assert second["skipped"] is False
        assert second["manifest_verified"] is False
        assert second["argv_log_main_invocations"] == 2


def test_missing_executable_resource_is_detected(evidence_bundle):
    entries = [
        entry
        for entry in evidence_bundle["failures"]
        if entry["control_id"] == "missing_executable_resource"
    ]
    assert len(entries) == 3
    assert all(entry["detected"] is True for entry in entries)
    assert all(
        entry["error_type"] in {"FileNotFoundError", "ExecutableNotFoundError"} for entry in entries
    )


def test_real_pilot_blocker_is_explicit_and_never_a_pass(evidence_bundle):
    pilot = evidence_bundle["real_pilot"]
    assert pilot["status"] == "blocked"
    assert pilot["passed"] is False
    assert pilot["blocker"]["code"] == "real_pilot_disabled"
    assert pilot["biological_validation"] is False
    assert pilot["e4_closed"] is False
    assert evidence_bundle["report"]["status"] == "blocked"
    assert evidence_bundle["report"]["blockers"][0]["code"] == "real_pilot_disabled"


def test_fake_fastp_is_not_accepted_as_a_real_pilot(evidence_bundle):
    executable = Path(evidence_bundle["manifest"]["environment"]["fake_fastp"]["executable"])
    found, version, discovery = e4.find_real_fastp(explicit=executable)
    assert found is None
    assert version is None
    assert discovery["candidates"][0]["accepted"] is False
    assert "fake" in discovery["candidates"][0]["reason"].lower()


def test_negative_control_rejects_unrelated_failures(tmp_path):
    outcome = e4.RunOutcome(
        "direct_cli",
        tmp_path / "run",
        error_type="UnrelatedInfrastructureError",
        error_message="unrelated failure",
        returncode=1,
    )
    assert not e4._rejection_detected(
        outcome,
        expected_returncode=0,
        expected_error_fragments=("missing required output: html_report",),
        expected_error_types=(None, "ValidationError"),
    )


def test_real_pilot_requires_explicit_trust(tmp_path):
    script = tmp_path / "fastp.py"
    script.write_text("print('fastp 0.23.4')\n", encoding="utf-8")
    if os.name == "nt":
        executable = tmp_path / "fastp.bat"
        executable.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{script}" %*\n', encoding="utf-8"
        )
    else:
        executable = script
        executable.chmod(0o755)
    fixture_dir = tmp_path / "inputs"
    create_fixture(fixture_dir)
    pilot = e4.run_real_fastp_pilot(
        tmp_path / "pilot",
        fixture_dir,
        e4.input_hashes(fixture_dir),
        explicit=executable,
        discover=True,
        trusted=False,
    )
    assert pilot["status"] == "blocked"
    assert pilot["blocker"]["code"] == "real_fastp_trust_not_declared"
    assert pilot["discovery"]["candidates"]


def test_trusted_spoof_without_fastp_report_fields_fails(tmp_path):
    script = tmp_path / "spoof_fastp.py"
    script.write_text(
        "import json, shutil, sys\n"
        "from pathlib import Path\n"
        "args = sys.argv[1:]\n"
        "if args == ['--version']:\n"
        "    print('fastp 0.23.4')\n"
        "    raise SystemExit(0)\n"
        "def value(flag):\n"
        "    return args[args.index(flag) + 1]\n"
        "for source, target in [('-i', '-o'), ('-I', '-O')]:\n"
        "    shutil.copyfile(value(source), value(target))\n"
        "Path(value('-j')).write_text('{}', encoding='utf-8')\n"
        "Path(value('-h')).write_text('<html></html>', encoding='utf-8')\n",
        encoding="utf-8",
    )
    if os.name == "nt":
        executable = tmp_path / "spoof_fastp.bat"
        executable.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{script}" %*\n', encoding="utf-8"
        )
    else:
        executable = script
        executable.chmod(0o755)
    fixture_dir = tmp_path / "inputs"
    create_fixture(fixture_dir)
    pilot = e4.run_real_fastp_pilot(
        tmp_path / "pilot",
        fixture_dir,
        e4.input_hashes(fixture_dir),
        explicit=executable,
        discover=True,
        trusted=True,
    )
    assert pilot["status"] == "failed"
    assert pilot["fastp_summary_valid"] is False
    assert pilot["html_report_valid"] is False


def test_real_pilot_summary_requires_fastp_fields():
    assert not e4._fastp_summary_valid({}, expected_reads=8)
    assert not e4._fastp_summary_valid(
        {"before_filtering": {"total_reads": 7}, "after_filtering": {"total_reads": 7}},
        expected_reads=8,
    )
    assert e4._fastp_summary_valid(
        {
            "before_filtering": {"total_reads": 8},
            "after_filtering": {"total_reads": 8},
        },
        expected_reads=8,
    )


def test_cli_trust_requires_explicit_executable(tmp_path):
    with pytest.raises(SystemExit):
        e4.main(["--output-dir", str(tmp_path / "run"), "--trust-real-fastp"])


def test_run_harness_refuses_nonempty_output_directory(tmp_path):
    (tmp_path / "existing.txt").write_text("keep", encoding="utf-8")
    with pytest.raises(ValueError, match="new or empty"):
        e4.run_harness(tmp_path, discover_real_fastp=False)


@pytest.mark.parametrize(
    ("status", "expected_code"),
    [("passed", 0), ("blocked", 2), ("failed", 1)],
)
def test_cli_exit_codes(monkeypatch, capsys, tmp_path, status, expected_code):
    def fake_run_harness(
        output_dir,
        *,
        real_fastp=None,
        discover_real_fastp=True,
        trust_real_fastp=False,
    ):
        return {
            "status": status,
            "synthetic_contract_status": "passed",
            "real_pilot_status": "blocked" if status == "blocked" else "passed",
            "e4_status": "open",
        }

    monkeypatch.setattr(e4, "run_harness", fake_run_harness)
    assert e4.main(["--output-dir", str(tmp_path / "run"), "--no-real-pilot"]) == expected_code
    captured = capsys.readouterr()
    assert json.loads(captured.out)["status"] == status
