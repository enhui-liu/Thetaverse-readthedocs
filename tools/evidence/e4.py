"""Executable synthetic E4 contract harness for the ``fastp`` adapter.

Run from the repository root with a supported project environment::

    python -m tools.evidence.e4 --output-dir /path/to/new/evidence-dir

The harness executes a deterministic fake fastp through three paths, compares
only pre-declared normalization, exercises negative controls, and attempts a
small real-fastp smoke pilot when a real binary is discoverable.  All outputs
are contract evidence, never L3/L4 biological validation, and E4 remains open.
"""

from __future__ import annotations

import argparse
import csv
import importlib.metadata
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .fastp_contract import (
    LOGICAL_OUTPUTS,
    OUTPUT_SUFFIXES,
    SCHEMA,
    OutputInspection,
    canonical_required_args,
    create_fixture,
    input_hashes,
    inspect_outputs,
    install_fake_fastp,
    main_exit_codes,
    main_invocations,
    normalization_spec,
    output_fingerprints,
    parse_fastq_shape,
    sha256_file,
    utc_now,
    write_json,
)

PATH_KINDS = ("direct_cli", "thetaverse_adapter", "independent_baseline")
PATH_LABELS = {
    "direct_cli": "Direct CLI",
    "thetaverse_adapter": "ThetaVerse FastpRunner",
    "independent_baseline": "Independent baseline runner",
}
EXPECTED_SEMANTICS = {
    "total_reads": {"value": 8, "unit": "reads", "missing": False},
    "duplication_rate": {
        "value": None,
        "unit": "fraction",
        "missing": True,
        "missing_reason": "not_estimated_synthetic",
    },
    "adapter_trimmed_reads": {"value": 0, "unit": "reads", "missing": False},
}


@dataclass
class RunOutcome:
    """One execution path, including failures and validator findings."""

    path_kind: str
    run_dir: Path
    argv: list[str] = field(default_factory=list)
    returncode: int | None = None
    exit_code_source: str | None = None
    started_at: str | None = None
    finished_at: str | None = None
    duration_s: float = 0.0
    version: str | None = None
    version_duration_s: float = 0.0
    version_source: str | None = None
    version_raw_logs_captured: bool = False
    stdout_log: Path | None = None
    stderr_log: Path | None = None
    version_stdout_log: Path | None = None
    version_stderr_log: Path | None = None
    argv_log: Path | None = None
    inspection: OutputInspection | None = None
    fingerprints: dict[str, Any] = field(default_factory=dict)
    error_type: str | None = None
    error_message: str | None = None
    executed: bool = True
    skipped: bool = False
    manifest_verified: bool = False
    adapter_manifest: Path | None = None
    provenance_count: int = 0

    @property
    def ok(self) -> bool:
        return (
            self.returncode == 0
            and self.error_type is None
            and self.inspection is not None
            and self.inspection.ok
        )

    def as_dict(self) -> dict[str, Any]:
        argv_matches: bool | None = None
        invocation_count = 0
        if self.argv_log is not None and self.argv:
            invocations = main_invocations(self.argv_log)
            invocation_count = len(invocations)
            argv_matches = len(invocations) == 1 and invocations[0].get("argv") == self.argv[1:]
        return {
            "path": self.path_kind,
            "label": PATH_LABELS[self.path_kind],
            "run_dir": str(self.run_dir),
            "argv": self.argv,
            "returncode": self.returncode,
            "exit_code_source": self.exit_code_source,
            "started_at": self.started_at,
            "finished_at": self.finished_at,
            "duration_s": round(self.duration_s, 6),
            "version": self.version,
            "version_duration_s": round(self.version_duration_s, 6),
            "version_source": self.version_source,
            "version_raw_logs_captured": self.version_raw_logs_captured,
            "outputs": self.fingerprints,
            "output_inspection": self.inspection.as_dict() if self.inspection is not None else None,
            "logs": {
                "stdout": _artifact(self.stdout_log),
                "stderr": _artifact(self.stderr_log),
                "version_stdout": _artifact(self.version_stdout_log),
                "version_stderr": _artifact(self.version_stderr_log),
                "argv_jsonl": _artifact(self.argv_log),
            },
            "argv_log_main_invocations": invocation_count,
            "argv_log_matches_recorded_argv": argv_matches,
            "error": {
                "type": self.error_type,
                "message": self.error_message,
            }
            if self.error_type is not None
            else None,
            "executed": self.executed,
            "skipped": self.skipped,
            "manifest_verified": self.manifest_verified,
            "adapter_manifest": _artifact(self.adapter_manifest),
            "provenance_count": self.provenance_count,
            "ok": self.ok,
        }


def _artifact(path: Path | None) -> dict[str, Any] | None:
    if path is None:
        return None
    if not path.is_file():
        return {"path": str(path), "present": False}
    return {
        "path": str(path),
        "present": True,
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def _write_log(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _load_fastp_runner() -> type:
    """Import the source-tree adapter without requiring an editable install."""
    project_root = Path(__file__).resolve().parents[2]
    source_root = project_root / "src"
    if source_root.is_dir() and str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    from thetaverse.external import FastpRunner

    return FastpRunner


def _thetaverse_version() -> str | None:
    try:
        import thetaverse

        return str(thetaverse.__version__)
    except Exception:
        try:
            return importlib.metadata.version("thetaverse")
        except importlib.metadata.PackageNotFoundError:
            return None


def _dependency_versions() -> dict[str, str | None]:
    versions: dict[str, str | None] = {}
    for package in ("numpy", "pandas", "scipy", "pytest"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    return versions


def _fake_environment(argv_log: Path, mode: str) -> dict[str, str]:
    environment = os.environ.copy()
    environment["E4_FAKE_FASTP_ARGV_LOG"] = str(argv_log)
    environment["E4_FAKE_FASTP_MODE"] = mode
    environment["PYTHONUTF8"] = "1"
    environment["PYTHONIOENCODING"] = "utf-8"
    return environment


def _version_via_cli(
    executable: Path, log_dir: Path, environment: dict[str, str]
) -> tuple[str | None, float, Path, Path, str | None, int | None]:
    started = time.monotonic()
    stdout_log = log_dir / "version.stdout.log"
    stderr_log = log_dir / "version.stderr.log"
    try:
        completed = subprocess.run(
            [str(executable), "--version"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=30,
            check=False,
            env=environment,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        _write_log(stdout_log, "")
        _write_log(stderr_log, f"{type(exc).__name__}: {exc}\n")
        return None, time.monotonic() - started, stdout_log, stderr_log, type(exc).__name__, None
    _write_log(stdout_log, completed.stdout or "")
    _write_log(stderr_log, completed.stderr or "")
    output = (completed.stdout or completed.stderr or "").strip()
    version = output.splitlines()[0].strip() if output else None
    error = None if completed.returncode == 0 and version else "VersionUnavailable"
    return version, time.monotonic() - started, stdout_log, stderr_log, error, completed.returncode


def _direct_argv(executable: Path, input_dir: Path, run_dir: Path) -> list[str]:
    outputs = run_dir / "outputs"
    return [
        str(executable),
        "-i",
        str(input_dir / "R1.fastq"),
        "-I",
        str(input_dir / "R2.fastq"),
        "-o",
        str(outputs / OUTPUT_SUFFIXES["clean_r1"]),
        "-O",
        str(outputs / OUTPUT_SUFFIXES["clean_r2"]),
        "-h",
        str(outputs / OUTPUT_SUFFIXES["html_report"]),
        "-j",
        str(outputs / OUTPUT_SUFFIXES["json_report"]),
        "-w",
        "1",
    ]


def _baseline_argv(executable: Path, input_dir: Path, run_dir: Path) -> list[str]:
    """Independent argument assembly, deliberately in a different order."""
    outputs = run_dir / "outputs"
    return [
        str(executable),
        "-w",
        "1",
        "-j",
        str(outputs / OUTPUT_SUFFIXES["json_report"]),
        "-h",
        str(outputs / OUTPUT_SUFFIXES["html_report"]),
        "-O",
        str(outputs / OUTPUT_SUFFIXES["clean_r2"]),
        "-o",
        str(outputs / OUTPUT_SUFFIXES["clean_r1"]),
        "-I",
        str(input_dir / "R2.fastq"),
        "-i",
        str(input_dir / "R1.fastq"),
    ]


def _adapter_argv(runner: Any, input_dir: Path, run_dir: Path) -> list[str]:
    outputs = run_dir / "outputs"
    return runner.build_command(
        input_dir / "R1.fastq",
        outputs / OUTPUT_SUFFIXES["clean_r1"],
        reads_2=input_dir / "R2.fastq",
        output_2=outputs / OUTPUT_SUFFIXES["clean_r2"],
        html=outputs / OUTPUT_SUFFIXES["html_report"],
        json=outputs / OUTPUT_SUFFIXES["json_report"],
        threads=1,
    )


def _finalize_inspection(
    outcome: RunOutcome, input_dir: Path, *, synthetic: bool, require_nonempty_reads: bool = False
) -> None:
    outcome.inspection = inspect_outputs(
        outcome.run_dir,
        synthetic=synthetic,
        require_nonempty_reads=require_nonempty_reads,
    )
    outcome.fingerprints = output_fingerprints(outcome.inspection, input_dir, outcome.run_dir)


def run_direct_cli(
    run_dir: Path,
    input_dir: Path,
    executable: Path,
    *,
    mode: str = "normal",
) -> RunOutcome:
    """Execute fastp directly, without any ThetaVerse runner code."""
    run_dir.mkdir(parents=True, exist_ok=True)
    log_dir = run_dir / "logs"
    argv_log = log_dir / "argv.jsonl"
    environment = _fake_environment(argv_log, mode)
    argv = _direct_argv(executable, input_dir, run_dir)
    outcome = RunOutcome("direct_cli", run_dir, argv=argv, argv_log=argv_log)
    (
        outcome.version,
        outcome.version_duration_s,
        outcome.version_stdout_log,
        outcome.version_stderr_log,
        version_error,
        _,
    ) = _version_via_cli(executable, log_dir, environment)
    outcome.version_source = "observed_subprocess"
    outcome.version_raw_logs_captured = True
    if version_error and not executable.is_file():
        outcome.error_type = version_error
        outcome.error_message = f"direct CLI executable is unavailable: {executable}"
        outcome.finished_at = utc_now()
        _finalize_inspection(outcome, input_dir, synthetic=True)
        return outcome

    outcome.started_at = utc_now()
    started = time.monotonic()
    try:
        completed = subprocess.run(
            argv,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=120,
            check=False,
            env=environment,
        )
        outcome.returncode = completed.returncode
        outcome.exit_code_source = "process"
        outcome.stdout_log = _write_log(log_dir / "stdout.log", completed.stdout or "")
        outcome.stderr_log = _write_log(log_dir / "stderr.log", completed.stderr or "")
        if completed.returncode != 0:
            outcome.error_type = "NonZeroExit"
            outcome.error_message = (completed.stderr or completed.stdout or "fastp failed").strip()
    except (OSError, subprocess.SubprocessError) as exc:
        outcome.error_type = type(exc).__name__
        outcome.error_message = str(exc)
        outcome.stdout_log = _write_log(log_dir / "stdout.log", "")
        outcome.stderr_log = _write_log(log_dir / "stderr.log", f"{type(exc).__name__}: {exc}\n")
    outcome.duration_s = time.monotonic() - started
    outcome.finished_at = utc_now()
    _finalize_inspection(outcome, input_dir, synthetic=True)
    return outcome


class IndependentBaselineFastpRunner:
    """Small baseline runner implemented independently of ``FastpRunner``.

    It uses ``subprocess.run`` directly, assembles arguments in a different
    order, captures its own logs, and applies the harness output validator.  It
    does not import ThetaVerse and has no resume cache.
    """

    def __init__(self, executable: Path):
        self.executable = executable

    def run(self, run_dir: Path, input_dir: Path, *, mode: str = "normal") -> RunOutcome:
        run_dir.mkdir(parents=True, exist_ok=True)
        log_dir = run_dir / "logs"
        argv_log = log_dir / "argv.jsonl"
        environment = _fake_environment(argv_log, mode)
        argv = _baseline_argv(self.executable, input_dir, run_dir)
        outcome = RunOutcome("independent_baseline", run_dir, argv=argv, argv_log=argv_log)
        (
            outcome.version,
            outcome.version_duration_s,
            outcome.version_stdout_log,
            outcome.version_stderr_log,
            version_error,
            _,
        ) = _version_via_cli(self.executable, log_dir, environment)
        outcome.version_source = "observed_subprocess"
        outcome.version_raw_logs_captured = True
        if version_error and not self.executable.is_file():
            outcome.error_type = version_error
            outcome.error_message = f"baseline executable is unavailable: {self.executable}"
            outcome.finished_at = utc_now()
            _finalize_inspection(outcome, input_dir, synthetic=True)
            return outcome

        outcome.started_at = utc_now()
        started = time.monotonic()
        try:
            completed = subprocess.run(
                argv,
                capture_output=True,
                text=True,
                errors="replace",
                timeout=120,
                check=False,
                env=environment,
            )
            outcome.returncode = completed.returncode
            outcome.exit_code_source = "process"
            outcome.stdout_log = _write_log(log_dir / "stdout.log", completed.stdout or "")
            outcome.stderr_log = _write_log(log_dir / "stderr.log", completed.stderr or "")
            if completed.returncode != 0:
                outcome.error_type = "NonZeroExit"
                outcome.error_message = (
                    completed.stderr or completed.stdout or "baseline fastp failed"
                ).strip()
        except (OSError, subprocess.SubprocessError) as exc:
            outcome.error_type = type(exc).__name__
            outcome.error_message = str(exc)
            outcome.stdout_log = _write_log(log_dir / "stdout.log", "")
            outcome.stderr_log = _write_log(
                log_dir / "stderr.log", f"{type(exc).__name__}: {exc}\n"
            )
        outcome.duration_s = time.monotonic() - started
        outcome.finished_at = utc_now()
        _finalize_inspection(outcome, input_dir, synthetic=True)
        return outcome


def run_thetaverse_adapter(
    run_dir: Path,
    input_dir: Path,
    executable: Path,
    *,
    mode: str = "normal",
) -> RunOutcome:
    """Execute the real ``FastpRunner`` adapter against the fake executable."""
    run_dir.mkdir(parents=True, exist_ok=True)
    log_dir = run_dir / "logs"
    manifest_dir = run_dir / "manifests"
    argv_log = log_dir / "argv.jsonl"
    runner_type = _load_fastp_runner()
    runner = runner_type(
        executable=executable,
        dry_run=False,
        resume=True,
        log_dir=log_dir,
        manifest_dir=manifest_dir,
        env={
            "E4_FAKE_FASTP_ARGV_LOG": str(argv_log),
            "E4_FAKE_FASTP_MODE": mode,
            "PYTHONUTF8": "1",
            "PYTHONIOENCODING": "utf-8",
        },
    )
    argv = _adapter_argv(runner, input_dir, run_dir)
    outcome = RunOutcome("thetaverse_adapter", run_dir, argv=argv, argv_log=argv_log)
    version_started = time.monotonic()
    outcome.version = runner.version()
    outcome.version_duration_s = time.monotonic() - version_started
    # ToolRunner.version() returns only a derived string; it does not expose
    # the raw subprocess streams.  Do not reconstruct those streams as logs.
    outcome.version_source = "derived_from_FastpRunner.version"
    outcome.version_raw_logs_captured = False
    outcome.started_at = utc_now()
    started = time.monotonic()
    result = None
    try:
        result = runner.filter(
            input_dir / "R1.fastq",
            run_dir / "outputs" / OUTPUT_SUFFIXES["clean_r1"],
            reads_2=input_dir / "R2.fastq",
            output_2=run_dir / "outputs" / OUTPUT_SUFFIXES["clean_r2"],
            html=run_dir / "outputs" / OUTPUT_SUFFIXES["html_report"],
            json=run_dir / "outputs" / OUTPUT_SUFFIXES["json_report"],
            threads=1,
        )
        outcome.returncode = result.returncode
        outcome.exit_code_source = "adapter_result"
        outcome.duration_s = result.duration_s
        outcome.skipped = result.skipped
        outcome.executed = result.executed
        outcome.manifest_verified = result.manifest_verified
        outcome.adapter_manifest = result.manifest_path
        if result.returncode != 0:
            outcome.error_type = "NonZeroExit"
            outcome.error_message = result.stderr or "adapter fastp failed"
    except Exception as exc:
        outcome.error_type = type(exc).__name__
        outcome.error_message = str(exc)
        if hasattr(exc, "returncode"):
            outcome.returncode = exc.returncode
            outcome.exit_code_source = "adapter_exception"
    outcome.duration_s = outcome.duration_s or time.monotonic() - started
    outcome.finished_at = utc_now()
    outcome.provenance_count = len(runner.provenance)
    outcome.stdout_log = log_dir / "fastp_R1.stdout"
    outcome.stderr_log = log_dir / "fastp_R1.stderr"
    if outcome.returncode is None:
        codes = main_exit_codes(argv_log)
        if codes:
            outcome.returncode = codes[-1]
            outcome.exit_code_source = "fake_argv_log"
    _finalize_inspection(outcome, input_dir, synthetic=True)
    return outcome


def run_path(
    path_kind: str,
    run_dir: Path,
    input_dir: Path,
    executable: Path,
    *,
    mode: str = "normal",
) -> RunOutcome:
    if path_kind == "direct_cli":
        return run_direct_cli(run_dir, input_dir, executable, mode=mode)
    if path_kind == "thetaverse_adapter":
        return run_thetaverse_adapter(run_dir, input_dir, executable, mode=mode)
    if path_kind == "independent_baseline":
        return IndependentBaselineFastpRunner(executable).run(run_dir, input_dir, mode=mode)
    raise ValueError(f"unknown execution path: {path_kind}")


def _copy_control_inputs(fixture_dir: Path, control_dir: Path) -> Path:
    inputs = control_dir / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    for name in ("R1.fastq", "R2.fastq"):
        shutil.copyfile(fixture_dir / name, inputs / name)
    return inputs


def _rejection_detected(
    outcome: RunOutcome,
    *,
    expected_returncode: int | None = None,
    expected_error_fragments: tuple[str, ...] = (),
    expected_error_types: tuple[str | None, ...] = (),
) -> bool:
    if expected_error_types and outcome.error_type not in expected_error_types:
        return False
    if expected_returncode is not None and outcome.returncode != expected_returncode:
        return False
    if expected_error_fragments:
        haystack = "\n".join(
            [
                outcome.error_message or "",
                *(outcome.inspection.errors if outcome.inspection is not None else []),
            ]
        ).casefold()
        if not all(fragment.casefold() in haystack for fragment in expected_error_fragments):
            return False
    if outcome.error_type is not None:
        return True
    if outcome.returncode is not None and outcome.returncode != 0:
        return True
    return outcome.inspection is not None and not outcome.inspection.ok


def _failure_entry(
    control_id: str,
    path_kind: str,
    outcome: RunOutcome,
    *,
    expected: str,
    detected: bool,
    detail: str | None = None,
) -> dict[str, Any]:
    return {
        "control_id": control_id,
        "path": path_kind,
        "expected": expected,
        "detected": detected,
        "status": "pass" if detected else "fail",
        "returncode": outcome.returncode,
        "error_type": outcome.error_type,
        "error_message": outcome.error_message,
        "validation_errors": outcome.inspection.errors if outcome.inspection is not None else [],
        "duration_s": round(outcome.duration_s, 6),
        "artifacts": {
            "run_dir": str(outcome.run_dir),
            "argv_log": _artifact(outcome.argv_log),
            "stdout": _artifact(outcome.stdout_log),
            "stderr": _artifact(outcome.stderr_log),
            "adapter_manifest": _artifact(outcome.adapter_manifest),
        },
        "detail": detail,
    }


def _run_generic_negative_control(
    control_id: str,
    fixture_dir: Path,
    controls_dir: Path,
    executable: Path,
    *,
    mode: str = "normal",
    mutate: Callable[[Path], None] | None = None,
    executable_override: Path | None = None,
    expectation: str,
    expected_returncode: int | None = None,
    expected_error_fragments: tuple[str, ...] = (),
    expected_error_types: tuple[str | None, ...] = (),
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    control_root = controls_dir / control_id
    entries: list[dict[str, Any]] = []
    path_results: dict[str, Any] = {}
    for path_kind in PATH_KINDS:
        path_root = control_root / path_kind
        inputs = _copy_control_inputs(fixture_dir, path_root)
        if mutate is not None:
            mutate(inputs)
        selected_executable = executable_override or executable
        outcome = run_path(path_kind, path_root / "run", inputs, selected_executable, mode=mode)
        detected = _rejection_detected(
            outcome,
            expected_returncode=expected_returncode,
            expected_error_fragments=expected_error_fragments,
            expected_error_types=expected_error_types,
        )
        entries.append(
            _failure_entry(
                control_id,
                path_kind,
                outcome,
                expected=expectation,
                detected=detected,
            )
        )
        path_results[path_kind] = {
            "detected": detected,
            "returncode": outcome.returncode,
            "error_type": outcome.error_type,
            "validation_errors": outcome.inspection.errors
            if outcome.inspection is not None
            else [],
        }
    return {
        "id": control_id,
        "applicable": True,
        "expected": expectation,
        "detected": all(item["detected"] for item in path_results.values()),
        "status": "pass" if all(item["detected"] for item in path_results.values()) else "fail",
        "paths": path_results,
    }, entries


def _run_resume_negative_control(
    control_id: str,
    fixture_dir: Path,
    controls_dir: Path,
    executable: Path,
    *,
    mutation: str,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    control_root = controls_dir / control_id
    inputs = _copy_control_inputs(fixture_dir, control_root)
    run_dir = control_root / "run"
    first = run_thetaverse_adapter(run_dir, inputs, executable)
    second: RunOutcome | None = None
    detected = False
    detail: str | None = None
    if first.ok:
        if mutation == "changed_input":
            reads_2 = inputs / "R2.fastq"
            original = reads_2.read_text(encoding="utf-8")
            changed = original.replace("GGCATGCAATGC", "GGCATGCAATGA", 1)
            if changed == original:
                raise AssertionError("synthetic resume mutation did not change the input")
            reads_2.write_text(changed, encoding="utf-8", newline="\n")
            expectation = "changed input invalidates verified resume and reruns"
        elif mutation == "manifest_tamper":
            if first.adapter_manifest is None or not first.adapter_manifest.is_file():
                raise AssertionError("adapter did not write the expected execution manifest")
            payload = json.loads(first.adapter_manifest.read_text(encoding="utf-8"))
            payload["input_fingerprints"][0]["sha256"] = "0" * 64
            write_json(first.adapter_manifest, payload)
            expectation = "tampered provenance manifest invalidates verified resume and reruns"
        elif mutation == "output_tamper":
            output = run_dir / "outputs" / OUTPUT_SUFFIXES["clean_r1"]
            output.write_bytes(output.read_bytes() + b"@tampered\nACGT\n+\nIIII\n")
            expectation = "tampered cached output invalidates verified resume and reruns"
        else:
            raise ValueError(f"unknown resume mutation: {mutation}")
        second = run_thetaverse_adapter(run_dir, inputs, executable)
        invocations = main_invocations(run_dir / "logs" / "argv.jsonl")
        output_matches = (
            second.inspection is not None
            and second.inspection.ok
            and (run_dir / "outputs" / OUTPUT_SUFFIXES["clean_r1"]).read_bytes()
            == (inputs / "R1.fastq").read_bytes()
            and (run_dir / "outputs" / OUTPUT_SUFFIXES["clean_r2"]).read_bytes()
            == (inputs / "R2.fastq").read_bytes()
        )
        detected = bool(
            second.ok
            and second.executed
            and not second.skipped
            and not second.manifest_verified
            and len(invocations) == 2
            and output_matches
        )
        detail = expectation
    else:
        expectation = "initial adapter run succeeds before resume mutation"

    entry = {
        "control_id": control_id,
        "path": "thetaverse_adapter",
        "expected": expectation,
        "detected": detected,
        "status": "pass" if detected else "fail",
        "returncode": second.returncode if second is not None else first.returncode,
        "error_type": second.error_type if second is not None else first.error_type,
        "error_message": second.error_message if second is not None else first.error_message,
        "validation_errors": second.inspection.errors
        if second is not None and second.inspection is not None
        else [],
        "duration_s": round(
            first.duration_s + (second.duration_s if second is not None else 0.0), 6
        ),
        "artifacts": {
            "run_dir": str(run_dir),
            "argv_log": _artifact(run_dir / "logs" / "argv.jsonl"),
            "first_manifest": _artifact(first.adapter_manifest),
            "second_manifest": _artifact(second.adapter_manifest if second is not None else None),
        },
        "detail": detail,
        "first_run": first.as_dict(),
        "second_run": second.as_dict() if second is not None else None,
    }
    return {
        "id": control_id,
        "applicable": True,
        "expected": expectation,
        "detected": detected,
        "status": "pass" if detected else "fail",
        "paths": {"thetaverse_adapter": {"detected": detected}},
    }, [entry]


def run_negative_controls(
    fixture_dir: Path, controls_dir: Path, executable: Path
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    controls: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []
    generic_specs = (
        (
            "missing_reports",
            "missing_reports",
            None,
            None,
            "zero exit without required reports is rejected",
        ),
        (
            "missing_html_report",
            "missing_html_report",
            None,
            None,
            "zero exit without the HTML report is rejected",
        ),
        (
            "missing_json_report",
            "missing_json_report",
            None,
            None,
            "zero exit without the JSON report is rejected",
        ),
        ("empty_reports", "empty_reports", None, None, "zero-byte reports are rejected"),
        (
            "missing_output",
            "missing_output",
            None,
            None,
            "zero exit with a missing cleaned mate is rejected",
        ),
        (
            "zero_exit_no_output",
            "zero_exit_no_output",
            None,
            None,
            "zero exit with no outputs is rejected",
        ),
        (
            "corrupt_input",
            "normal",
            lambda inputs: (inputs / "R1.fastq").write_text(
                "this is not a four-line FASTQ record\n", encoding="utf-8"
            ),
            None,
            "corrupt FASTQ input is rejected",
        ),
        (
            "missing_executable_resource",
            "normal",
            None,
            "missing-fastp",
            "missing executable resource is rejected",
        ),
    )
    expectations = {
        "missing_reports": {
            "expected_returncode": 0,
            "expected_error_fragments": (
                "missing required output: html_report",
                "missing required output: json_report",
            ),
            "expected_error_types": (None, "ValidationError"),
        },
        "missing_html_report": {
            "expected_returncode": 0,
            "expected_error_fragments": ("missing required output: html_report",),
            "expected_error_types": (None, "ValidationError"),
        },
        "missing_json_report": {
            "expected_returncode": 0,
            "expected_error_fragments": ("missing required output: json_report",),
            "expected_error_types": (None, "ValidationError"),
        },
        "empty_reports": {
            "expected_returncode": 0,
            "expected_error_fragments": (
                "empty required report: html_report",
                "empty required report: json_report",
            ),
            "expected_error_types": (None, "ValidationError"),
        },
        "missing_output": {
            "expected_returncode": 0,
            "expected_error_fragments": ("missing required output: clean_r2",),
            "expected_error_types": (None, "ValidationError"),
        },
        "zero_exit_no_output": {
            "expected_returncode": 0,
            "expected_error_fragments": (
                "missing required output: clean_r1",
                "missing required output: clean_r2",
                "missing required output: html_report",
                "missing required output: json_report",
            ),
            "expected_error_types": (None, "ValidationError"),
        },
        "corrupt_input": {
            "expected_returncode": 2,
            "expected_error_fragments": ("fastq",),
            "expected_error_types": ("NonZeroExit", "ExternalToolError"),
        },
        "missing_executable_resource": {
            "expected_error_types": ("FileNotFoundError", "ExecutableNotFoundError"),
        },
    }
    for control_id, mode, mutate, missing_name, expectation in generic_specs:
        executable_override = None
        if missing_name is not None:
            executable_override = controls_dir / control_id / missing_name
        control, entries = _run_generic_negative_control(
            control_id,
            fixture_dir,
            controls_dir,
            executable,
            mode=mode,
            mutate=mutate,
            executable_override=executable_override,
            expectation=expectation,
            **expectations[control_id],
        )
        controls.append(control)
        failures.extend(entries)

    for control_id, mutation in (
        ("changed_input_with_resume", "changed_input"),
        ("cache_provenance_mismatch", "manifest_tamper"),
        ("cache_output_mismatch", "output_tamper"),
    ):
        control, entries = _run_resume_negative_control(
            control_id,
            fixture_dir,
            controls_dir,
            executable,
            mutation=mutation,
        )
        controls.append(control)
        failures.extend(entries)

    controls.append(
        {
            "id": "missing_database",
            "applicable": False,
            "expected": "not applicable to fastp",
            "detected": None,
            "status": "not_applicable",
            "reason": "fastp consumes reads, not a reference database; missing executable resource is tested separately.",
        }
    )
    failures.append(
        {
            "control_id": "missing_database",
            "path": None,
            "expected": "not applicable to fastp",
            "detected": None,
            "status": "not_applicable",
            "returncode": None,
            "error_type": None,
            "error_message": None,
            "validation_errors": [],
            "duration_s": 0.0,
            "artifacts": {},
            "detail": "fastp has no database input in this adapter contract.",
        }
    )
    return controls, failures


def compare_positive_runs(
    runs: dict[str, RunOutcome], fixture_dir: Path, expected_input_hashes: dict[str, str]
) -> dict[str, Any]:
    expected_shape = parse_fastq_shape(fixture_dir / "R1.fastq", fixture_dir / "R2.fastq").as_dict()
    comparisons: dict[str, Any] = {}

    exit_codes = {kind: outcome.returncode for kind, outcome in runs.items()}
    comparisons["exit_codes"] = {
        "passed": all(code == 0 for code in exit_codes.values()),
        "values": exit_codes,
        "expected": 0,
    }

    required_args = {
        kind: canonical_required_args(outcome.argv, fixture_dir, outcome.run_dir)
        if outcome.argv
        else None
        for kind, outcome in runs.items()
    }
    expected_args = {
        "-i": "<INPUT_DIR>/R1.fastq",
        "-I": "<INPUT_DIR>/R2.fastq",
        "-o": f"<RUN_DIR>/outputs/{OUTPUT_SUFFIXES['clean_r1']}",
        "-O": f"<RUN_DIR>/outputs/{OUTPUT_SUFFIXES['clean_r2']}",
        "-h": f"<RUN_DIR>/outputs/{OUTPUT_SUFFIXES['html_report']}",
        "-j": f"<RUN_DIR>/outputs/{OUTPUT_SUFFIXES['json_report']}",
        "-w": "1",
    }
    comparisons["required_arguments"] = {
        "passed": all(value == expected_args for value in required_args.values()),
        "expected": expected_args,
        "values": required_args,
        "path_placeholders_only": True,
    }

    presence = {
        kind: {
            name: bool(outcome.fingerprints.get(name, {}).get("present"))
            for name in LOGICAL_OUTPUTS
        }
        for kind, outcome in runs.items()
    }
    comparisons["output_presence"] = {
        "passed": all(all(values.values()) for values in presence.values()),
        "values": presence,
        "required": list(LOGICAL_OUTPUTS),
    }

    shapes = {
        kind: outcome.inspection.shape.as_dict()
        if outcome.inspection is not None and outcome.inspection.shape is not None
        else None
        for kind, outcome in runs.items()
    }
    comparisons["ids_order_shape"] = {
        "passed": all(value == expected_shape for value in shapes.values()),
        "expected": expected_shape,
        "values": shapes,
    }

    normalized_hashes: dict[str, dict[str, Any]] = {}
    for name in LOGICAL_OUTPUTS:
        values = {
            kind: outcome.fingerprints.get(name, {}).get("normalized_sha256")
            for kind, outcome in runs.items()
        }
        normalized_hashes[name] = {
            "passed": all(value is not None for value in values.values())
            and len(set(values.values())) == 1,
            "values": values,
        }
    comparisons["normalized_sha256"] = {
        "passed": all(value["passed"] for value in normalized_hashes.values()),
        "normalization_spec": "normalization-spec.json",
        "outputs": normalized_hashes,
    }

    semantics = {
        kind: outcome.inspection.semantics if outcome.inspection is not None else None
        for kind, outcome in runs.items()
    }
    comparisons["missing_value_unit_semantics"] = {
        "passed": all(value == EXPECTED_SEMANTICS for value in semantics.values()),
        "expected": EXPECTED_SEMANTICS,
        "values": semantics,
        "note": "Synthetic sentinels only: null is distinct from observed zero; unit strings are exact.",
    }

    versions = {kind: outcome.version for kind, outcome in runs.items()}
    comparisons["versions"] = {
        "passed": all(value is not None for value in versions.values())
        and len(set(versions.values())) == 1
        and "fake-fastp" in str(next(iter(versions.values()))),
        "values": versions,
    }

    argv_matches = {
        kind: main_invocations(outcome.argv_log)
        == [{"event": "invoke", "argv": outcome.argv[1:], "mode": "normal"}]
        if outcome.argv_log is not None and outcome.argv
        else False
        for kind, outcome in runs.items()
    }
    comparisons["argv_log_matches_recorded_argv"] = {
        "passed": all(argv_matches.values()),
        "values": argv_matches,
    }

    current_hashes = input_hashes(fixture_dir)
    comparisons["input_hashes_unchanged"] = {
        "passed": current_hashes == expected_input_hashes,
        "expected": expected_input_hashes,
        "actual": current_hashes,
    }
    comparisons["all_positive_runs_ok"] = {
        "passed": all(outcome.ok for outcome in runs.values()),
        "values": {kind: outcome.ok for kind, outcome in runs.items()},
    }
    comparisons["synthetic_contract_passed"] = {
        "passed": all(value.get("passed") is True for value in comparisons.values())
    }
    return comparisons


def _environment_record(fake: dict[str, Any]) -> dict[str, Any]:
    return {
        "python": sys.version,
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "thetaverse_version": _thetaverse_version(),
        "dependency_versions": _dependency_versions(),
        "container_digest": None,
        "container_digest_reason": "Harness ran directly on the host; no container digest is claimed.",
        "environment_lock": None,
        "environment_lock_reason": "No immutable environment lock was supplied to this repository-local harness.",
        "fake_fastp": fake,
    }


def find_real_fastp(
    *, explicit: Path | None = None, output_dir: Path | None = None
) -> tuple[Path | None, str | None, dict[str, Any]]:
    """Find a non-fake fastp and verify that ``--version`` succeeds."""
    candidates: list[tuple[str, Path]] = []
    if explicit is not None:
        candidates.append(("explicit", Path(explicit)))
    env_path = os.environ.get("FASTP_EXE")
    if env_path:
        candidates.append(("FASTP_EXE", Path(env_path)))
    found = shutil.which("fastp")
    if found:
        candidates.append(("PATH", Path(found)))
    attempted: list[dict[str, Any]] = []
    for source, candidate in candidates:
        resolved = candidate.expanduser().resolve(strict=False)
        record: dict[str, Any] = {"source": source, "path": str(resolved)}
        attempted.append(record)
        if not resolved.is_file():
            record["accepted"] = False
            record["reason"] = "not a file"
            continue
        if output_dir is not None:
            try:
                resolved.relative_to(output_dir.resolve())
            except ValueError:
                pass
            else:
                record["accepted"] = False
                record["reason"] = "inside harness output directory; treated as fake/local tooling"
                continue
        try:
            completed = subprocess.run(
                [str(resolved), "--version"],
                capture_output=True,
                text=True,
                errors="replace",
                timeout=30,
                check=False,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            record["accepted"] = False
            record["reason"] = f"{type(exc).__name__}: {exc}"
            continue
        output = (completed.stdout or completed.stderr or "").strip()
        version = output.splitlines()[0].strip() if output else None
        record["returncode"] = completed.returncode
        record["version"] = version
        lowered = (version or "").casefold()
        if completed.returncode != 0 or not version:
            record["accepted"] = False
            record["reason"] = "version command failed or returned no version"
        elif "fake" in lowered or "synthetic" in lowered:
            record["accepted"] = False
            record["reason"] = "version identifies fake/synthetic tooling"
        elif re.match(r"^fastp\s+\d+\.\d+\.\d+(?:\s|$)", version) is None:
            record["accepted"] = False
            record["reason"] = "version does not match the expected fastp release format"
        else:
            record["accepted"] = True
            return resolved, version, {"candidates": attempted}
    return None, None, {"candidates": attempted}


def _raw_output_records(run_dir: Path) -> dict[str, Any]:
    records: dict[str, Any] = {}
    for name, suffix in OUTPUT_SUFFIXES.items():
        path = run_dir / "outputs" / suffix
        if path.is_file():
            records[name] = {
                "path": str(path),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        else:
            records[name] = {"path": str(path), "present": False}
    return records


def _blocked_real_pilot(
    report_path: Path,
    code: str,
    reason: str,
    *,
    discovery: dict[str, Any] | None = None,
) -> dict[str, Any]:
    payload = {
        "schema": f"{SCHEMA}.real-fastp-pilot/v1",
        "status": "blocked",
        "passed": False,
        "blocker": {"code": code, "reason": reason},
        "discovery": discovery or {"candidates": []},
        "evidence_class": "real_tool_smoke_pilot",
        "input_kind": "minimal_synthetic_paired_end_fastq",
        "biological_validation": False,
        "e4_closed": False,
        "created_at": utc_now(),
    }
    write_json(report_path, payload)
    return payload


def _fastp_summary_valid(summary: dict[str, Any] | None, *, expected_reads: int) -> bool:
    if not isinstance(summary, dict):
        return False
    before = summary.get("before_filtering")
    after = summary.get("after_filtering")
    if not isinstance(before, dict) or not isinstance(after, dict):
        return False
    before_reads = before.get("total_reads")
    after_reads = after.get("total_reads")
    return (
        isinstance(before_reads, int)
        and not isinstance(before_reads, bool)
        and isinstance(after_reads, int)
        and not isinstance(after_reads, bool)
        and before_reads == expected_reads
        and 0 <= after_reads <= before_reads
    )


def run_real_fastp_pilot(
    output_dir: Path,
    fixture_dir: Path,
    expected_input_hashes: dict[str, str],
    *,
    explicit: Path | None = None,
    discover: bool = True,
    trusted: bool = False,
) -> dict[str, Any]:
    """Run one small real-fastp smoke pilot, or write an explicit blocker."""
    report_path = output_dir / "real-pilot-report.json"
    if not discover:
        return _blocked_real_pilot(
            report_path,
            "real_pilot_disabled",
            "Real-fastp discovery was disabled for this contract-only invocation; no pass is claimed.",
            discovery={"candidates": []},
        )
    executable, version, discovery = find_real_fastp(explicit=explicit, output_dir=output_dir)
    if executable is None:
        reason = "No real fastp executable with a successful non-synthetic --version was found."
        if explicit is not None:
            reason = (
                f"The explicit fastp candidate was unavailable or identified as fake: {explicit}."
            )
        return _blocked_real_pilot(
            report_path, "real_fastp_unavailable", reason, discovery=discovery
        )
    if not trusted:
        return _blocked_real_pilot(
            report_path,
            "real_fastp_trust_not_declared",
            "A real-fastp pilot requires --trust-real-fastp after the operator verifies the executable hash and provenance.",
            discovery=discovery,
        )

    run_dir = output_dir / "real-pilot" / "direct-cli"
    run_dir.mkdir(parents=True, exist_ok=True)
    log_dir = run_dir / "logs"
    argv = _direct_argv(executable, fixture_dir, run_dir)
    environment = os.environ.copy()
    environment.pop("E4_FAKE_FASTP_MODE", None)
    environment.pop("E4_FAKE_FASTP_ARGV_LOG", None)
    started_at = utc_now()
    started = time.monotonic()
    returncode: int | None = None
    error: dict[str, Any] | None = None
    try:
        completed = subprocess.run(
            argv,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=120,
            check=False,
            env=environment,
        )
        returncode = completed.returncode
        stdout_log = _write_log(log_dir / "stdout.log", completed.stdout or "")
        stderr_log = _write_log(log_dir / "stderr.log", completed.stderr or "")
        if completed.returncode != 0:
            error = {
                "type": "NonZeroExit",
                "message": (completed.stderr or completed.stdout or "real fastp failed").strip(),
            }
    except (OSError, subprocess.SubprocessError) as exc:
        stdout_log = _write_log(log_dir / "stdout.log", "")
        stderr_log = _write_log(log_dir / "stderr.log", f"{type(exc).__name__}: {exc}\n")
        error = {"type": type(exc).__name__, "message": str(exc)}
    duration = time.monotonic() - started
    finished_at = utc_now()
    inspection = inspect_outputs(run_dir, synthetic=False, require_nonempty_reads=True)
    json_summary: dict[str, Any] | None = None
    json_path = run_dir / "outputs" / OUTPUT_SUFFIXES["json_report"]
    if json_path.is_file() and json_path.stat().st_size:
        try:
            payload = json.loads(json_path.read_text(encoding="utf-8"))
            if isinstance(payload, dict):
                json_summary = (
                    payload.get("summary") if isinstance(payload.get("summary"), dict) else None
                )
        except (OSError, UnicodeError, ValueError):
            json_summary = None
    current_hashes = input_hashes(fixture_dir)
    inputs_unchanged = current_hashes == expected_input_hashes
    summary_valid = _fastp_summary_valid(json_summary, expected_reads=8)
    html_path = run_dir / "outputs" / OUTPUT_SUFFIXES["html_report"]
    html_valid = False
    if html_path.is_file():
        try:
            html_valid = "fastp report" in html_path.read_text(encoding="utf-8").casefold()
        except (OSError, UnicodeError):
            html_valid = False
    passed = bool(
        returncode == 0
        and error is None
        and inspection.ok
        and inputs_unchanged
        and summary_valid
        and html_valid
    )
    payload = {
        "schema": f"{SCHEMA}.real-fastp-pilot/v1",
        "status": "passed" if passed else "failed",
        "passed": passed,
        "evidence_class": "real_tool_smoke_pilot",
        "input_kind": "minimal_synthetic_paired_end_fastq",
        "biological_validation": False,
        "e4_closed": False,
        "created_at": finished_at,
        "discovery": discovery,
        "tool": {
            "name": "fastp",
            "executable": str(executable),
            "executable_sha256": sha256_file(executable),
            "version": version,
        },
        "inputs": {
            "sha256_before": expected_input_hashes,
            "sha256_after": current_hashes,
            "unchanged": inputs_unchanged,
        },
        "argv": argv,
        "returncode": returncode,
        "started_at": started_at,
        "finished_at": finished_at,
        "duration_s": round(duration, 6),
        "outputs": _raw_output_records(run_dir),
        "output_inspection": inspection.as_dict(),
        "json_summary": json_summary,
        "fastp_summary_valid": summary_valid,
        "html_report_valid": html_valid,
        "logs": {
            "stdout": _artifact(stdout_log),
            "stderr": _artifact(stderr_log),
        },
        "error": error,
        "limitations": [
            "One real executable on one minimal synthetic FASTQ fixture; not a real cohort.",
            "No reference database is applicable to fastp.",
            "No three-way real-tool equivalence or biological accuracy claim is made.",
            "HTML/JSON are checked for fastp-specific summary fields and report identity, not normalized for equivalence in this smoke pilot.",
        ],
    }
    write_json(report_path, payload)
    return payload


def _write_failure_csv(path: Path, failures: list[dict[str, Any]]) -> None:
    fields = (
        "control_id",
        "path",
        "expected",
        "detected",
        "status",
        "returncode",
        "error_type",
        "duration_s",
        "detail",
    )
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(failures)


def _artifact_index(root: Path) -> list[dict[str, Any]]:
    artifacts: list[dict[str, Any]] = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.name == "manifest.json":
            continue
        artifacts.append(
            {
                "path": path.relative_to(root).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    return artifacts


def _markdown_report(report: dict[str, Any]) -> str:
    lines = [
        "# E4 synthetic contract evidence",
        "",
        f"- Overall status: **{report['status']}**",
        f"- Synthetic contract checks: **{report['synthetic_contract_status']}**",
        f"- Real-fastp smoke pilot: **{report['real_pilot_status']}**",
        "- E4 status: **open**",
        "- Evidence class: **contract evidence only; not L3/L4 biological validation**",
        "",
        "> The fake fastp performs an identity transform. No quality-filtering,",
        "> biological-accuracy, cohort, or scientific-validation claim is made.",
        "",
        "## Positive three-way checks",
        "",
        "| Check | Passed |",
        "| --- | --- |",
    ]
    for name, value in report["comparisons"].items():
        lines.append(f"| {name} | {value.get('passed')} |")
    lines.extend(
        [
            "",
            "## Negative controls",
            "",
            "| Control | Applicable | Detected | Status |",
            "| --- | --- | --- | --- |",
        ]
    )
    for control in report["negative_controls"]:
        lines.append(
            f"| {control['id']} | {control['applicable']} | {control['detected']} | {control['status']} |"
        )
    lines.extend(["", "## Blockers", ""])
    if report["blockers"]:
        for blocker in report["blockers"]:
            lines.append(f"- `{blocker['code']}`: {blocker['reason']}")
    else:
        lines.append(
            "- None for the limited harness scope; E4 remains open for the full real-tool campaign."
        )
    lines.extend(
        [
            "",
            "## Artifacts",
            "",
            "- `manifest.json`: inputs, argv, versions, timestamps, durations, outputs, logs, and failure table.",
            "- `comparison.json`: detailed three-way comparison.",
            "- `failure-table.json` and `failure-table.csv`: negative-control outcomes.",
            "- `real-pilot-report.json`: real-fastp pilot or explicit blocker.",
            "- `runs/` and `negative-controls/`: raw synthetic artifacts.",
            "",
        ]
    )
    return "\n".join(lines)


def run_harness(
    output_dir: str | Path,
    *,
    real_fastp: str | Path | None = None,
    discover_real_fastp: bool = True,
    trust_real_fastp: bool = False,
) -> dict[str, Any]:
    """Run the complete synthetic E4 harness and write its evidence bundle."""
    root = Path(output_dir).expanduser().resolve()
    if root.exists():
        if not root.is_dir():
            raise ValueError(f"output directory is not a directory: {root}")
        if any(root.iterdir()):
            raise ValueError(f"output directory must be new or empty: {root}")
    else:
        root.mkdir(parents=True)

    harness_started_at = utc_now()
    harness_started = time.monotonic()
    fixture_dir = root / "inputs"
    fixture = create_fixture(fixture_dir)
    expected_input_hashes = input_hashes(fixture_dir)
    fake_executable, fake_record = install_fake_fastp(root / "bin")
    spec = normalization_spec()
    spec_path = root / "normalization-spec.json"
    write_json(spec_path, spec)

    runs = {
        path_kind: run_path(path_kind, root / "runs" / path_kind, fixture_dir, fake_executable)
        for path_kind in PATH_KINDS
    }
    comparisons = compare_positive_runs(runs, fixture_dir, expected_input_hashes)
    write_json(root / "comparison.json", comparisons)

    controls, failures = run_negative_controls(
        fixture_dir, root / "negative-controls", fake_executable
    )
    for path_kind, outcome in runs.items():
        if not outcome.ok:
            failures.append(
                _failure_entry(
                    "positive_path",
                    path_kind,
                    outcome,
                    expected="successful synthetic contract run",
                    detected=False,
                )
            )
    write_json(root / "failure-table.json", failures)
    _write_failure_csv(root / "failure-table.csv", failures)

    real_pilot = run_real_fastp_pilot(
        root,
        fixture_dir,
        expected_input_hashes,
        explicit=Path(real_fastp) if real_fastp is not None else None,
        discover=discover_real_fastp,
        trusted=trust_real_fastp,
    )

    final_input_hashes = input_hashes(fixture_dir)
    inputs_unchanged = final_input_hashes == expected_input_hashes
    applicable_controls = [control for control in controls if control["applicable"]]
    controls_passed = all(control["status"] == "pass" for control in applicable_controls)
    synthetic_passed = bool(
        comparisons["synthetic_contract_passed"]["passed"] and controls_passed and inputs_unchanged
    )
    blockers: list[dict[str, str]] = []
    if real_pilot["status"] == "blocked":
        blockers.append(real_pilot["blocker"])
    if not inputs_unchanged:
        blockers.append(
            {
                "code": "immutable_input_changed",
                "reason": "The shared synthetic input SHA256 changed during the harness run.",
            }
        )
    if synthetic_passed and real_pilot["status"] == "passed":
        status = "passed"
    elif not synthetic_passed or real_pilot["status"] == "failed":
        status = "failed"
    else:
        status = "blocked"

    finished_at = utc_now()
    duration = time.monotonic() - harness_started
    report: dict[str, Any] = {
        "schema": SCHEMA,
        "status": status,
        "synthetic_contract_status": "passed" if synthetic_passed else "failed",
        "real_pilot_status": real_pilot["status"],
        "evidence_class": "synthetic_contract_evidence",
        "biological_validation": False,
        "maturity_claim": "none; not L3/L4 biological validation",
        "e4_status": "open",
        "e4_closed": False,
        "pass_scope": (
            "synthetic three-way contract checks plus one real-fastp smoke pilot only; E4 remains open"
            if status == "passed"
            else None
        ),
        "created_at": finished_at,
        "comparisons": comparisons,
        "negative_controls": controls,
        "negative_control_summary": {
            "applicable": len(applicable_controls),
            "passed": sum(control["status"] == "pass" for control in applicable_controls),
            "not_applicable": len(controls) - len(applicable_controls),
        },
        "input_hashes": final_input_hashes,
        "inputs_unchanged": inputs_unchanged,
        "blockers": blockers,
        "manifest": "manifest.json",
        "real_pilot_report": "real-pilot-report.json",
    }
    write_json(root / "report.json", report)
    (root / "report.md").write_text(_markdown_report(report), encoding="utf-8")

    manifest: dict[str, Any] = {
        "schema": SCHEMA,
        "status": status,
        "evidence_class": "synthetic_contract_evidence",
        "biological_validation": False,
        "maturity_claim": "none; not L3/L4 biological validation",
        "e4": {"status": "open", "closed": False},
        "started_at": harness_started_at,
        "finished_at": finished_at,
        "duration_s": round(duration, 6),
        "inputs": {
            "fixture": fixture,
            "sha256": final_input_hashes,
            "immutable": inputs_unchanged,
            "shared_by_positive_paths": True,
        },
        "parameters": {
            "tool": "fastp",
            "paired_end": True,
            "threads": 1,
            "fake_transform": "identity",
            "seed": None,
            "seed_reason": "No randomness is used by the deterministic fixture or fake executable.",
        },
        "database": {
            "applicable": False,
            "reason": "fastp consumes reads and does not require a reference database in this adapter contract.",
        },
        "normalization_spec": spec,
        "normalization_spec_artifact": _artifact(spec_path),
        "environment": _environment_record(fake_record),
        "versions": {
            "fake_fastp": fake_fastp_version(runs),
            "real_fastp": real_pilot.get("tool", {}).get("version"),
            "thetaverse": _thetaverse_version(),
            "python": platform.python_version(),
        },
        "runs": [runs[path_kind].as_dict() for path_kind in PATH_KINDS],
        "comparisons": comparisons,
        "negative_controls": controls,
        "failure_table": failures,
        "real_pilot": {
            "status": real_pilot["status"],
            "passed": real_pilot["passed"],
            "report": _artifact(root / "real-pilot-report.json"),
            "blocker": real_pilot.get("blocker"),
        },
        "blockers": blockers,
        "limitations": [
            "Synthetic FASTQ and fake fastp provide executable contract evidence only.",
            "The independent baseline is repository-local and is not an external reference.",
            "A real-fastp smoke pilot, when available, uses the same minimal synthetic FASTQ and is not a real cohort.",
            "No L3/L4 biological validation, scientific result, or E4 closure is claimed.",
        ],
        "artifacts": _artifact_index(root),
    }
    write_json(root / "manifest.json", manifest)
    return report


def fake_fastp_version(runs: dict[str, RunOutcome]) -> str | None:
    versions = [outcome.version for outcome in runs.values() if outcome.version]
    return versions[0] if versions else None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", required=True, type=Path, help="New or empty evidence directory"
    )
    parser.add_argument(
        "--real-fastp",
        type=Path,
        default=None,
        help="Explicit real fastp candidate; fake/synthetic version strings are rejected",
    )
    parser.add_argument(
        "--trust-real-fastp",
        action="store_true",
        help="Trust the explicit --real-fastp executable after operator hash/provenance review",
    )
    parser.add_argument(
        "--no-real-pilot",
        action="store_true",
        help="Skip real-fastp discovery and emit an explicit blocker (never a pass)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.no_real_pilot and args.real_fastp is not None:
        parser.error("--no-real-pilot and --real-fastp are mutually exclusive")
    if args.trust_real_fastp and args.real_fastp is None:
        parser.error("--trust-real-fastp requires an explicit --real-fastp path")
    try:
        report = run_harness(
            args.output_dir,
            real_fastp=args.real_fastp,
            discover_real_fastp=not args.no_real_pilot,
            trust_real_fastp=args.trust_real_fastp,
        )
    except (OSError, ValueError, AssertionError) as exc:
        print(f"E4 harness error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    print(
        json.dumps(
            {
                "status": report["status"],
                "synthetic_contract_status": report["synthetic_contract_status"],
                "real_pilot_status": report["real_pilot_status"],
                "e4_status": report["e4_status"],
                "output_dir": str(args.output_dir.resolve()),
            },
            sort_keys=True,
        )
    )
    if report["status"] == "passed":
        return 0
    if report["status"] == "blocked":
        return 2
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
