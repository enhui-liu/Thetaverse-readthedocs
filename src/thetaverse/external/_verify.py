"""Real-environment verification for external tools and Python bridges.

The adapter registry answers a narrow question: *can ThetaVerse construct a
command for this tool?*  It must not be confused with evidence that the tool is
installed, configured, or able to complete a real run.  This module keeps that
distinction explicit.

Verification never enables ``dry_run``.  A runner first has to be discoverable,
answer its version command, and (when it declares one) resolve a valid reference
database.  That only makes it ``ready_not_verified``.  A tool becomes
``verified`` only when the caller supplies a real, shell-free :class:`SmokeSpec`
whose command succeeds and produces the declared evidence.
"""

from __future__ import annotations

import subprocess
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.exceptions import ThetaVerseError

__all__ = [
    "SmokeSpec",
    "VerificationResult",
    "verify_runner",
    "verify_bridge",
    "verification_matrix",
]

BridgeSmoke = Callable[[Any], Any]


@dataclass(frozen=True)
class SmokeSpec:
    """A real command used to verify one tool.

    ``argv`` contains arguments *after* the discovered executable.  The
    command is always executed with ``shell=False``.  At least one output path
    or one ``stdout_contains`` value is required when a smoke test is supplied;
    a bare ``--help`` command is an environment health check, not proof that a
    workflow can produce an artifact.
    """

    argv: tuple[str, ...]
    outputs: tuple[str | Path, ...] = ()
    stdout_contains: tuple[str, ...] = ()
    stdout_not_contains: tuple[str, ...] = ()
    cwd: str | Path | None = None
    timeout_s: float = 120.0
    expected_returncode: int = 0

    def __post_init__(self) -> None:
        if not self.argv:
            raise ValueError("SmokeSpec.argv must contain at least one argument")
        if not self.outputs and not self.stdout_contains:
            raise ValueError(
                "A smoke test must declare outputs or stdout_contains; "
                "a version/help check is not a functional verification"
            )
        if self.timeout_s <= 0:
            raise ValueError("SmokeSpec.timeout_s must be positive")
        if self.expected_returncode != 0:
            raise ValueError("functional verification requires a successful zero exit status")


@dataclass(frozen=True)
class VerificationResult:
    """Evidence collected for one registered runner or Python bridge."""

    name: str
    kind: str
    adapter: bool = True
    executable: str | None = None
    package: str | None = None
    version: str | None = None
    database: str | None = None
    database_path: str | None = None
    status: str = "unverified"
    smoke_status: str = "not_run"
    smoke_returncode: int | None = None
    smoke_duration_s: float = 0.0
    reason: str = ""

    @property
    def verified(self) -> bool:
        """Whether a real smoke command passed."""
        return self.status == "verified"

    def as_dict(self) -> dict[str, Any]:
        """Return a JSON-serialisable representation."""
        return {
            "name": self.name,
            "kind": self.kind,
            "adapter": self.adapter,
            "executable": self.executable,
            "package": self.package,
            "version": self.version,
            "database": self.database,
            "database_path": self.database_path,
            "status": self.status,
            "smoke_status": self.smoke_status,
            "smoke_returncode": self.smoke_returncode,
            "smoke_duration_s": self.smoke_duration_s,
            "reason": self.reason,
        }


def _version_check(runner: Any, *, timeout_s: float) -> tuple[str | None, str | None]:
    """Run a runner's version command with a bounded timeout.

    ``ToolRunner.version`` deliberately hides failures and uses a generous
    timeout for normal analysis.  Verification needs to report the failure
    reason and must not hang on a broken wrapper, so it performs the bounded
    check directly.
    """

    if not runner.version_args:
        return None, "runner declares no version command"
    executable = runner.find_executable(required=True)
    try:
        completed = subprocess.run(
            [executable, *runner.version_args],
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return None, f"version command timed out after {timeout_s:g}s"
    except (OSError, subprocess.SubprocessError) as exc:
        return None, f"version command could not start: {exc}"
    output = (completed.stdout or completed.stderr or "").strip()
    if completed.returncode != 0:
        detail = output.splitlines()[-1] if output else "no diagnostic output"
        return None, f"version command exited {completed.returncode}: {detail}"
    if not output:
        return None, "version command returned no output"
    return output.splitlines()[0].strip(), None


def _run_smoke(runner: Any, spec: SmokeSpec) -> tuple[str, int, float, str]:
    """Execute one supplied smoke command and validate its evidence."""

    executable = runner.find_executable(required=True)
    cwd = Path(spec.cwd).expanduser() if spec.cwd is not None else None
    for output in spec.outputs:
        path = Path(output).expanduser()
        if not path.is_absolute() and cwd is not None:
            path = cwd / path
        if path.exists() or path.is_symlink():
            return (
                "failed",
                -1,
                0.0,
                f"smoke output already exists; use a fresh destination: {path}",
            )
    started = time.monotonic()
    try:
        completed = subprocess.run(
            [executable, *spec.argv],
            cwd=str(cwd) if cwd is not None else None,
            capture_output=True,
            text=True,
            timeout=spec.timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired:
        duration = time.monotonic() - started
        return "failed", -1, duration, f"smoke command timed out after {spec.timeout_s:g}s"
    except (OSError, subprocess.SubprocessError) as exc:
        duration = time.monotonic() - started
        return "failed", -1, duration, f"smoke command could not start: {exc}"

    duration = time.monotonic() - started
    if completed.returncode != spec.expected_returncode:
        detail = (completed.stderr or completed.stdout or "").strip().splitlines()
        tail = detail[-1] if detail else "no diagnostic output"
        return (
            "failed",
            completed.returncode,
            duration,
            f"expected return code {spec.expected_returncode}, got {completed.returncode}: {tail}",
        )

    combined = f"{completed.stdout}\n{completed.stderr}"
    missing_stdout = [needle for needle in spec.stdout_contains if needle not in combined]
    if missing_stdout:
        return (
            "failed",
            completed.returncode,
            duration,
            "missing expected output text: " + ", ".join(repr(x) for x in missing_stdout),
        )

    forbidden_stdout = [needle for needle in spec.stdout_not_contains if needle in combined]
    if forbidden_stdout:
        return (
            "failed",
            completed.returncode,
            duration,
            "found forbidden output text: " + ", ".join(repr(x) for x in forbidden_stdout),
        )

    missing_files: list[str] = []
    for output in spec.outputs:
        path = Path(output).expanduser()
        if not path.is_absolute() and cwd is not None:
            path = cwd / path
        if not path.exists():
            missing_files.append(str(path))
    if missing_files:
        return (
            "failed",
            completed.returncode,
            duration,
            "declared output(s) were not produced: " + ", ".join(missing_files),
        )
    return "passed", completed.returncode, duration, "real smoke command passed"


def verify_runner(
    name: str,
    *,
    smoke: SmokeSpec | None = None,
    version_timeout_s: float = 10.0,
) -> VerificationResult:
    """Verify one registered executable adapter without using ``dry_run``.

    A result is ``ready_not_verified`` until a real :class:`SmokeSpec` passes.
    This is intentional: finding a binary and printing its version is not the
    same as running a complete analysis.
    """

    from . import get_runner

    try:
        runner = get_runner(name, dry_run=False)
    except KeyError as exc:
        raise ValueError(str(exc)) from exc

    database = getattr(runner, "database", None)
    executable = runner.find_executable(required=False)
    base: dict[str, Any] = {
        "name": name,
        "kind": "runner",
        "executable": executable,
        "database": database,
    }
    if executable is None:
        return VerificationResult(
            **base,
            status="missing_executable",
            reason="executable was not found on PATH or its override variable",
        )

    version, version_error = _version_check(runner, timeout_s=version_timeout_s)
    if version_error:
        version_status = "version_timeout" if "timed out" in version_error else "version_failed"
        return VerificationResult(
            **base,
            version=version,
            status=version_status,
            reason=version_error,
        )

    database_path: str | None = None
    if database:
        try:
            resolved = runner.resolve_database(required=False)
        except (OSError, ThetaVerseError) as exc:
            resolved = None
            database_error = str(exc)
        else:
            database_error = ""
        if resolved is None:
            return VerificationResult(
                **base,
                version=version,
                status="missing_database",
                reason=(
                    database_error
                    or "declared reference database was not found or failed validation"
                ),
            )
        database_path = str(resolved)

    if smoke is None:
        return VerificationResult(
            **base,
            version=version,
            database_path=database_path,
            status="ready_not_verified",
            reason=(
                "binary, version and declared database passed; no functional smoke test supplied"
            ),
        )

    smoke_status, returncode, duration, reason = _run_smoke(runner, smoke)
    return VerificationResult(
        **base,
        version=version,
        database_path=database_path,
        status="verified" if smoke_status == "passed" else "smoke_failed",
        smoke_status=smoke_status,
        smoke_returncode=returncode,
        smoke_duration_s=duration,
        reason=reason,
    )


def verify_bridge(name: str, *, smoke: BridgeSmoke | None = None) -> VerificationResult:
    """Check one Python-package bridge.

    Package importability is reported separately from functional verification;
    bridge operations need a caller-provided real input. When ``smoke`` is
    supplied it receives the non-dry bridge and must execute a real operation;
    returning a ``BridgeResult(dry_run=True)`` is rejected.
    """

    from . import get_bridge

    try:
        bridge = get_bridge(name, dry_run=False)
    except KeyError as exc:
        raise ValueError(str(exc)) from exc
    package = bridge.package
    base: dict[str, Any] = {"name": name, "kind": "bridge", "package": package}
    if not bridge.is_available():
        return VerificationResult(
            **base,
            status="missing_package",
            reason=f"Python package {package!r} is not importable",
        )
    try:
        version = bridge.version()
    except Exception as exc:  # pragma: no cover - dependency-specific imports
        return VerificationResult(
            **base,
            status="package_failed",
            reason=f"package imported but version query failed: {exc}",
        )
    if smoke is None:
        return VerificationResult(
            **base,
            version=version,
            status="ready_not_verified",
            reason="package is importable; no functional bridge smoke test supplied",
        )
    started = time.monotonic()
    try:
        smoke_result = smoke(bridge)
    except Exception as exc:  # pragma: no cover - dependency-specific operations
        return VerificationResult(
            **base,
            version=version,
            status="smoke_failed",
            smoke_status="failed",
            smoke_duration_s=time.monotonic() - started,
            reason=f"bridge smoke test failed: {exc}",
        )
    duration = time.monotonic() - started
    if smoke_result is None:
        return VerificationResult(
            **base,
            version=version,
            status="smoke_failed",
            smoke_status="failed",
            smoke_duration_s=duration,
            reason="bridge smoke test returned no result; assert a real operation result",
        )
    if bool(getattr(smoke_result, "dry_run", False)):
        return VerificationResult(
            **base,
            version=version,
            status="smoke_failed",
            smoke_status="failed",
            smoke_duration_s=duration,
            reason="bridge smoke test returned a dry-run result",
        )
    if hasattr(smoke_result, "ok") and not bool(smoke_result.ok):
        return VerificationResult(
            **base,
            version=version,
            status="smoke_failed",
            smoke_status="failed",
            smoke_duration_s=duration,
            reason="bridge smoke test returned an unsuccessful result",
        )
    return VerificationResult(
        **base,
        version=version,
        status="verified",
        smoke_status="passed",
        smoke_duration_s=duration,
        reason="real bridge smoke test passed",
    )


def verification_matrix(
    names: Sequence[str] | None = None,
    *,
    include_bridges: bool = True,
    bridge_names: Sequence[str] | None = None,
    smoke_tests: Mapping[str, SmokeSpec] | None = None,
    bridge_smoke_tests: Mapping[str, BridgeSmoke] | None = None,
    version_timeout_s: float = 10.0,
) -> list[VerificationResult]:
    """Return a truthful environment matrix for runners and bridges.

    ``smoke_tests`` maps runner names to real, shell-free commands. Entries
    omitted from the mapping can never be marked ``verified`` by this function.
    ``bridge_smoke_tests`` maps Python bridge names to callables that execute a
    real operation on the supplied non-dry bridge.
    """

    from . import PYECO_BRIDGES, RUNNERS, _ensure_runner_plugins

    _ensure_runner_plugins()

    runner_names = list(names) if names is not None else sorted(RUNNERS)
    unknown = sorted(set(runner_names) - set(RUNNERS))
    if unknown:
        raise ValueError(f"Unknown runner(s): {unknown}. Known: {sorted(RUNNERS)}")
    smoke_tests = smoke_tests or {}
    unknown_smoke = sorted(set(smoke_tests) - set(RUNNERS))
    if unknown_smoke:
        raise ValueError(
            f"Smoke config names unknown runner(s): {unknown_smoke}. Known: {sorted(RUNNERS)}"
        )
    invalid_smoke = sorted(
        name for name, spec in smoke_tests.items() if not isinstance(spec, SmokeSpec)
    )
    if invalid_smoke:
        raise TypeError(f"Smoke test entries must be SmokeSpec objects: {invalid_smoke}")
    bridge_smoke_tests = bridge_smoke_tests or {}
    results = [
        verify_runner(
            name,
            smoke=smoke_tests.get(name),
            version_timeout_s=version_timeout_s,
        )
        for name in runner_names
    ]

    if include_bridges:
        selected_bridges = list(bridge_names) if bridge_names is not None else sorted(PYECO_BRIDGES)
        unknown_bridges = sorted(set(selected_bridges) - set(PYECO_BRIDGES))
        if unknown_bridges:
            raise ValueError(
                f"Unknown bridge(s): {unknown_bridges}. Known: {sorted(PYECO_BRIDGES)}"
            )
        unknown_bridge_smoke = sorted(set(bridge_smoke_tests) - set(PYECO_BRIDGES))
        if unknown_bridge_smoke:
            raise ValueError(
                "Bridge smoke config names unknown bridge(s): "
                f"{unknown_bridge_smoke}. Known: {sorted(PYECO_BRIDGES)}"
            )
        results.extend(
            verify_bridge(name, smoke=bridge_smoke_tests.get(name)) for name in selected_bridges
        )
    return results
