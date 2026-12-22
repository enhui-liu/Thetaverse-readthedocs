"""Tests for the Read the Docs post-install constraint drift gate."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "check_constraint_drift.py"
SPEC = importlib.util.spec_from_file_location("check_constraint_drift", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
check_constraint_drift = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check_constraint_drift)


def test_release_constraints_do_not_use_extras() -> None:
    constraints = SCRIPT.parents[2] / "constraints" / "release-python312.txt"
    for raw_line in constraints.read_text(encoding="utf-8").splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if line:
            assert not check_constraint_drift.Requirement(line).extras, line


def test_matching_constraints_pass(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        check_constraint_drift,
        "installed_distributions",
        lambda: {"numpy": "2.5.4", "pandas": "3.1.0"},
    )
    constraints = tmp_path / "constraints.txt"
    constraints.write_text(
        "# stable stack\nnumpy==2.5.4\npandas==3.1.0\n"
        "numba==0.62.1; sys_platform == 'darwin' and platform_machine == 'x86_64'\n",
        encoding="utf-8",
    )
    assert check_constraint_drift.check_constraints(constraints) == [
        "numpy==2.5.4",
        "pandas==3.1.0",
    ]


def test_mismatch_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        check_constraint_drift, "installed_distributions", lambda: {"numpy": "2.4.0"}
    )
    constraints = tmp_path / "constraints.txt"
    constraints.write_text("numpy==2.5.4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="does not satisfy"):
        check_constraint_drift.check_constraints(constraints)


def test_missing_package_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(check_constraint_drift, "installed_distributions", lambda: {})
    constraints = tmp_path / "constraints.txt"
    constraints.write_text("numpy==2.5.4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not installed"):
        check_constraint_drift.check_constraints(constraints)
