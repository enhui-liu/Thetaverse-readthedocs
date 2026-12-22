"""Fault injection for bounded directory-lock recovery and existing rollback."""

from pathlib import Path

import pytest

from thetaverse.io import _serialize


def _locked():
    exc = PermissionError("simulated Windows directory sharing/access lock")
    exc.winerror = 5
    return exc


def test_transient_windows_lock_retries_without_partial_install(tmp_path, monkeypatch):
    destination = tmp_path / "result"
    original = Path.replace
    calls = []

    def replace(source, target):
        if target == destination:
            calls.append(1)
            if len(calls) < 3:
                raise _locked()
        return original(source, target)

    monkeypatch.setattr(Path, "replace", replace)
    monkeypatch.setattr(_serialize.time, "sleep", lambda delay: None)
    _serialize._atomic_directory_write(
        destination, overwrite=False, writer=lambda p: (p / "result.txt").write_text("complete")
    )
    assert (destination / "result.txt").read_text() == "complete"
    assert len(calls) == 3


def test_permanent_staging_lock_restores_original_and_surfaces_failure(tmp_path, monkeypatch):
    destination = tmp_path / "result"
    destination.mkdir()
    (destination / "result.txt").write_text("original")
    original = Path.replace
    calls = []

    def replace(source, target):
        if ".tmp-" in source.name:
            calls.append(1)
            raise _locked()
        return original(source, target)

    monkeypatch.setattr(Path, "replace", replace)
    monkeypatch.setattr(_serialize.time, "sleep", lambda delay: None)
    with pytest.raises(PermissionError):
        _serialize._atomic_directory_write(
            destination,
            overwrite=True,
            writer=lambda p: (p / "result.txt").write_text("replacement"),
        )
    assert len(calls) == 6
    assert (destination / "result.txt").read_text() == "original"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["result"]
