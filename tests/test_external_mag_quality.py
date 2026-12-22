"""Real executable-level checks for the CheckM2 adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import Checkm2Runner
from thetaverse.mag import read_mag_quality


def _make_executable(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if os.name == "nt":
        # cmd does not honour shebangs: launch a sibling script through a
        # batch file so the runner sees a launchable executable.
        script = path.with_name(path.name + ".py")
        script.write_text(body + "\n", encoding="utf-8")
        launcher = path.with_name(path.name + ".bat")
        launcher.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{script}" %*\n', encoding="utf-8"
        )
        return launcher
    path.write_text(f"#!{sys.executable}\n{body}\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _checkm2_stub(path: Path, *, report: str | None = None) -> Path:
    report_literal = repr(report) if report is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('--output-directory') + 1])
out.mkdir(parents=True, exist_ok=True)
report = {report_literal}
if report is not None:
    (out / 'quality_report.tsv').write_text(report, encoding='utf-8')
""",
    )


VALID_REPORT = "Name\tCompleteness\tContamination\tGenome size\nbin-1\t95.0\t2.0\t2000000\n"


def test_checkm2_build_command_matches_official_cli_and_keeps_paths_raw(
    tmp_path: Path,
) -> None:
    database = tmp_path / "checkm2 data"
    database.mkdir()
    (database / "uniref100.KO.1.dmnd").write_text("placeholder", encoding="utf-8")
    runner = Checkm2Runner(executable=tmp_path / "checkm2", dry_run=True)
    argv = runner.build_command(
        "/bins with spaces & symbols",
        "/results with spaces",
        threads=8,
        extension="fa.gz",
        database_path=database,
    )

    assert argv[0] == str(tmp_path / "checkm2")
    assert argv[1] == "predict"
    assert argv[argv.index("--input") + 1] == str(Path("/bins with spaces & symbols"))
    assert argv[argv.index("--output-directory") + 1] == str(Path("/results with spaces"))
    assert argv[argv.index("--threads") + 1] == "8"
    assert argv[argv.index("--extension") + 1] == "fa.gz"
    assert argv[argv.index("--database_path") + 1] == str(
        (database / "uniref100.KO.1.dmnd").resolve()
    )


def test_checkm2_dry_run_is_planning_only(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    runner = Checkm2Runner(executable=tmp_path / "checkm2", dry_run=True, resume=False)

    result = runner.assess(tmp_path / "bins", output_dir)

    assert result.dry_run
    assert result.outputs == [output_dir / "quality_report.tsv"]
    assert not output_dir.exists()


def test_checkm2_explicit_missing_database_is_not_silently_omitted(tmp_path):
    runner = Checkm2Runner(executable=sys.executable, dry_run=False)
    with pytest.raises((ValidationError, FileNotFoundError)):
        runner.build_command(
            tmp_path / "bins", tmp_path / "out", database_path=tmp_path / "missing.dmnd"
        )


def test_checkm2_ambiguous_database_directory_requires_explicit_file(tmp_path):
    database = tmp_path / "db"
    database.mkdir()
    for name in ["one.dmnd", "two.dmnd"]:
        (database / name).write_bytes(b"db")
    runner = Checkm2Runner(executable=tmp_path / "checkm2", dry_run=True)
    with pytest.raises(ValidationError):
        runner.build_command(tmp_path / "bins", tmp_path / "out", database_path=database)


@pytest.mark.skipif(
    sys.platform == "win32", reason="POSIX executable fixture; actual tool runs under WSL"
)
def test_checkm2_real_run_requires_parseable_quality_report(tmp_path: Path) -> None:
    executable = _checkm2_stub(tmp_path / "bin" / "checkm2", report=VALID_REPORT)
    output_dir = tmp_path / "results with spaces"
    runner = Checkm2Runner(executable=executable, dry_run=False, resume=False)

    result = runner.assess(tmp_path / "bins", output_dir)

    report = output_dir / "quality_report.tsv"
    assert result.ok and result.outputs == [report]
    assert runner.provenance[0].operation == "external.checkm2.assess"
    assert runner.provenance[0].outputs == [str(report)]
    assert read_mag_quality(report)["genome"].tolist() == ["bin-1"]


@pytest.mark.parametrize(
    "report",
    [
        None,
        "Name\tCompleteness\nmissing-contamination\t95\n",
        "Name\tCompleteness\tContamination\nbad\t101\t2\n",
    ],
    ids=["missing", "missing-column", "out-of-range"],
)
@pytest.mark.skipif(
    sys.platform == "win32", reason="POSIX executable fixture; actual tool runs under WSL"
)
def test_checkm2_zero_exit_without_valid_report_is_not_success(
    tmp_path: Path, report: str | None
) -> None:
    executable = _checkm2_stub(tmp_path / "bin" / "checkm2", report=report)
    runner = Checkm2Runner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match="quality report"):
        runner.assess(tmp_path / "bins", tmp_path / "results")
    assert runner.provenance[0].notes


def test_checkm2_resume_still_validates_existing_report(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    (output_dir / "quality_report.tsv").write_text(VALID_REPORT, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = Checkm2Runner(executable=executable, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "bins", output_dir)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_checkm2_resume_rejects_report_path_that_is_a_directory(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    (output_dir / "quality_report.tsv").mkdir(parents=True)
    runner = Checkm2Runner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="did not create"):
        runner.assess(tmp_path / "bins", output_dir)
