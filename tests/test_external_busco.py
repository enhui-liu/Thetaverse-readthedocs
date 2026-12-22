"""Executable-level output contracts for the BUSCO adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import BuscoRunner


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


def _busco_stub(path: Path, *, summary: str | None = None) -> Path:
    summary_literal = repr(summary) if summary is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
name = args[args.index('-o') + 1]
root = Path(args[args.index('--out_path') + 1]) if '--out_path' in args else Path(name)
out = root / name
out.mkdir(parents=True, exist_ok=True)
summary = {summary_literal}
if summary is not None:
    (out / 'short_summary.specific.test.txt').write_text(summary, encoding='utf-8')
""",
    )


VALID_SUMMARY = "# BUSCO version is: 5.7.1\nC:95.0%[S:90.0%,D:5.0%],F:3.0%,M:2.0%,n:100\n"


def test_busco_build_command_preserves_paths_and_flags(tmp_path: Path) -> None:
    runner = BuscoRunner(executable=tmp_path / "busco", dry_run=True)
    argv = runner.build_command(
        "/genome with spaces.fa",
        "sample-output",
        mode="genome",
        lineage="bacteria_odb12",
        out_path="/results with spaces",
        threads=8,
    )
    assert argv[0] == str(tmp_path / "busco")
    assert argv[argv.index("-i") + 1] == str(Path("/genome with spaces.fa"))
    assert argv[argv.index("-o") + 1] == "sample-output"
    assert argv[argv.index("--out_path") + 1] == str(Path("/results with spaces"))
    assert argv[argv.index("-m") + 1] == "genome"
    assert argv[argv.index("-l") + 1] == "bacteria_odb12"
    assert argv[argv.index("-c") + 1] == "8"


def test_busco_dry_run_is_planning_only(tmp_path: Path) -> None:
    runner = BuscoRunner(executable=tmp_path / "busco", dry_run=True, resume=False)

    result = runner.assess(tmp_path / "genome.fa", "sample-output")

    assert result.dry_run
    assert result.outputs == [Path("sample-output")]
    assert not Path("sample-output").exists()


def test_busco_real_run_validates_summary_and_provenance(tmp_path: Path) -> None:
    executable = _busco_stub(tmp_path / "bin" / "busco", summary=VALID_SUMMARY)
    output = tmp_path / "busco-results"
    runner = BuscoRunner(executable=executable, dry_run=False, resume=False)

    result = runner.assess(tmp_path / "genome.fa", "run-1", out_path=output)

    result_dir = output / "run-1"
    assert result.ok and result.outputs == [result_dir]
    assert runner.provenance[0].outputs == [str(result_dir)]
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "summary",
    [None, "# BUSCO report\n", "C:101.0%[S:99.0%,D:2.0%],F:0.0%,M:-1.0%,n:100\n"],
    ids=["missing", "no-percentages", "out-of-range"],
)
def test_busco_zero_exit_without_valid_summary_is_not_success(
    tmp_path: Path, summary: str | None
) -> None:
    executable = _busco_stub(tmp_path / "bin" / "busco", summary=summary)
    runner = BuscoRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.assess(tmp_path / "genome.fa", "run-1", out_path=tmp_path / "results")
    assert runner.provenance[0].notes


def test_busco_resume_still_validates_existing_summary(tmp_path: Path) -> None:
    output = tmp_path / "results" / "run-1"
    output.mkdir(parents=True)
    (output / "short_summary.specific.test.txt").write_text(VALID_SUMMARY, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = BuscoRunner(executable=executable, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "genome.fa", "run-1", out_path=tmp_path / "results")

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_busco_resume_rejects_output_file(tmp_path: Path) -> None:
    output = tmp_path / "results" / "run-1"
    output.parent.mkdir(parents=True)
    output.write_text("not a directory", encoding="utf-8")
    runner = BuscoRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="output directory"):
        runner.assess(tmp_path / "genome.fa", "run-1", out_path=tmp_path / "results")
