"""Executable-level output contracts for the QUAST adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import QuastRunner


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


def _quast_stub(path: Path, *, report: str | None = None) -> Path:
    report_literal = repr(report) if report is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('-o') + 1])
out.mkdir(parents=True, exist_ok=True)
report = {report_literal}
if report is not None:
    (out / 'report.tsv').write_text(report, encoding='utf-8')
""",
    )


VALID_REPORT = "Assembly\t# contigs (>= 0 bp)\tTotal length\nassembly.fa\t2\t1000\n"


def test_quast_build_command_matches_official_cli(tmp_path: Path) -> None:
    runner = QuastRunner(executable=tmp_path / "quast", dry_run=True)
    argv = runner.build_command(
        "/contigs with spaces.fa",
        "/results with spaces",
        threads=8,
        min_contig=500,
        reference="/reference.fa",
    )
    assert argv[0] == str(tmp_path / "quast")
    assert argv[argv.index("-o") + 1] == str(Path("/results with spaces"))
    assert argv[argv.index("-t") + 1] == "8"
    assert argv[argv.index("--min-contig") + 1] == "500"
    assert argv[argv.index("-r") + 1] == str(Path("/reference.fa"))
    # Some adapters render the reads path natively, others pass it verbatim.
    reads_element = argv[-1]
    assert reads_element in {
        "/contigs with spaces.fa",
        str(Path("/contigs with spaces.fa")),
    }


def test_quast_dry_run_is_planning_only(tmp_path: Path) -> None:
    output_dir = tmp_path / "nested" / "quast"
    runner = QuastRunner(executable=tmp_path / "quast", dry_run=True, resume=False)

    result = runner.assess(tmp_path / "contigs.fa", output_dir)

    assert result.dry_run
    assert result.outputs == [output_dir / "report.tsv"]
    assert not output_dir.exists()


def test_quast_real_run_validates_report_and_provenance(tmp_path: Path) -> None:
    executable = _quast_stub(tmp_path / "bin" / "quast", report=VALID_REPORT)
    output_dir = tmp_path / "results with spaces"
    runner = QuastRunner(executable=executable, dry_run=False, resume=False)

    result = runner.assess(tmp_path / "contigs.fa", output_dir)

    report = output_dir / "report.tsv"
    assert result.ok and result.outputs == [report]
    assert runner.provenance[0].outputs == [str(report)]
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "report",
    [
        None,
        "Assembly\tTotal length\n",
        "Assembly\tTotal length\nassembly.fa\tnot-a-number\n",
    ],
    ids=["missing", "no-rows", "non-numeric"],
)
def test_quast_zero_exit_without_usable_report_is_not_success(
    tmp_path: Path, report: str | None
) -> None:
    executable = _quast_stub(tmp_path / "bin" / "quast", report=report)
    runner = QuastRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid report|declared report"):
        runner.assess(tmp_path / "contigs.fa", tmp_path / "results")
    assert runner.provenance[0].notes


def test_quast_resume_still_validates_existing_report(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    (output_dir / "report.tsv").write_text(VALID_REPORT, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = QuastRunner(executable=executable, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "contigs.fa", output_dir)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_quast_resume_rejects_report_directory(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    (output_dir / "report.tsv").mkdir(parents=True)
    runner = QuastRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="did not create"):
        runner.assess(tmp_path / "contigs.fa", output_dir)
