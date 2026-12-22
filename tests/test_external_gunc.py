"""Executable-level output contracts for the GUNC adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.core.config import resolve_database
from thetaverse.external import GuncRunner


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


def _gunc_stub(path: Path, *, report: str | None = None) -> Path:
    report_literal = repr(report) if report is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('-o') + 1])
out.mkdir(parents=True, exist_ok=True)
report = {report_literal}
if report is not None:
    (out / 'GUNC.progenomes_2.1.maxCSS_level.tsv').write_text(report, encoding='utf-8')
""",
    )


VALID_REPORT = (
    "genome\tn_genes_called\tn_genes_mapped\tn_contigs\ttaxonomic_level\t"
    "clade_separation_score\tpass.GUNC\n"
    "MAG-1\t100\t90\t4\tgenus\t0.12\tTrue\n"
)


def test_gunc_database_accepts_one_dmnd_file(tmp_path: Path) -> None:
    database = tmp_path / "gunc database.dmnd"
    database.write_text("placeholder", encoding="utf-8")

    assert resolve_database("gunc", database) == database.resolve()

    wrong_suffix = tmp_path / "not-gunc.txt"
    wrong_suffix.write_text("placeholder", encoding="utf-8")
    assert resolve_database("gunc", wrong_suffix, required=False) is None


def test_gunc_build_command_preserves_paths_and_flags(tmp_path: Path) -> None:
    database = tmp_path / "gunc database.dmnd"
    database.write_text("placeholder", encoding="utf-8")
    runner = GuncRunner(executable=tmp_path / "gunc", dry_run=True)
    argv = runner.build_command(
        "/bins with spaces",
        "/results with spaces",
        db_file=database,
        threads=8,
        file_suffix=".fna",
    )
    assert argv[0] == str(tmp_path / "gunc")
    assert argv[1] == "run"
    assert argv[argv.index("-d") + 1] == str(Path("/bins with spaces"))
    assert "-i" not in argv
    assert argv[argv.index("-o") + 1] == str(Path("/results with spaces"))
    assert argv[argv.index("-r") + 1] == str(database.resolve())
    assert argv[argv.index("-t") + 1] == "8"
    assert argv[argv.index("--file_suffix") + 1] == ".fna"


def test_gunc_dry_run_is_planning_only(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "gunc"
    runner = GuncRunner(executable=tmp_path / "gunc", dry_run=True, resume=False)

    result = runner.assess(tmp_path / "bins", output)

    assert result.dry_run
    assert result.outputs == [output]
    assert not output.exists()


def test_gunc_real_run_validates_score_table_and_provenance(tmp_path: Path) -> None:
    executable = _gunc_stub(tmp_path / "bin" / "gunc", report=VALID_REPORT)
    output = tmp_path / "results with spaces"
    runner = GuncRunner(executable=executable, dry_run=False, resume=False)

    result = runner.assess(tmp_path / "bins", output)

    assert result.ok and result.outputs == [output]
    assert runner.provenance[0].outputs == [str(output)]
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "report",
    [
        None,
        "genome\tclade_separation_score\n",
        "genome\tclade_separation_score\nMAG-1\tnot-a-number\n",
        "genome\tclade_separation_score\nMAG-1\t1.2\n",
    ],
    ids=["missing", "no-rows", "non-numeric", "out-of-range"],
)
def test_gunc_zero_exit_without_usable_score_table_is_not_success(
    tmp_path: Path, report: str | None
) -> None:
    executable = _gunc_stub(tmp_path / "bin" / "gunc", report=report)
    runner = GuncRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.assess(tmp_path / "bins", tmp_path / "results")
    assert runner.provenance[0].notes


def test_gunc_resume_still_validates_existing_output(tmp_path: Path) -> None:
    output = tmp_path / "results"
    output.mkdir()
    (output / "GUNC.progenomes_2.1.maxCSS_level.tsv").write_text(VALID_REPORT, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = GuncRunner(executable=executable, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "bins", output)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_gunc_resume_rejects_output_file(tmp_path: Path) -> None:
    output = tmp_path / "results"
    output.write_text("not a directory", encoding="utf-8")
    runner = GuncRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="output directory"):
        runner.assess(tmp_path / "bins", output)
