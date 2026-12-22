"""Executable-level output contracts for the GTDB-Tk adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import GtdbtkRunner
from thetaverse.taxonomy import read_gtdbtk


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


def _gtdbtk_stub(path: Path, *, summary: str | None = None) -> Path:
    summary_literal = repr(summary) if summary is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('--out_dir') + 1])
out.mkdir(parents=True, exist_ok=True)
summary = {summary_literal}
if summary is not None:
    (out / 'gtdbtk.bac120.summary.tsv').write_text(summary, encoding='utf-8')
""",
    )


VALID_SUMMARY = (
    "user_genome\tclassification\tclassification_method\n"
    "MAG-1.fa\td__Bacteria;p__Firmicutes;c__Bacilli\tmarker\n"
)


def test_gtdbtk_dry_run_is_planning_only(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "gtdbtk"
    runner = GtdbtkRunner(executable=tmp_path / "gtdbtk", dry_run=True, resume=False)

    result = runner.classify(tmp_path / "genomes", output)

    assert result.dry_run
    assert result.outputs == [output]
    assert not output.exists()


def test_gtdbtk_real_run_validates_summary_and_provenance(tmp_path: Path) -> None:
    executable = _gtdbtk_stub(tmp_path / "bin" / "gtdbtk", summary=VALID_SUMMARY)
    output = tmp_path / "results with spaces"
    runner = GtdbtkRunner(executable=executable, dry_run=False, resume=False)

    result = runner.classify(tmp_path / "genomes", output)

    assert result.ok and result.outputs == [output]
    assert runner.provenance[0].outputs == [str(output)]
    assert runner.provenance[0].notes is None
    assert read_gtdbtk(output).n_obs == 1


@pytest.mark.parametrize(
    "summary",
    [None, "user_genome\tclassification\n", "user_genome\tother\nMAG-1.fa\tbad\n"],
    ids=["missing", "no-rows", "missing-classification"],
)
def test_gtdbtk_zero_exit_without_usable_summary_is_not_success(
    tmp_path: Path, summary: str | None
) -> None:
    executable = _gtdbtk_stub(tmp_path / "bin" / "gtdbtk", summary=summary)
    runner = GtdbtkRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.classify(tmp_path / "genomes", tmp_path / "results")
    assert runner.provenance[0].notes


def test_gtdbtk_resume_still_validates_existing_summary(tmp_path: Path) -> None:
    output = tmp_path / "results"
    output.mkdir()
    (output / "gtdbtk.bac120.summary.tsv").write_text(VALID_SUMMARY, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = GtdbtkRunner(executable=executable, dry_run=False, resume=True)

    result = runner.classify(tmp_path / "genomes", output)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_gtdbtk_resume_rejects_output_file(tmp_path: Path) -> None:
    output = tmp_path / "results"
    output.write_text("not a directory", encoding="utf-8")
    runner = GtdbtkRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="output directory"):
        runner.classify(tmp_path / "genomes", output)
