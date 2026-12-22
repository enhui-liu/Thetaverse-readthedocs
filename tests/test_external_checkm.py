"""Executable-level output contracts for the legacy CheckM adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import CheckmRunner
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


def _checkm_stub(path: Path, *, table: str | None = None) -> Path:
    table_literal = repr(table) if table is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
table = Path(args[args.index('--file') + 1])
table.parent.mkdir(parents=True, exist_ok=True)
content = {table_literal}
if content is not None:
    table.write_text(content, encoding='utf-8')
""",
    )


VALID_TABLE = "Bin Id\tCompleteness\tContamination\nMAG-1\t95.0\t2.0\n"


def test_checkm_real_run_validates_table_and_provenance(tmp_path: Path) -> None:
    executable = _checkm_stub(tmp_path / "bin" / "checkm", table=VALID_TABLE)
    output = tmp_path / "results with spaces"
    runner = CheckmRunner(executable=executable, dry_run=False, resume=False)

    result = runner.assess(tmp_path / "bins", output)

    table = output / "checkm.tsv"
    assert result.ok and result.outputs == [table]
    assert runner.provenance[0].outputs == [str(table)]
    assert runner.provenance[0].notes is None
    assert read_mag_quality(table)["genome"].tolist() == ["MAG-1"]


@pytest.mark.parametrize(
    "table",
    [
        None,
        "Bin Id\tCompleteness\tContamination\n",
        "Bin Id\tCompleteness\tContamination\nMAG-1\t101\t2\n",
    ],
    ids=["missing", "no-rows", "out-of-range"],
)
def test_checkm_zero_exit_without_valid_table_is_not_success(
    tmp_path: Path, table: str | None
) -> None:
    executable = _checkm_stub(tmp_path / "bin" / "checkm", table=table)
    runner = CheckmRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|quality table"):
        runner.assess(tmp_path / "bins", tmp_path / "results")
    assert runner.provenance[0].notes


def test_checkm_resume_still_validates_existing_table(tmp_path: Path) -> None:
    output = tmp_path / "results"
    output.mkdir()
    (output / "checkm.tsv").write_text(VALID_TABLE, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = CheckmRunner(executable=executable, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "bins", output)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_checkm_resume_rejects_table_directory(tmp_path: Path) -> None:
    output = tmp_path / "results"
    (output / "checkm.tsv").mkdir(parents=True)
    runner = CheckmRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="quality table"):
        runner.assess(tmp_path / "bins", output)
