"""Executable-level output contracts for the skani adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import SkaniRunner
from thetaverse.mag import read_ani_table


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


def _skani_stub(path: Path, *, table: str | None = None) -> Path:
    table_literal = repr(table) if table is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
out = Path(args[args.index('-o') + 1])
out.parent.mkdir(parents=True, exist_ok=True)
table = {table_literal}
if table is not None:
    out.write_text(table, encoding='utf-8')
""",
    )


VALID_SKANI = (
    "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n"
    "reference.fa\tquery.fa\t99.39\t93.95\t93.37\n"
)


def test_skani_build_command_matches_official_shape(tmp_path: Path) -> None:
    runner = SkaniRunner(executable=tmp_path / "skani", dry_run=True)
    argv = runner.build_command(
        "/query genome.fa",
        "/reference genome.fa",
        "/results with spaces.tsv",
        threads=8,
        robust=True,
    )
    assert argv[0] == str(tmp_path / "skani")
    assert argv[1] == "dist"
    assert argv[argv.index("-q") + 1] == str(Path("/query genome.fa"))
    assert argv[argv.index("-r") + 1] == str(Path("/reference genome.fa"))
    assert argv[argv.index("-o") + 1] == str(Path("/results with spaces.tsv"))
    assert argv[argv.index("-t") + 1] == "8"
    assert "--robust" in argv


def test_read_ani_table_accepts_skani_header_case_and_aliases(tmp_path: Path) -> None:
    output = tmp_path / "skani.tsv"
    output.write_text(VALID_SKANI, encoding="utf-8")

    table = read_ani_table(output)

    assert table["query"].tolist() == ["query.fa"]
    assert table["reference"].tolist() == ["reference.fa"]
    assert table["ani"].iloc[0] == pytest.approx(99.39)


def test_skani_dry_run_is_planning_only(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "ani.tsv"
    runner = SkaniRunner(executable=tmp_path / "skani", dry_run=True, resume=False)

    result = runner.dist(tmp_path / "query.fa", tmp_path / "ref.fa", output)

    assert result.dry_run
    assert result.outputs == [output]
    assert not output.exists()
    assert not output.parent.exists()


def test_skani_real_run_validates_output_and_provenance(tmp_path: Path) -> None:
    executable = _skani_stub(tmp_path / "bin" / "skani", table=VALID_SKANI)
    output = tmp_path / "ani.tsv"
    runner = SkaniRunner(executable=executable, dry_run=False, resume=False)

    result = runner.dist(tmp_path / "query.fa", tmp_path / "ref.fa", output)

    assert result.ok and result.outputs == [output]
    assert runner.provenance[0].operation == "external.skani"
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "table",
    [
        None,
        "Ref_file\tQuery_file\tANI\n",
        "Ref_file\tQuery_file\tANI\nref\tquery\tnot-a-number\n",
        "Ref_file\tQuery_file\tANI\nref\tquery\t101\n",
    ],
    ids=["missing", "no-rows", "non-numeric", "out-of-range"],
)
def test_skani_zero_exit_without_usable_ani_is_not_success(
    tmp_path: Path, table: str | None
) -> None:
    executable = _skani_stub(tmp_path / "bin" / "skani", table=table)
    runner = SkaniRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.dist(tmp_path / "query.fa", tmp_path / "ref.fa", tmp_path / "ani.tsv")
    assert runner.provenance[0].notes


def test_skani_resume_still_validates_existing_table(tmp_path: Path) -> None:
    output = tmp_path / "ani.tsv"
    output.write_text(VALID_SKANI, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = SkaniRunner(executable=executable, dry_run=False, resume=True)

    result = runner.dist(tmp_path / "query.fa", tmp_path / "ref.fa", output)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_skani_resume_rejects_output_directory(tmp_path: Path) -> None:
    output = tmp_path / "ani.tsv"
    output.mkdir()
    runner = SkaniRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="did not create"):
        runner.dist(tmp_path / "query.fa", tmp_path / "ref.fa", output)
