"""Executable-level output contracts for the dRep adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import DrepRunner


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


def _drep_stub(path: Path, *, fasta: str | None = None) -> Path:
    fasta_literal = repr(fasta) if fasta is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('dereplicate') + 1]) / 'dereplicated_genomes'
out.mkdir(parents=True, exist_ok=True)
fasta = {fasta_literal}
if fasta is not None:
    (out / 'representative.fa').write_text(fasta, encoding='utf-8')
""",
    )


VALID_FASTA = ">contig-1\nACGTACGT\n"


def test_drep_build_command_matches_official_cli(tmp_path: Path) -> None:
    runner = DrepRunner(executable=tmp_path / "drep", dry_run=True)
    argv = runner.build_command(
        "/genomes list.txt",
        "/results with spaces",
        processors=8,
        completeness=80,
        contamination=10,
    )
    assert argv[0] == str(tmp_path / "drep")
    assert argv[1] == "dereplicate"
    assert argv[2] in {"/results with spaces", str(Path("/results with spaces"))}
    assert argv[argv.index("-g") + 1] == str(Path("/genomes list.txt"))
    assert argv[argv.index("-p") + 1] == "8"
    assert argv[argv.index("-comp") + 1] == "80"
    assert argv[argv.index("-con") + 1] == "10"


def test_drep_dry_run_is_planning_only(tmp_path: Path) -> None:
    output_dir = tmp_path / "nested" / "drep"
    runner = DrepRunner(executable=tmp_path / "drep", dry_run=True, resume=False)

    result = runner.dereplicate(tmp_path / "genomes.txt", output_dir)

    assert result.dry_run
    assert result.outputs == [output_dir / "dereplicated_genomes"]
    assert not output_dir.exists()


def test_drep_real_run_validates_fasta_output_and_provenance(tmp_path: Path) -> None:
    executable = _drep_stub(tmp_path / "bin" / "drep", fasta=VALID_FASTA)
    output_dir = tmp_path / "results with spaces"
    runner = DrepRunner(executable=executable, dry_run=False, resume=False)

    result = runner.dereplicate(tmp_path / "genomes.txt", output_dir)

    result_path = output_dir / "dereplicated_genomes"
    assert result.ok and result.outputs == [result_path]
    assert runner.provenance[0].outputs == [str(result_path)]
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "fasta",
    [None, "", ">contig-1\nnot-nucleotide\n"],
    ids=["missing", "empty-directory", "malformed-fasta"],
)
def test_drep_zero_exit_without_valid_representative_genomes_is_not_success(
    tmp_path: Path, fasta: str | None
) -> None:
    executable = _drep_stub(tmp_path / "bin" / "drep", fasta=fasta)
    runner = DrepRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.dereplicate(tmp_path / "genomes.txt", tmp_path / "results")
    assert runner.provenance[0].notes


def test_drep_resume_still_validates_existing_directory(tmp_path: Path) -> None:
    output = tmp_path / "results" / "dereplicated_genomes"
    output.mkdir(parents=True)
    (output / "representative.fa").write_text(VALID_FASTA, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = DrepRunner(executable=executable, dry_run=False, resume=True)

    result = runner.dereplicate(tmp_path / "genomes.txt", tmp_path / "results")

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_drep_resume_rejects_output_file(tmp_path: Path) -> None:
    output = tmp_path / "results" / "dereplicated_genomes"
    output.parent.mkdir(parents=True)
    output.write_text("not a directory", encoding="utf-8")
    runner = DrepRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="output directory"):
        runner.dereplicate(tmp_path / "genomes.txt", tmp_path / "results")
