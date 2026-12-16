"""Executable-level output contracts for the CoverM adapter."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import CovermRunner
from thetaverse.mag import read_coverm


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


def _coverm_stub(path: Path, *, table: str | None = None) -> Path:
    table_literal = repr(table) if table is not None else "None"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
flag = '--output-file' if '--output-file' in args else '-o'
out = Path(args[args.index(flag) + 1])
out.parent.mkdir(parents=True, exist_ok=True)
table = {table_literal}
if table is not None:
    out.write_text(table, encoding='utf-8')
""",
    )


VALID_COVERAGE = "Contig\tS1 Relative Abundance (%)\ncontig-1\t2.5\n"
VALID_GENOME = "Genome\tS1 Relative Abundance (%)\nMAG-1\t2.5\n"


def test_coverm_build_commands_preserve_paths_and_modes(tmp_path: Path) -> None:
    runner = CovermRunner(executable=tmp_path / "coverm", dry_run=True)
    argv = runner.build_command(
        "/contigs with spaces.fa",
        "/results with spaces.tsv",
        methods="relative_abundance",
        bam_files=["/reads one.bam"],
        threads=4,
    )
    assert argv[0] == str(tmp_path / "coverm")
    assert argv[1] == "contig"
    assert argv[argv.index("--reference") + 1] == str(Path("/contigs with spaces.fa"))
    assert argv[argv.index("--output-file") + 1] == str(Path("/results with spaces.tsv"))
    assert argv[argv.index("--bam-files") + 1] == str(Path("/reads one.bam"))
    assert argv[argv.index("--threads") + 1] == "4"

    genome = runner.build_genome_command(
        "/R1 reads.fq.gz",
        "/abundance results.tsv",
        genome_fasta_directory="/MAGs with spaces",
        methods=("relative_abundance", "tpm"),
    )
    assert genome[1] == "genome"
    assert genome[genome.index("-1") + 1] == str(Path("/R1 reads.fq.gz"))
    assert genome[genome.index("--genome-fasta-directory") + 1] == str(Path("/MAGs with spaces"))
    assert genome.count("-m") == 2


def test_coverm_dry_run_is_planning_only(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "coverage.tsv"
    runner = CovermRunner(executable=tmp_path / "coverm", dry_run=True, resume=False)

    result = runner.coverage(tmp_path / "contigs.fa", output)

    assert result.dry_run
    assert result.outputs == [output]
    assert not output.exists()
    assert not output.parent.exists()


def test_coverm_coverage_validates_real_output_and_provenance(tmp_path: Path) -> None:
    executable = _coverm_stub(tmp_path / "bin" / "coverm", table=VALID_COVERAGE)
    output = tmp_path / "coverage.tsv"
    runner = CovermRunner(executable=executable, dry_run=False, resume=False)

    result = runner.coverage(tmp_path / "contigs.fa", output)

    assert result.ok and result.outputs == [output]
    assert runner.provenance[0].notes is None
    assert runner.provenance[0].outputs == [str(output)]
    assert read_coverm(output, method="relative_abundance").X.loc["S1", "contig-1"] == 2.5


def test_coverm_genome_abundance_validates_real_output(tmp_path: Path) -> None:
    executable = _coverm_stub(tmp_path / "bin" / "coverm", table=VALID_GENOME)
    output = tmp_path / "genome.tsv"
    runner = CovermRunner(executable=executable, dry_run=False, resume=False)

    result = runner.genome_abundance(
        tmp_path / "reads.fq.gz",
        output,
        methods=("relative_abundance", "tpm"),
    )

    assert result.ok and result.outputs == [output]
    assert read_coverm(output, method="relative_abundance").X.loc["S1", "MAG-1"] == 2.5


@pytest.mark.parametrize(
    "table",
    [
        None,
        "Genome\tS1 Relative Abundance (%)\n",
        "Genome\tS1 Relative Abundance (%)\nMAG-1\tnot-a-number\n",
    ],
    ids=["missing", "no-rows", "non-numeric"],
)
def test_coverm_zero_exit_without_usable_table_is_not_success(
    tmp_path: Path, table: str | None
) -> None:
    executable = _coverm_stub(tmp_path / "bin" / "coverm", table=table)
    runner = CovermRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid output|declared output"):
        runner.genome_abundance(tmp_path / "reads.fq.gz", tmp_path / "genome.tsv")
    assert runner.provenance[0].notes


def test_coverm_resume_still_validates_existing_table(tmp_path: Path) -> None:
    output = tmp_path / "coverage.tsv"
    output.write_text(VALID_COVERAGE, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = CovermRunner(executable=executable, dry_run=False, resume=True)

    result = runner.coverage(tmp_path / "contigs.fa", output)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


def test_coverm_resume_rejects_output_directory(tmp_path: Path) -> None:
    output = tmp_path / "coverage.tsv"
    output.mkdir()
    runner = CovermRunner(
        executable=_make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)"),
        dry_run=False,
        resume=True,
    )

    with pytest.raises(ValidationError, match="did not create"):
        runner.coverage(tmp_path / "contigs.fa", output)
