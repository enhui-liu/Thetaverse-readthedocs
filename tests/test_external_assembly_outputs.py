"""Executable-level output contracts for assembly and MetaBAT2 adapters."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import MegahitRunner, MetabatRunner, SpadesRunner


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


def _assembly_stub(path: Path, *, output: str, valid: bool = True) -> Path:
    output_literal = repr(output) if valid else "None"
    if path.name.startswith("megahit"):
        body = f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('--out-dir') + 1])
out.mkdir(parents=True, exist_ok=True)
content = {output_literal}
if content is not None:
    (out / 'final.contigs.fa').write_text(content, encoding='utf-8')
"""
    elif path.name.startswith("spades"):
        body = f"""from pathlib import Path
import sys
out = Path(sys.argv[sys.argv.index('-o') + 1])
out.mkdir(parents=True, exist_ok=True)
content = {output_literal}
if content is not None:
    (out / 'contigs.fasta').write_text(content, encoding='utf-8')
"""
    else:
        body = f"""from pathlib import Path
import sys
prefix = Path(sys.argv[sys.argv.index('--outFile') + 1])
prefix.parent.mkdir(parents=True, exist_ok=True)
content = {output_literal}
if content is not None:
    Path(str(prefix) + '.1.fa').write_text(content, encoding='utf-8')
"""
    return _make_executable(path, body)


VALID_FASTA = ">contig-1\nACGTACGT\n"


@pytest.mark.parametrize(
    ("runner_cls", "name", "method", "output_name"),
    [
        (MegahitRunner, "megahit", "assemble", "final.contigs.fa"),
        (SpadesRunner, "spades", "assemble", "contigs.fasta"),
    ],
)
def test_assemblers_validate_real_fasta_output(
    tmp_path: Path, runner_cls: type, name: str, method: str, output_name: str
) -> None:
    executable = _assembly_stub(tmp_path / "bin" / name, output=VALID_FASTA)
    output_dir = tmp_path / "results"
    runner = runner_cls(executable=executable, dry_run=False, resume=False)

    result = getattr(runner, method)(tmp_path / "reads.fq.gz", output_dir)

    output = output_dir / output_name
    assert result.ok and result.outputs == [output]
    assert runner.provenance[0].outputs == [str(output)]


def test_metabat_validates_real_fasta_output(tmp_path: Path) -> None:
    executable = _assembly_stub(tmp_path / "bin" / "metabat2", output=VALID_FASTA)
    prefix = tmp_path / "bins" / "bin"
    runner = MetabatRunner(executable=executable, dry_run=False, resume=False)

    result = runner.bin_contigs(tmp_path / "contigs.fa", prefix)

    output = Path(f"{prefix}.1.fa")
    assert result.ok and result.outputs == [output]


@pytest.mark.parametrize("runner_cls", [MegahitRunner, SpadesRunner, MetabatRunner])
def test_assembly_zero_exit_without_fasta_is_not_success(tmp_path: Path, runner_cls: type) -> None:
    name = {MegahitRunner: "megahit", SpadesRunner: "spades", MetabatRunner: "metabat2"}[runner_cls]
    executable = _assembly_stub(tmp_path / "bin" / name, output=VALID_FASTA, valid=False)
    runner = runner_cls(executable=executable, dry_run=False, resume=False)

    if runner_cls is MetabatRunner:

        def call() -> object:
            return runner.bin_contigs(tmp_path / "contigs.fa", tmp_path / "bins" / "bin")

    else:

        def call() -> object:
            return runner.assemble(tmp_path / "reads.fq.gz", tmp_path / "results")

    with pytest.raises(ValidationError, match=r"invalid FASTA|declared FASTA"):
        call()
    assert runner.provenance[0].notes


def test_assembly_resume_still_validates_existing_fasta(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    (output_dir / "final.contigs.fa").write_text(VALID_FASTA, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = MegahitRunner(executable=executable, dry_run=False, resume=True)

    result = runner.assemble(tmp_path / "reads.fq.gz", output_dir)

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"
