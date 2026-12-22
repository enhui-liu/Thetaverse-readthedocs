"""Executable-level output contracts for Salmon and IQ-TREE adapters."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core import ValidationError
from thetaverse.external import IqtreeRunner, SalmonRunner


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


VALID_QUANT = (
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
    "geneA\t1000\t900.0\t12.5\t20.0\n"
    "geneB\t500\t400.0\t0.0\t0.0\n"
)


def _salmon_stub(path: Path, *, quant: str | None = VALID_QUANT, index: bool = True) -> Path:
    quant_literal = repr(quant)
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
if args[1] == 'index':
    target = Path(args[args.index('-i') + 1])
    target.mkdir(parents=True, exist_ok=True)
    if {index!r}:
        (target / 'versionInfo.json').write_text('{{}}')
elif args[1] == 'quant':
    target = Path(args[args.index('-o') + 1])
    target.mkdir(parents=True, exist_ok=True)
    quant = {quant_literal}
    if quant is not None:
        (target / 'quant.sf').write_text(quant)
""",
    )


def test_salmon_dry_runs_are_planning_only(tmp_path: Path) -> None:
    runner = SalmonRunner(executable=tmp_path / "salmon", dry_run=True, resume=False)

    index_result = runner.index(tmp_path / "genes.fna", tmp_path / "index")
    quant_result = runner.quant(tmp_path / "index", tmp_path / "quant")

    assert index_result.dry_run and quant_result.dry_run
    assert index_result.outputs == [tmp_path / "index"]
    assert quant_result.outputs == [tmp_path / "quant" / "quant.sf"]
    assert not (tmp_path / "index").exists()
    assert not (tmp_path / "quant").exists()


def test_salmon_real_index_and_quant_validate_official_outputs(tmp_path: Path) -> None:
    executable = _salmon_stub(tmp_path / "bin" / "salmon")
    runner = SalmonRunner(executable=executable, dry_run=False, resume=False)

    index = runner.index(tmp_path / "genes.fna", tmp_path / "index")
    quant = runner.quant(tmp_path / "index", tmp_path / "quant")

    assert index.ok and (tmp_path / "index" / "versionInfo.json").is_file()
    assert quant.ok and (tmp_path / "quant" / "quant.sf").is_file()
    assert runner.provenance[0].notes is None
    assert runner.provenance[1].outputs == [str(tmp_path / "quant" / "quant.sf")]


@pytest.mark.parametrize(
    "quant",
    [None, "Name\tLength\tEffectiveLength\tTPM\tNumReads\n", "Name\tLength\nA\tbad\n"],
    ids=["missing", "empty", "malformed"],
)
def test_salmon_rejects_unusable_quantification(tmp_path: Path, quant: str | None) -> None:
    executable = _salmon_stub(tmp_path / "bin" / "salmon", quant=quant)
    runner = SalmonRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid quant\.sf|declared quantification"):
        runner.quant(tmp_path / "index", tmp_path / "quant")
    assert runner.provenance[0].notes


def test_salmon_rejects_an_empty_index(tmp_path: Path) -> None:
    executable = _salmon_stub(tmp_path / "bin" / "salmon", index=False)
    runner = SalmonRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match="empty index directory"):
        runner.index(tmp_path / "genes.fna", tmp_path / "index")


def test_salmon_resume_still_validates_existing_quant(tmp_path: Path) -> None:
    output = tmp_path / "quant" / "quant.sf"
    output.parent.mkdir(parents=True)
    output.write_text(VALID_QUANT, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = SalmonRunner(executable=executable, dry_run=False, resume=True)

    result = runner.quant(tmp_path / "index", tmp_path / "quant")

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"


VALID_TREE = "(genomeA:0.1,genomeB:0.2);\n"


def _iqtree_stub(path: Path, *, tree: str | None = VALID_TREE) -> Path:
    tree_literal = repr(tree)
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
args = sys.argv
if '--prefix' in args:
    output = Path(args[args.index('--prefix') + 1] + '.treefile')
else:
    output = Path(args[args.index('-s') + 1] + '.treefile')
output.parent.mkdir(parents=True, exist_ok=True)
tree = {tree_literal}
if tree is not None:
    output.write_text(tree)
""",
    )


def test_iqtree_dry_run_is_planning_only(tmp_path: Path) -> None:
    runner = IqtreeRunner(executable=tmp_path / "iqtree", dry_run=True, resume=False)

    result = runner.infer(tmp_path / "alignment.fasta")

    assert result.dry_run
    assert result.outputs == [tmp_path / "alignment.fasta.treefile"]
    assert not result.outputs[0].exists()


def test_iqtree_real_run_validates_newick_treefile(tmp_path: Path) -> None:
    executable = _iqtree_stub(tmp_path / "bin" / "iqtree")
    runner = IqtreeRunner(executable=executable, dry_run=False, resume=False)

    result = runner.infer(tmp_path / "alignment.fasta", prefix=tmp_path / "tree")

    output = tmp_path / "tree.treefile"
    assert result.ok and output.is_file()
    assert runner.provenance[0].outputs == [str(output)]
    assert runner.provenance[0].notes is None


@pytest.mark.parametrize(
    "tree",
    [None, "(genomeA:0.1,genomeB:0.2)", "(genomeA:0.1,);"],
    ids=["missing", "no-terminator", "unlabelled-tip"],
)
def test_iqtree_rejects_unusable_treefile(tmp_path: Path, tree: str | None) -> None:
    executable = _iqtree_stub(tmp_path / "bin" / "iqtree", tree=tree)
    runner = IqtreeRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match=r"invalid Newick treefile|declared treefile"):
        runner.infer(tmp_path / "alignment.fasta", prefix=tmp_path / "tree")
    assert runner.provenance[0].notes


def test_iqtree_resume_still_validates_existing_treefile(tmp_path: Path) -> None:
    output = tmp_path / "tree.treefile"
    output.write_text(VALID_TREE, encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = IqtreeRunner(executable=executable, dry_run=False, resume=True)

    result = runner.infer(tmp_path / "alignment.fasta", prefix=tmp_path / "tree")

    assert result.skipped
    assert runner.provenance[0].notes == "skipped (resume)"
