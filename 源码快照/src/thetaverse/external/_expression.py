"""Runners for expression quantification and phylogeny (metagenome / MAG studies).

Used by community case studies such as Anammox reactor multi-omics:
gene-level quantification (salmon) and tree inference from GTDB-Tk MSAs (iqtree).
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner

__all__ = ["SalmonRunner", "IqtreeRunner", "EXPRESSION_RUNNERS"]


def _validate_salmon_index(runner: ToolRunner, index_dir: Path) -> None:
    """Require a non-empty Salmon index directory after a real run."""
    if not index_dir.is_dir():
        runner.provenance[-1].notes = (
            "resume found non-directory Salmon index"
            if runner.provenance[-1].notes == "skipped (resume)"
            else "completed without declared Salmon index"
        )
        raise ValidationError(
            f"salmon completed successfully but did not create the declared index directory "
            f"{index_dir}"
        )
    if not any(path.is_file() for path in index_dir.rglob("*")):
        runner.provenance[-1].notes = "Salmon index output is empty"
        raise ValidationError(f"salmon wrote an empty index directory {index_dir}")


def _validate_salmon_quant(runner: ToolRunner, output: Path) -> None:
    """Validate Salmon's official ``quant.sf`` table."""
    if not output.is_file():
        runner.provenance[-1].notes = (
            "resume found non-file Salmon quantification"
            if runner.provenance[-1].notes == "skipped (resume)"
            else "completed without declared Salmon quantification"
        )
        raise ValidationError(
            f"salmon completed successfully but did not create the declared quantification "
            f"file {output}"
        )
    try:
        table = pd.read_csv(output, sep="\t")
        required = {"Name", "Length", "EffectiveLength", "TPM", "NumReads"}
        missing = sorted(required - set(table.columns))
        if missing:
            raise ValueError(f"missing required quant.sf column(s): {missing}")
        if table.empty:
            raise ValueError("quant.sf contains no records")
        names = table["Name"].astype(str).str.strip()
        if names.eq("").any() or names.duplicated().any():
            raise ValueError("quant.sf contains empty or duplicate target names")
        for column in ("Length", "EffectiveLength", "TPM", "NumReads"):
            values = pd.to_numeric(table[column], errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError(f"quant.sf column {column!r} must be finite and non-negative")
    except Exception as exc:
        runner.provenance[-1].notes = "Salmon quantification failed ThetaVerse validation"
        raise ValidationError(f"salmon wrote an invalid quant.sf file {output}: {exc}") from exc


def _validate_iqtree_treefile(runner: ToolRunner, output: Path) -> None:
    """Validate the basic Newick contract of an IQ-TREE ``.treefile``."""
    if not output.is_file():
        runner.provenance[-1].notes = (
            "resume found non-file IQ-TREE treefile"
            if runner.provenance[-1].notes == "skipped (resume)"
            else "completed without declared IQ-TREE treefile"
        )
        raise ValidationError(
            f"iqtree completed successfully but did not create the declared treefile {output}"
        )
    try:
        text = output.read_text(encoding="utf-8").strip()
        if not text:
            raise ValueError("treefile is empty")
        depth = 0
        for character in text:
            if character == "(":
                depth += 1
            elif character == ")":
                depth -= 1
                if depth < 0:
                    raise ValueError("closing parenthesis precedes an opening parenthesis")
        if depth != 0:
            raise ValueError("unbalanced parentheses")
        if not text.endswith(";"):
            raise ValueError("Newick output must end with ';'")
        labels = []
        for segment in re.split(r"[(),;]", text):
            label = segment.strip().split(":", 1)[0].strip()
            if label:
                labels.append(label)
        if text.count(",") < 1 or len(labels) < 2:
            raise ValueError("Newick output must contain at least two labelled tips")
    except Exception as exc:
        runner.provenance[-1].notes = "IQ-TREE treefile failed ThetaVerse validation"
        raise ValidationError(f"iqtree wrote an invalid Newick treefile {output}: {exc}") from exc


class SalmonRunner(ToolRunner):
    """salmon transcript / gene quantification (index + quant)."""

    exe_name = "salmon"
    exe_env_var = "SALMON_EXE"
    version_args = ("--version",)

    def build_index_command(
        self,
        transcripts: str | os.PathLike[str] = "genes.fna",
        index_dir: str | os.PathLike[str] = "salmon_index",
        *,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``salmon index -t TRANSCRIPTS -i INDEX``."""
        return [
            self.require_executable(),
            "index",
            *self.build_args(
                flags={
                    "-t": Path(transcripts),
                    "-i": Path(index_dir),
                    "-p": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def build_command(
        self,
        index_dir: str | os.PathLike[str] = "salmon_index",
        output_dir: str | os.PathLike[str] = "salmon_quant",
        *,
        reads_1: str | os.PathLike[str] | list[str | os.PathLike[str]] = "R1.fq.gz",
        reads_2: str | os.PathLike[str] | list[str | os.PathLike[str]] | None = None,
        libtype: str = "A",
        threads: int | None = None,
        validate_mappings: bool = True,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``salmon quant`` (default command for the registry)."""
        r1 = reads_1 if isinstance(reads_1, (list, tuple)) else [reads_1]
        flags: dict[str, Any] = {
            "-i": Path(index_dir),
            "-l": libtype,
            "-1": [Path(p) for p in r1],
            "-o": Path(output_dir),
            "-p": threads if threads is not None else settings.n_jobs,
            "--validateMappings": validate_mappings,
            **extra,
        }
        if reads_2 is not None:
            r2 = reads_2 if isinstance(reads_2, (list, tuple)) else [reads_2]
            flags["-2"] = [Path(p) for p in r2]
        return [self.require_executable(), "quant", *self.build_args(flags=flags)]

    def index(
        self,
        transcripts: str | os.PathLike[str],
        index_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_index_command(transcripts, index_dir, **kwargs)
        result = self.run(
            argv,
            inputs=[transcripts],
            outputs=[Path(index_dir)],
            log_name=f"salmon_index_{Path(transcripts).stem}",
        )
        if result.dry_run:
            return result
        _validate_salmon_index(self, Path(index_dir))
        result.outputs = [Path(index_dir)]
        self.provenance[-1].outputs = [str(Path(index_dir))]
        return result

    def quant(
        self,
        index_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(index_dir, output_dir, **kwargs)
        result = self.run(
            argv,
            inputs=[index_dir],
            outputs=[Path(output_dir) / "quant.sf"],
            log_name="salmon_quant",
        )
        if result.dry_run:
            return result
        output = Path(output_dir) / "quant.sf"
        _validate_salmon_quant(self, output)
        result.outputs = [output]
        self.provenance[-1].outputs = [str(output)]
        return result


class IqtreeRunner(ToolRunner):
    """IQ-TREE maximum-likelihood phylogeny (e.g. on GTDB-Tk user MSA)."""

    exe_name = "iqtree2"
    exe_aliases = ("iqtree", "iqtree2")
    exe_env_var = "IQTREE_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        alignment: str | os.PathLike[str] = "gtdbtk.bac120.user_msa.fasta",
        *,
        model: str = "MFP",
        bootstrap: int | None = 1000,
        threads: int | str | None = "AUTO",
        prefix: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``iqtree2 -s ALN -m MODEL -B N -T THREADS``."""
        n_threads: Any = threads if threads is not None else settings.n_jobs
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-s": Path(alignment),
                    "-m": model,
                    "-B": bootstrap,
                    "-T": n_threads,
                    "--prefix": Path(prefix) if prefix is not None else None,
                    **extra,
                }
            ),
        ]

    def infer(
        self,
        alignment: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(alignment, **kwargs)
        prefix = kwargs.get("prefix")
        out = Path(f"{prefix}.treefile") if prefix else Path(f"{alignment}.treefile")
        result = self.run(
            argv,
            inputs=[alignment],
            outputs=[out],
            log_name="iqtree",
        )
        if result.dry_run:
            return result
        _validate_iqtree_treefile(self, out)
        result.outputs = [out]
        self.provenance[-1].outputs = [str(out)]
        return result


EXPRESSION_RUNNERS: dict[str, type[ToolRunner]] = {
    "salmon": SalmonRunner,
    "iqtree": IqtreeRunner,
}
