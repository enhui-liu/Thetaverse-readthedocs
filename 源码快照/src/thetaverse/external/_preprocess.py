"""Read QC and rRNA depletion runners (Anammox metaG / metaT front-end).

``FastpRunner``
    Illumina PE/SE quality filtering and adapter trimming.
``SortmernaRunner``
    rRNA depletion (SortMeRNA) for metatranscriptomes.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner

__all__ = ["FastpRunner", "SortmernaRunner", "PREPROCESS_RUNNERS"]


class FastpRunner(ToolRunner):
    """fastp quality control for Illumina reads."""

    exe_name = "fastp"
    exe_env_var = "FASTP_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        reads_1: str | os.PathLike[str] = "R1.fq.gz",
        output_1: str | os.PathLike[str] = "R1.clean.fq.gz",
        *,
        reads_2: str | os.PathLike[str] | None = None,
        output_2: str | os.PathLike[str] | None = None,
        html: str | os.PathLike[str] | None = None,
        json: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``fastp -i R1 -o clean1 [-I R2 -O clean2]``."""
        if (reads_2 is None) != (output_2 is None):
            raise ValueError("reads_2 and output_2 must be supplied together")
        threads = settings.n_jobs if threads is None else threads
        if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
            raise ValueError("threads must be a positive integer")
        reserved = {
            "-i",
            "--in1",
            "-I",
            "--in2",
            "-o",
            "--out1",
            "-O",
            "--out2",
            "-h",
            "--html",
            "-j",
            "--json",
            "-w",
            "--thread",
        }
        if reserved.intersection(extra):
            raise ValueError("use named parameters for fastp inputs, outputs, reports and threads")
        flags: dict[str, Any] = {
            "-i": Path(reads_1),
            "-o": Path(output_1),
            "-w": threads,
            **extra,
        }
        if reads_2 is not None:
            flags["-I"] = Path(reads_2)
            assert output_2 is not None
            flags["-O"] = Path(output_2)
        if html is not None:
            flags["-h"] = Path(html)
        if json is not None:
            flags["-j"] = Path(json)
        return [self.require_executable(), *self.build_args(flags=flags)]

    def filter(
        self,
        reads_1: str | os.PathLike[str],
        output_1: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run fastp with both mates and HTML/JSON reports tracked for resume.

        Reports default to fastp's ``fastp.html`` and ``fastp.json`` in the
        current directory. Supply explicit ``html`` and ``json`` paths when
        processing multiple samples. Use ``manifest_dir`` for content-verified
        resume. Empty cleaned-read files are valid when all reads are filtered.
        """
        argv = self.build_command(reads_1, output_1, **kwargs)
        inputs = [reads_1]
        if kwargs.get("reads_2") is not None:
            inputs.append(kwargs["reads_2"])
        outs = [output_1]
        if kwargs.get("output_2") is not None:
            outs.append(kwargs["output_2"])
        reports = [kwargs.get("html") or "fastp.html", kwargs.get("json") or "fastp.json"]
        outs.extend(reports)
        input_paths = {Path(p).resolve() for p in inputs}
        output_paths = [Path(p).resolve() for p in outs]
        if len(set(output_paths)) != len(output_paths) or input_paths.intersection(output_paths):
            raise ValueError("fastp inputs, cleaned reads and reports must use distinct paths")
        result = self.run(
            argv,
            inputs=inputs,
            outputs=outs,
            log_name=f"fastp_{Path(reads_1).stem}",
        )
        if not result.dry_run:
            invalid = [p for p in result.outputs if not p.is_file()]
            invalid.extend(p for p in result.outputs[-2:] if p.is_file() and p.stat().st_size == 0)
            if invalid:
                if result.manifest_path is not None:
                    result.manifest_path.unlink(missing_ok=True)
                raise ValidationError(f"fastp produced missing outputs or empty reports: {invalid}")
        return result


class SortmernaRunner(ToolRunner):
    """SortMeRNA rRNA filtering for metatranscriptomes."""

    exe_name = "sortmerna"
    exe_env_var = "SORTMERNA_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        reads: str | os.PathLike[str] | list[str | os.PathLike[str]] = "R1.fq.gz",
        workdir: str | os.PathLike[str] = "sortmerna_work",
        *,
        reads_2: str | os.PathLike[str] | None = None,
        ref: str | os.PathLike[str] | list[str | os.PathLike[str]] | None = None,
        aligned: str | os.PathLike[str] | None = None,
        other: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for SortMeRNA (paired or single-end).

        ``other`` is the non-rRNA (kept) output prefix preferred for RNA-seq
        quantification after depletion.
        """
        r1_list = reads if isinstance(reads, (list, tuple)) else [reads]
        flags: dict[str, Any] = {
            "--reads": [Path(p) for p in r1_list],
            "--workdir": Path(workdir),
            "--threads": threads if threads is not None else settings.n_jobs,
            **extra,
        }
        if reads_2 is not None:
            # SortMeRNA v4 takes multiple --reads; PE is two --reads flags
            flags["--reads"] = [Path(r1_list[0]), Path(reads_2)]
        if ref is not None:
            refs = ref if isinstance(ref, (list, tuple)) else [ref]
            flags["--ref"] = [Path(p) for p in refs]
        if aligned is not None:
            flags["--aligned"] = Path(aligned)
        if other is not None:
            flags["--other"] = Path(other)
        return [self.require_executable(), *self.build_args(flags=flags)]

    def filter_rrna(
        self,
        reads: str | os.PathLike[str],
        workdir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run SortMeRNA, declaring ``other`` (non-rRNA) when provided."""
        argv = self.build_command(reads, workdir, **kwargs)
        outs: list[str | os.PathLike[str]] = [workdir]
        if kwargs.get("other") is not None:
            outs.append(kwargs["other"])
        return self.run(
            argv,
            inputs=[reads],
            outputs=outs,
            log_name=f"sortmerna_{Path(str(reads)).stem}",
        )


PREPROCESS_RUNNERS: dict[str, type[ToolRunner]] = {
    "fastp": FastpRunner,
    "sortmerna": SortmernaRunner,
}
