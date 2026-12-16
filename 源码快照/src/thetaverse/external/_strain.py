"""External runners for strain-level profiling tools.

Short-read strain profiling via inStrain, StrainScan and MetaPhlAn. Runners
construct argv and support dry-run without the binaries installed.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ._runner import CommandResult, ToolRunner

__all__ = [
    "InStrainRunner",
    "StrainScanRunner",
    "MetaPhlAnRunner",
    "STRAIN_RUNNERS",
]


class InStrainRunner(ToolRunner):
    """inStrain strain profiling and comparison (MrOlm et al.)."""

    exe_name = "inStrain"
    exe_aliases = ("instrain",)
    exe_env_var = "INSTRAIN_EXE"
    version_args = ("--version",)

    def build_profile_command(
        self,
        bam: str | os.PathLike[str],
        fasta: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        processes: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``inStrain profile BAM FASTA -o OUTPUT``."""
        return [
            self.require_executable(),
            "profile",
            str(bam),
            str(fasta),
            *self.build_args(
                flags={
                    "-o": Path(output),
                    "-p": processes if processes is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def build_compare_command(
        self,
        inputs: list[str | os.PathLike[str]],
        output: str | os.PathLike[str],
        *,
        processes: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``inStrain compare -i PROFILES -o OUTPUT``."""
        argv = [
            self.require_executable(),
            "compare",
            "-i",
            *[str(p) for p in inputs],
            *self.build_args(
                flags={
                    "-o": Path(output),
                    "-p": processes if processes is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]
        return argv

    # Generic build_command used by dry-run tests: profile mode
    def build_command(
        self,
        bam: str | os.PathLike[str] = "reads.bam",
        fasta: str | os.PathLike[str] = "ref.fa",
        output: str | os.PathLike[str] = "instrain_out",
        **kwargs: Any,
    ) -> list[str]:
        return self.build_profile_command(bam, fasta, output, **kwargs)

    def profile(
        self,
        bam: str | os.PathLike[str],
        fasta: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_profile_command(bam, fasta, output, **kwargs)
        return self.run(
            argv,
            inputs=[bam, fasta],
            outputs=[Path(output)],
            log_name="instrain_profile",
        )

    def compare(
        self,
        inputs: list[str | os.PathLike[str]],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_compare_command(inputs, output, **kwargs)
        return self.run(
            argv,
            inputs=list(inputs),
            outputs=[Path(output)],
            log_name="instrain_compare",
        )


class StrainScanRunner(ToolRunner):
    """StrainScan reference-based strain identification."""

    exe_name = "StrainScan"
    exe_aliases = ("strainscan", "StrainScan.py")
    exe_env_var = "STRAINSCAN_EXE"
    version_args = ("-h",)

    def build_command(
        self,
        reads: str | os.PathLike[str] = "reads.fq",
        db: str | os.PathLike[str] = "strainscan_db",
        output: str | os.PathLike[str] = "strainscan_out",
        *,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return a typical StrainScan search argv (dry-run friendly)."""
        return [
            self.require_executable(),
            "-i",
            str(reads),
            "-d",
            str(db),
            "-o",
            str(output),
            *self.build_args(
                flags={
                    "-t": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def search(
        self,
        reads: str | os.PathLike[str],
        db: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(reads, db, output, **kwargs)
        return self.run(
            argv,
            inputs=[reads],
            outputs=[Path(output)],
            log_name="strainscan",
        )


class MetaPhlAnRunner(ToolRunner):
    """MetaPhlAn taxonomic / SGB-level profiling."""

    exe_name = "metaphlan"
    exe_aliases = ("metaphlan4", "metaphlan3")
    exe_env_var = "METAPHLAN_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        input_file: str | os.PathLike[str] = "reads.fq",
        output: str | os.PathLike[str] = "profile.tsv",
        *,
        input_type: str = "fastq",
        nproc: int | None = None,
        bowtie2out: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for MetaPhlAn profiling."""
        return [
            self.require_executable(),
            str(input_file),
            *self.build_args(
                flags={
                    "--input_type": input_type,
                    "-o": Path(output),
                    "--nproc": nproc if nproc is not None else settings.n_jobs,
                    "--bowtie2out": Path(bowtie2out) if bowtie2out else None,
                    **extra,
                }
            ),
        ]

    def profile(
        self,
        input_file: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(input_file, output, **kwargs)
        database = kwargs.get("--bowtie2db") or kwargs.get("--db_dir")
        return self.run(
            argv,
            inputs=[input_file],
            database_inputs=[database] if database is not None else [],
            cache_dependencies_complete=database is not None,
            outputs=[
                Path(output),
                *([Path(kwargs["bowtie2out"])] if kwargs.get("bowtie2out") else []),
            ],
            log_name="metaphlan",
        )


STRAIN_RUNNERS: dict[str, type[ToolRunner]] = {
    "instrain": InStrainRunner,
    "strainscan": StrainScanRunner,
    "metaphlan": MetaPhlAnRunner,
}
