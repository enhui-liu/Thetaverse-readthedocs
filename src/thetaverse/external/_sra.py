"""Explicit SRA run retrieval and FASTQ export through SRA Toolkit."""

from __future__ import annotations

import os
import re
from collections.abc import Callable
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner


def _run_accession(value: object) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"(?:SRR|ERR|DRR)[0-9]+", value):
        raise ValueError("accession must be an SRA run ID: SRR, ERR or DRR followed by digits")
    return value


def _checked(result: CommandResult, validator: Callable[[Path], None]) -> CommandResult:
    if not result.dry_run and result.returncode == 0:
        try:
            validator(result.outputs[0])
        except Exception:
            if result.manifest_path is not None:
                result.manifest_path.unlink(missing_ok=True)
            raise
    return result


class SraPrefetchRunner(ToolRunner):
    """Download one caller-selected run into ``output_dir/accession``.

    The accession directory includes any sidecar/reference files required by
    SRA Toolkit. The tool's download-size limit is preserved unless ``max_size``
    is explicitly supplied. Study search and metadata retrieval are not included.
    """

    exe_name = "prefetch"
    exe_env_var = "PREFETCH_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        accession: str,
        output_dir: str | os.PathLike[str],
        *,
        max_size: str | None = None,
    ) -> list[str]:
        """Plan a download, keeping the required accession-named directory."""
        accession = _run_accession(accession)
        if max_size is not None and (
            not isinstance(max_size, str)
            or not re.fullmatch(r"(?:[1-9][0-9]*[kKmMgGtT]?|[uU])", max_size)
        ):
            raise ValueError("max_size must be a positive size with optional K/M/G/T, or 'u'")
        destination = Path(output_dir).expanduser().absolute() / accession
        command = [self.require_executable(), accession, "--output-directory", str(destination)]
        if max_size is not None:
            command.extend(["--max-size", max_size])
        return command

    @staticmethod
    def _validate_output(path: Path) -> None:
        accession = _run_accession(path.name)
        if not any(
            (path / f"{accession}.{suffix}").is_file()
            and (path / f"{accession}.{suffix}").stat().st_size > 0
            for suffix in ("sra", "sralite")
        ):
            raise ValidationError(f"prefetch produced no nonempty SRA archive in {path}")

    def fetch(
        self,
        accession: str,
        output_dir: str | os.PathLike[str],
        *,
        timeout: float | None = None,
        **kwargs: Any,
    ) -> CommandResult:
        """Download a run; planning with ``dry_run=True`` never accesses SRA."""
        command = self.build_command(accession, output_dir, **kwargs)
        destination = Path(output_dir).expanduser().absolute() / accession
        result = self.run(command, outputs=[destination], timeout=timeout, log_name="prefetch")
        return _checked(result, self._validate_output)


class FasterqDumpRunner(ToolRunner):
    """Export a local accession directory into ``output_dir/accession``.

    Default split-3 output retains paired reads and unpaired reads in separate
    FASTQ files. Set ``split_files=True`` for the Toolkit's split-files mode.
    Compression is a separate operation. Existing files are not overwritten
    unless ``force=True`` is explicitly requested.
    """

    exe_name = "fasterq-dump"
    exe_env_var = "FASTERQ_DUMP_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        accession_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        threads: int | None = None,
        temp_dir: str | os.PathLike[str] | None = None,
        split_files: bool = False,
        force: bool = False,
    ) -> list[str]:
        """Build argv using the whole local accession directory, not its archive."""
        source = Path(accession_dir).expanduser().absolute()
        accession = _run_accession(source.name)
        destination = Path(output_dir).expanduser().absolute() / accession
        if source == destination or source in destination.parents or destination in source.parents:
            raise ValueError("SRA input and FASTQ output directories must not overlap")
        threads = settings.n_jobs if threads is None else threads
        if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
            raise ValueError("threads must be a positive integer")
        if not isinstance(split_files, bool) or not isinstance(force, bool):
            raise ValueError("split_files and force must be booleans")
        command = [
            self.require_executable(),
            str(source),
            "--outdir",
            str(destination),
            "--threads",
            str(threads),
        ]
        if temp_dir is not None:
            command.extend(["--temp", str(Path(temp_dir).expanduser().absolute())])
        if split_files:
            command.append("--split-files")
        if force:
            command.append("--force")
        return command

    @staticmethod
    def _validate_output(path: Path) -> None:
        accession = _run_accession(path.name)
        files = [
            p
            for p in path.glob(f"{accession}*.fastq")
            if re.fullmatch(rf"{accession}(?:_[0-9]+)?\.fastq", p.name)
            and p.is_file()
            and p.stat().st_size > 0
        ]
        if not files:
            raise ValidationError(f"fasterq-dump produced no nonempty FASTQ files in {path}")
        # A bounded first-record sanity check, not whole-file FASTQ validation.
        for file in files:
            with file.open("rb") as handle:
                lines = [handle.readline(1024 * 1024) for _ in range(4)]
            if any(len(line) == 1024 * 1024 for line in lines):
                raise ValidationError(f"first FASTQ record exceeds the 1 MiB line limit: {file}")
            header, sequence, separator, quality = [line.rstrip(b"\r\n") for line in lines]
            if (
                not header.startswith(b"@")
                or not sequence
                or not separator.startswith(b"+")
                or len(sequence) != len(quality)
            ):
                raise ValidationError(f"invalid first FASTQ record: {file}")

    def export(
        self,
        accession_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        timeout: float | None = None,
        **kwargs: Any,
    ) -> CommandResult:
        """Export an existing local run; missing local input is an error."""
        command = self.build_command(accession_dir, output_dir, **kwargs)
        source = Path(accession_dir).expanduser().absolute()
        destination = Path(output_dir).expanduser().absolute() / source.name
        if not self.dry_run:
            SraPrefetchRunner._validate_output(source)
        result = self.run(
            command,
            inputs=[source],
            outputs=[destination],
            timeout=timeout,
            log_name="fasterq_dump",
        )
        return _checked(result, self._validate_output)


SRA_RUNNERS: dict[str, type[ToolRunner]] = {
    "prefetch": SraPrefetchRunner,
    "fasterq_dump": FasterqDumpRunner,
}
