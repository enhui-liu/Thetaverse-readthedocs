"""Adapters for gene and ORF callers.

Bakta (in :mod:`thetaverse.external._tools`) does full structural *and*
functional annotation and needs a large database. The callers here predict
coding sequences and translate them, which is all the downstream functional and
ARG steps actually require, and none of them needs a reference database at all.

That makes the choice a resource decision rather than a scientific one:

``PyrodigalRunner``
    The usual default. Prodigal's algorithm with a threaded implementation.
``ProdigalRunner``
    The original C implementation. Single-threaded, no ``--no-stop-codon``.
``ProkkaRunner``
    Calls genes *and* assigns product names from its own bundled databases,
    so it is slower but yields annotated GFF/GBK directly.

All three accept a ``meta`` flag selecting metagenomic mode, which is what
distinguishes a mixed-community assembly from a single isolate genome.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ._runner import CommandResult, ToolRunner

__all__ = ["PyrodigalRunner", "ProdigalRunner", "ProkkaRunner", "CALLER_RUNNERS"]


def _sibling(prefix: Path, suffix: str) -> Path:
    """Return ``prefix`` with ``suffix`` appended to its final component.

    Not :meth:`pathlib.Path.with_suffix`, which replaces everything after the
    last dot: for a prefix such as ``sample.1`` or a path under ``run.2024/``
    that silently truncates the name and the tool writes somewhere unexpected.
    """
    return prefix.parent / f"{prefix.name}{suffix}"


class PyrodigalRunner(ToolRunner):
    """Pyrodigal ORF caller.

    Produces a GFF of predicted genes plus nucleotide and protein FASTA. The
    protein FASTA is what the functional and ARG steps consume.
    """

    exe_name = "pyrodigal"
    exe_env_var = "PYRODIGAL_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        genome: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        meta: bool = False,
        output_format: str = "gff",
        threads: int | None = None,
        closed: bool = False,
        force_nonsd: bool = False,
        no_stop_codon: bool = False,
        annotate_gaps: bool = False,
        translation_table: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for calling genes in one assembly.

        Parameters
        ----------
        genome
            Assembly FASTA. Must already be decompressed.
        output_prefix
            Output stem; the run writes ``<prefix>.<format>``, ``<prefix>.fna``,
            ``<prefix>.faa`` and ``<prefix>.score``.
        meta
            Metagenomic mode (``-p meta``) rather than single-genome
            (``-p single``).
        output_format
            ``"gff"`` (default) or ``"gbk"``.
        threads
            Worker threads. Defaults to ``settings.n_jobs``.
        closed
            Do not allow genes to run off the ends of a contig (``-c``). Wrong
            for fragmented assemblies, where most contigs genuinely do end
            mid-gene.
        force_nonsd
            Do not use the Shine-Dalgarno RBS finder (``-n``).
        no_stop_codon
            Omit the stop codon from the translation.
        annotate_gaps
            Annotate across runs of N. When false, ``-m`` is passed to forbid
            it, which is the upstream pipeline's default.
        translation_table
            Genetic code (``-g``).
        """
        prefix = Path(output_prefix)
        # Append rather than use with_suffix(): with_suffix replaces everything
        # after the last dot, so a prefix like "sample.1" or a path under
        # "run.2024/" would be silently truncated.
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-p": "meta" if meta else "single",
                    "-j": threads if threads is not None else settings.n_jobs,
                    "-i": Path(genome),
                    "-f": output_format,
                    "-o": _sibling(prefix, f".{output_format}"),
                    "-d": _sibling(prefix, ".fna"),
                    "-a": _sibling(prefix, ".faa"),
                    "-s": _sibling(prefix, ".score"),
                    "-c": closed,
                    "-n": force_nonsd,
                    "--no-stop-codon": no_stop_codon,
                    # -m forbids building genes across gaps; the upstream
                    # pipeline passes it unless gap annotation is requested.
                    "-m": not annotate_gaps,
                    "-g": translation_table,
                    **extra,
                }
            ),
        ]

    def call_genes(
        self,
        genome: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Call genes, declaring the protein FASTA as the output."""
        argv = self.build_command(genome, output_prefix, **kwargs)
        return self.run(
            argv,
            inputs=[genome],
            outputs=[_sibling(Path(output_prefix), ".faa")],
            log_name=f"pyrodigal_{Path(genome).stem}",
        )


class ProdigalRunner(ToolRunner):
    """Prodigal gene caller, the original C implementation.

    Single-threaded. Prefer :class:`PyrodigalRunner` unless you specifically
    need this build.
    """

    exe_name = "prodigal"
    exe_env_var = "PRODIGAL_EXE"
    version_args = ("-v",)

    def build_command(
        self,
        genome: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        meta: bool = False,
        output_format: str = "gff",
        closed: bool = False,
        force_nonsd: bool = False,
        annotate_gaps: bool = False,
        translation_table: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for a Prodigal run.

        Unlike the upstream pipeline, which streams the assembly in on stdin,
        this passes ``-i`` explicitly: the runner never uses a shell, so there
        is no pipeline to stream through.
        """
        prefix = Path(output_prefix)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-p": "meta" if meta else "single",
                    "-i": Path(genome),
                    "-f": output_format,
                    "-o": _sibling(prefix, f".{output_format}"),
                    "-d": _sibling(prefix, ".fna"),
                    "-a": _sibling(prefix, ".faa"),
                    "-s": _sibling(prefix, "_all.txt"),
                    "-c": closed,
                    "-n": force_nonsd,
                    "-m": not annotate_gaps,
                    "-g": translation_table,
                    **extra,
                }
            ),
        ]

    def call_genes(
        self,
        genome: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Call genes, declaring the protein FASTA as the output."""
        argv = self.build_command(genome, output_prefix, **kwargs)
        return self.run(
            argv,
            inputs=[genome],
            outputs=[_sibling(Path(output_prefix), ".faa")],
            log_name=f"prodigal_{Path(genome).stem}",
        )


class ProkkaRunner(ToolRunner):
    """Prokka rapid prokaryotic genome annotation.

    Calls genes and assigns product names from its own bundled databases, so it
    yields an annotated GFF/GBK without a separate functional step. Writes into
    a directory named after ``--prefix``.
    """

    exe_name = "prokka"
    exe_env_var = "PROKKA_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        genome: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        prefix: str | None = None,
        threads: int | None = None,
        metagenome: bool = False,
        proteins: str | os.PathLike[str] | None = None,
        prodigal_tf: str | os.PathLike[str] | None = None,
        genus: str | None = None,
        species: str | None = None,
        force: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for annotating one assembly.

        Parameters
        ----------
        genome
            Assembly FASTA, positional and last, as Prokka expects.
        output_dir
            Directory to write into (``--outdir``).
        prefix
            Output file stem. Defaults to the genome's stem.
        metagenome
            Improve gene predictions for highly fragmented input
            (``--metagenome``).
        proteins
            FASTA of trusted proteins to annotate from first.
        prodigal_tf
            A Prodigal training file.
        """
        stem = prefix or Path(genome).stem
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "--outdir": Path(output_dir),
                    "--prefix": stem,
                    "--cpus": threads if threads is not None else settings.n_jobs,
                    "--metagenome": metagenome,
                    "--proteins": Path(proteins) if proteins is not None else None,
                    "--prodigaltf": Path(prodigal_tf) if prodigal_tf is not None else None,
                    "--genus": genus,
                    "--species": species,
                    "--force": force,
                    **extra,
                }
            ),
            str(genome),
        ]

    def annotate(
        self,
        genome: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        prefix: str | None = None,
        **kwargs: Any,
    ) -> CommandResult:
        """Annotate one assembly, declaring the protein FASTA as the output."""
        stem = prefix or Path(genome).stem
        argv = self.build_command(genome, output_dir, prefix=stem, **kwargs)
        return self.run(
            argv,
            inputs=[genome],
            outputs=[Path(output_dir) / f"{stem}.faa"],
            log_name=f"prokka_{stem}",
        )


#: Gene and ORF callers, keyed by tool name.
CALLER_RUNNERS: dict[str, type[ToolRunner]] = {
    "pyrodigal": PyrodigalRunner,
    "prodigal": ProdigalRunner,
    "prokka": ProkkaRunner,
}
