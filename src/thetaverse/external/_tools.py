"""Adapters for the external bioinformatics tools ThetaVerse drives.

Each class declares how its executable is named and found, which reference
database it needs, and how to turn analysis-level arguments into a command
line. Execution, dry-run, resume, logging and provenance all come from
:class:`~thetaverse.external._runner.ToolRunner`.

These adapters are a typed, testable surface over the tools. The optional
:mod:`thetaverse.workflows` recipes use these command builders and the same
execution layer. Every tool is inspectable without being installed:

>>> from thetaverse.external import BaktaRunner
>>> BaktaRunner(dry_run=True).build_command("bin.fa", "out/")   # doctest: +SKIP
['bakta', '--output', 'out/', '--threads', '1', 'bin.fa']
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner

__all__ = [
    "BaktaRunner",
    "RgiRunner",
    "DbcanRunner",
    "EmapperRunner",
    "GtdbtkRunner",
    "PlasmidFinderRunner",
    "DiamondRunner",
    "BlastpRunner",
    "MakeBlastDbRunner",
    "HmmsearchRunner",
    "RUNNERS",
]


class BaktaRunner(ToolRunner):
    """Bakta bacterial genome annotation."""

    exe_name = "bakta"
    exe_env_var = "BAKTA_EXE"
    version_args = ("--version",)
    database = "bakta"

    def build_command(
        self,
        genome: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        db: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        force: bool = False,
        prefix: str | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for annotating one genome FASTA."""
        database = self.resolve_database(db, required=False)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "--db": database,
                    "--output": Path(output_dir),
                    "--threads": threads if threads is not None else settings.n_jobs,
                    "--prefix": prefix,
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
        **kwargs: Any,
    ) -> CommandResult:
        """Annotate one genome, declaring ``output_dir`` as the output."""
        argv = self.build_command(genome, output_dir, **kwargs)
        return self.run(
            argv,
            inputs=[genome],
            outputs=[Path(output_dir)],
            log_name=f"bakta_{Path(genome).stem}",
        )


class RgiRunner(ToolRunner):
    """CARD Resistance Gene Identifier."""

    exe_name = "rgi"
    exe_env_var = "RGI_EXE"
    version_args = ("main", "--version")
    database = "card"

    def build_command(
        self,
        proteins: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        input_type: str = "protein",
        alignment_tool: str = "DIAMOND",
        threads: int | None = None,
        clean: bool = True,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for ``rgi main`` on a protein FASTA."""
        return [
            self.require_executable(),
            "main",
            *self.build_args(
                flags={
                    "--input_sequence": Path(proteins),
                    "--output_file": Path(output_prefix),
                    "--input_type": input_type,
                    "--alignment_tool": alignment_tool,
                    "--num_threads": threads if threads is not None else settings.n_jobs,
                    "--clean": clean,
                    **extra,
                }
            ),
        ]

    def detect(
        self,
        proteins: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run RGI, declaring ``<output_prefix>.txt`` as the output."""
        argv = self.build_command(proteins, output_prefix, **kwargs)
        return self.run(
            argv,
            inputs=[proteins],
            outputs=[Path(f"{output_prefix}.txt")],
            log_name=f"rgi_{Path(proteins).stem}",
        )


class DbcanRunner(ToolRunner):
    """dbCAN CAZyme annotation."""

    exe_name = "run_dbcan"
    exe_aliases = ("run_dbcan.py",)
    exe_env_var = "RUN_DBCAN_EXE"
    version_args = ("--version",)
    database = "dbcan"

    def build_command(
        self,
        proteins: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        input_type: str = "protein",
        db_dir: str | os.PathLike[str] | None = None,
        tools: str = "all",
        dia_cpu: int | None = None,
        hmm_cpu: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for annotating a protein FASTA with dbCAN."""
        database = self.resolve_database(db_dir, required=False)
        jobs = settings.n_jobs
        return [
            self.require_executable(),
            str(proteins),
            input_type,
            *self.build_args(
                flags={
                    "--out_dir": Path(output_dir),
                    "--db_dir": database,
                    "--tools": tools,
                    "--dia_cpu": dia_cpu if dia_cpu is not None else jobs,
                    "--hmm_cpu": hmm_cpu if hmm_cpu is not None else jobs,
                    **extra,
                }
            ),
        ]

    def annotate(
        self,
        proteins: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run dbCAN, declaring ``<output_dir>/overview.txt`` as the output."""
        argv = self.build_command(proteins, output_dir, **kwargs)
        return self.run(
            argv,
            inputs=[proteins],
            outputs=[Path(output_dir) / "overview.txt"],
            log_name=f"dbcan_{Path(proteins).stem}",
        )


class EmapperRunner(ToolRunner):
    """eggNOG-mapper orthology annotation."""

    exe_name = "emapper.py"
    exe_aliases = ("emapper",)
    exe_env_var = "EMAPPER_EXE"
    version_args = ("--version",)
    database = "eggnog"

    def build_command(
        self,
        proteins: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        prefix: str | None = None,
        data_dir: str | os.PathLike[str] | None = None,
        itype: str = "proteins",
        cpu: int | None = None,
        override: bool = False,
        resume: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for running eggNOG-mapper on a protein FASTA."""
        database = self.resolve_database(data_dir, required=False)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-i": Path(proteins),
                    "--output_dir": Path(output_dir),
                    "-o": prefix or Path(proteins).stem,
                    "--data_dir": database,
                    "--itype": itype,
                    "--cpu": cpu if cpu is not None else settings.n_jobs,
                    "--override": override,
                    "--resume": resume,
                    **extra,
                }
            ),
        ]

    def annotate(
        self,
        proteins: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        prefix: str | None = None,
        **kwargs: Any,
    ) -> CommandResult:
        """Run emapper, declaring the ``.emapper.annotations`` file as output."""
        stem = prefix or Path(proteins).stem
        argv = self.build_command(proteins, output_dir, prefix=stem, **kwargs)
        return self.run(
            argv,
            inputs=[proteins],
            outputs=[Path(output_dir) / f"{stem}.emapper.annotations"],
            log_name=f"emapper_{stem}",
        )


class GtdbtkRunner(ToolRunner):
    """GTDB-Tk taxonomic classification with strict summary validation.

    A completed workflow must produce a parseable GTDB-Tk summary TSV.  The
    public reader is used after fresh and resumed runs so an output directory
    containing only logs or partial marker files cannot be mistaken for a
    classification result; dry-runs remain planning-only.
    """

    exe_name = "gtdbtk"
    exe_env_var = "GTDBTK_EXE"
    version_args = ("--version",)
    database = "gtdbtk"

    def build_command(
        self,
        genome_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        extension: str = "fa",
        cpus: int | None = None,
        pplacer_cpus: int | None = None,
        skip_ani_screen: bool = True,
        force: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for ``gtdbtk classify_wf`` over a genome directory."""
        return [
            self.require_executable(),
            "classify_wf",
            *self.build_args(
                flags={
                    "--genome_dir": Path(genome_dir),
                    "--out_dir": Path(output_dir),
                    "--extension": extension,
                    "--cpus": cpus if cpus is not None else settings.n_jobs,
                    "--pplacer_cpus": pplacer_cpus,
                    "--skip_ani_screen": skip_ani_screen,
                    "--force": force,
                    **extra,
                }
            ),
        ]

    def classify(
        self,
        genome_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run ``classify_wf`` and validate its taxonomic summary evidence."""
        argv = self.build_command(genome_dir, output_dir, **kwargs)
        result_dir = Path(output_dir)
        result = self.run(
            argv,
            inputs=[genome_dir],
            outputs=[result_dir],
            log_name="gtdbtk",
        )
        if result.dry_run:
            return result
        self._validate_output(result_dir)
        result.outputs = [result_dir]
        self.provenance[-1].outputs = [str(result_dir)]
        return result

    def _validate_output(self, output_dir: Path) -> None:
        """Require a non-empty, parseable GTDB-Tk summary table."""
        if not output_dir.is_dir():
            self.provenance[-1].notes = (
                "resume found non-directory GTDB-Tk output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared GTDB-Tk output directory"
            )
            raise ValidationError(
                f"gtdbtk completed successfully but did not create the declared output directory {output_dir}"
            )
        try:
            from ..taxonomy import read_gtdbtk

            tdata = read_gtdbtk(output_dir)
            if tdata.n_obs == 0 or tdata.n_vars == 0:
                raise ValueError(f"empty classification matrix ({tdata.shape})")
        except Exception as exc:
            self.provenance[-1].notes = "GTDB-Tk output failed ThetaVerse validation"
            raise ValidationError(f"gtdbtk wrote an invalid output {output_dir}: {exc}") from exc

    def environment(self) -> dict[str, str]:
        """Return the ``GTDBTK_DATA_PATH`` assignment GTDB-Tk needs, if resolvable."""
        database = self.resolve_database(required=False)
        return {"GTDBTK_DATA_PATH": str(database)} if database else {}


class PlasmidFinderRunner(ToolRunner):
    """PlasmidFinder plasmid replicon detection."""

    exe_name = "plasmidfinder.py"
    exe_aliases = ("plasmidfinder",)
    exe_env_var = "PLASMIDFINDER_EXE"
    version_args = ("--version",)
    database = "plasmidfinder"

    def build_command(
        self,
        genome: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        db_dir: str | os.PathLike[str] | None = None,
        databases: str | None = None,
        mincov: float | None = None,
        threshold: float | None = None,
        extended_output: bool = False,
        method_path: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for detecting replicons in one FASTA."""
        database = self.resolve_database(db_dir, required=False)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-i": Path(genome),
                    "-o": Path(output_dir),
                    "-p": database,
                    "-d": databases,
                    "-l": mincov,
                    "-t": threshold,
                    "-x": extended_output,
                    "-mp": method_path,
                    **extra,
                }
            ),
        ]

    def detect(
        self,
        genome: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run PlasmidFinder, declaring ``data.json`` as the output."""
        argv = self.build_command(genome, output_dir, **kwargs)
        return self.run(
            argv,
            inputs=[genome],
            outputs=[Path(output_dir) / "data.json"],
            log_name=f"plasmidfinder_{Path(genome).stem}",
        )


class DiamondRunner(ToolRunner):
    """DIAMOND accelerated protein alignment."""

    exe_name = "diamond"
    exe_env_var = "DIAMOND_EXE"
    version_args = ("version",)

    def build_command(
        self,
        query: str | os.PathLike[str],
        database: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        mode: str = "blastp",
        evalue: float = 1e-5,
        threads: int | None = None,
        outfmt: str = "6",
        max_target_seqs: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for a DIAMOND search."""
        return [
            self.require_executable(),
            mode,
            *self.build_args(
                flags={
                    "--query": Path(query),
                    "--db": Path(database),
                    "--out": Path(output),
                    "--evalue": evalue,
                    "--threads": threads if threads is not None else settings.n_jobs,
                    "--outfmt": outfmt,
                    "--max-target-seqs": max_target_seqs,
                    **extra,
                }
            ),
        ]

    def search(
        self,
        query: str | os.PathLike[str],
        database: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run a DIAMOND search, declaring ``output`` as the output."""
        argv = self.build_command(query, database, output, **kwargs)
        return self.run(
            argv,
            inputs=[query],
            database_inputs=_database_assets(database),
            outputs=[output],
            log_name="diamond",
        )


class BlastpRunner(ToolRunner):
    """NCBI BLAST+ protein search."""

    exe_name = "blastp"
    exe_env_var = "BLASTP_EXE"
    version_args = ("-version",)

    def build_command(
        self,
        query: str | os.PathLike[str],
        database: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        evalue: float = 1e-5,
        threads: int | None = None,
        outfmt: str = "6",
        max_target_seqs: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for a blastp search."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-query": Path(query),
                    "-db": Path(database),
                    "-out": Path(output),
                    "-evalue": evalue,
                    "-num_threads": threads if threads is not None else settings.n_jobs,
                    "-outfmt": outfmt,
                    "-max_target_seqs": max_target_seqs,
                    **extra,
                }
            ),
        ]

    def search(
        self,
        query: str | os.PathLike[str],
        database: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run blastp, declaring ``output`` as the output."""
        argv = self.build_command(query, database, output, **kwargs)
        return self.run(
            argv,
            inputs=[query],
            database_inputs=_database_assets(database),
            outputs=[output],
            log_name="blastp",
        )


class MakeBlastDbRunner(ToolRunner):
    """NCBI BLAST+ database construction."""

    exe_name = "makeblastdb"
    exe_env_var = "MAKEBLASTDB_EXE"
    version_args = ("-version",)

    def build_command(
        self,
        fasta: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        dbtype: str = "prot",
        title: str | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for building a BLAST database."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-in": Path(fasta),
                    "-out": Path(output_prefix),
                    "-dbtype": dbtype,
                    "-title": title,
                    **extra,
                }
            ),
        ]

    def build(
        self,
        fasta: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        dbtype: str = "prot",
        **kwargs: Any,
    ) -> CommandResult:
        """Build a BLAST database, declaring its index file as the output."""
        argv = self.build_command(fasta, output_prefix, dbtype=dbtype, **kwargs)
        suffix = ".pin" if dbtype == "prot" else ".nin"
        return self.run(
            argv,
            inputs=[fasta],
            outputs=[Path(f"{output_prefix}{suffix}")],
            log_name="makeblastdb",
        )


class HmmsearchRunner(ToolRunner):
    """HMMER profile search."""

    exe_name = "hmmsearch"
    exe_env_var = "HMMSEARCH_EXE"
    version_args = ("-h",)

    def build_command(
        self,
        hmm: str | os.PathLike[str],
        sequences: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        evalue: float = 1e-5,
        threads: int | None = None,
        domtblout: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for an hmmsearch run."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-o": Path(output),
                    "--domtblout": domtblout,
                    "-E": evalue,
                    "--cpu": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
            str(hmm),
            str(sequences),
        ]

    def search(
        self,
        hmm: str | os.PathLike[str],
        sequences: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run hmmsearch, declaring ``output`` as the output."""
        argv = self.build_command(hmm, sequences, output, **kwargs)
        outputs = [output]
        if kwargs.get("domtblout") is not None:
            outputs.append(kwargs["domtblout"])
        return self.run(
            argv, inputs=[sequences], database_inputs=[hmm], outputs=outputs, log_name="hmmsearch"
        )


def _database_assets(value):
    """Resolve one database file/directory or a BLAST/DIAMOND index prefix."""
    path = Path(value).expanduser()
    if path.is_dir():
        return [path]
    assets = sorted(p for p in path.parent.glob(path.name + ".*") if p.is_file())
    if path.is_file():
        assets.insert(0, path)
    return assets or [path]


#: Every adapter, keyed by the name used in the registry and in configuration.
RUNNERS: dict[str, type[ToolRunner]] = {
    "bakta": BaktaRunner,
    "rgi": RgiRunner,
    "dbcan": DbcanRunner,
    "emapper": EmapperRunner,
    "gtdbtk": GtdbtkRunner,
    "plasmidfinder": PlasmidFinderRunner,
    "diamond": DiamondRunner,
    "blastp": BlastpRunner,
    "makeblastdb": MakeBlastDbRunner,
    "hmmsearch": HmmsearchRunner,
}
