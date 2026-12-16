"""Adapters for functional profiling, annotation and protein clustering.

``HumannRunner``
    Profiles gene families and reconstructs pathway abundance/coverage from
    metagenomic reads. Its outputs are accepted directly by
    :func:`thetaverse.enzyme.read_humann`.

``KofamScanRunner``
    Assigns KEGG Orthology identifiers by HMM search. KO assignments are what
    make pathway- and module-level reconstruction possible, which the
    COG-level eggNOG output cannot support on its own.
``GenomadRunner``
    Identifies plasmids and viruses in an assembly. Mobile elements are how
    resistance moves between organisms, so knowing whether an ARG sits on one
    changes what the ARG result means.
``MmseqsRunner``
    Clusters proteins. On a metagenome this is the step that makes functional
    annotation affordable: near-identical proteins from related strains are
    collapsed to one representative before the expensive database search.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, ClassVar

from ..core.config import settings
from ..core.exceptions import ExecutableNotFoundError, ValidationError
from ._runner import CommandResult, ToolRunner, which

__all__ = [
    "HumannRunner",
    "KofamScanRunner",
    "GenomadRunner",
    "MmseqsRunner",
    "FUNCTIONAL_RUNNERS",
]


class HumannRunner(ToolRunner):
    """HUMAnN gene-family and pathway functional profiling.

    The main ``humann`` command processes one sample. The companion
    ``humann_join_tables`` executable is exposed through :meth:`join_tables`
    so per-sample tables can be merged without constructing a shell command.

    Successful real runs are checked for all three primary functional tables.
    Both HUMAnN 3's unnumbered names (for example
    ``sample_pathabundance.tsv``) and newer numbered names (for example
    ``sample_4_pathabundance.tsv``) are recognised. A zero exit status without
    those files is an error rather than a false success.
    """

    exe_name = "humann"
    exe_env_var = "HUMANN_EXE"
    version_args = ("--version",)

    join_exe_name = "humann_join_tables"
    join_exe_env_var = "HUMANN_JOIN_TABLES_EXE"
    table_kinds = ("genefamilies", "pathabundance", "pathcoverage")
    _numbered_table_kinds: ClassVar[dict[str, str]] = {
        "genefamilies": "2",
        "pathabundance": "4",
        "pathcoverage": "5",
    }

    @staticmethod
    def output_basename(source: str | os.PathLike[str]) -> str:
        """Return HUMAnN's sample basename for a supported input filename."""
        name = Path(source).name
        lower = name.lower()
        for suffix in (
            ".fastq.gz",
            ".fasta.gz",
            ".blastm8.gz",
            ".fq.gz",
            ".fa.gz",
            ".fastq",
            ".fasta",
            ".blastm8",
            ".biom",
            ".bam",
            ".sam",
            ".m8",
            ".fq",
            ".fa",
            ".tsv",
        ):
            if lower.endswith(suffix):
                return name[: -len(suffix)]
        return Path(name).stem

    @classmethod
    def expected_outputs(
        cls,
        source: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        output_basename: str | None = None,
        output_format: str = "tsv",
    ) -> list[Path]:
        """Return the conventional HUMAnN 3 output paths for one sample.

        Actual runs discover and report either the unnumbered or numbered
        layout. These paths are the deterministic declaration used for dry
        runs and before the first execution.
        """
        cls._validate_output_format(output_format)
        basename = output_basename or cls.output_basename(source)
        directory = Path(output_dir)
        return [directory / f"{basename}_{kind}.{output_format}" for kind in cls.table_kinds]

    def build_command(
        self,
        reads: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        output_basename: str | None = None,
        threads: int | None = None,
        nucleotide_database: str | os.PathLike[str] | None = None,
        protein_database: str | os.PathLike[str] | None = None,
        taxonomic_profile: str | os.PathLike[str] | None = None,
        output_format: str = "tsv",
        remove_temp_output: bool = False,
        remove_stratified_output: bool = False,
        humann_resume: bool = False,
        bypass_nucleotide_search: bool = False,
        bypass_translated_search: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return argv for profiling one metagenomic sample.

        ``humann_resume`` controls HUMAnN's internal alignment-step resume;
        the runner's own ``resume=True`` independently skips an already
        complete three-table result.
        """
        self._validate_output_format(output_format)
        basename = output_basename or self.output_basename(reads)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "--input": Path(reads),
                    "--output": Path(output_dir),
                    "--threads": threads if threads is not None else settings.n_jobs,
                    "--output-basename": basename,
                    "--nucleotide-database": nucleotide_database,
                    "--protein-database": protein_database,
                    "--taxonomic-profile": taxonomic_profile,
                    "--output-format": output_format,
                    "--remove-temp-output": remove_temp_output,
                    "--remove-stratified-output": remove_stratified_output,
                    "--resume": humann_resume,
                    "--bypass-nucleotide-search": bypass_nucleotide_search,
                    "--bypass-translated-search": bypass_translated_search,
                    **extra,
                }
            ),
        ]

    def profile(
        self,
        reads: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        output_basename: str | None = None,
        output_format: str = "tsv",
        **kwargs: Any,
    ) -> CommandResult:
        """Run HUMAnN and require its three primary functional tables.

        The returned ``outputs`` list contains the files that actually exist,
        including the numbered filenames emitted by newer HUMAnN releases.
        """
        basename = output_basename or self.output_basename(reads)
        argv = self.build_command(
            reads,
            output_dir,
            output_basename=basename,
            output_format=output_format,
            **kwargs,
        )
        existing = self._discover_outputs(
            output_dir,
            basename=basename,
            output_format=output_format,
            allow_missing=True,
        )
        declared = existing or self.expected_outputs(
            reads,
            output_dir,
            output_basename=basename,
            output_format=output_format,
        )
        result = self.run(
            argv,
            inputs=[
                reads,
                *[kwargs[key] for key in ("taxonomic_profile",) if kwargs.get(key) is not None],
            ],
            database_inputs=[
                kwargs[key]
                for key in ("nucleotide_database", "protein_database")
                if kwargs.get(key) is not None
            ],
            cache_dependencies_complete=kwargs.get("taxonomic_profile") is not None
            and all(
                kwargs.get(key) is not None or kwargs.get(bypass, False)
                for key, bypass in (
                    ("nucleotide_database", "bypass_nucleotide_search"),
                    ("protein_database", "bypass_translated_search"),
                )
            ),
            outputs=declared,
            log_name=f"humann_{basename}",
            operation="external.humann.profile",
        )
        if result.dry_run:
            return result

        try:
            actual = self._discover_outputs(
                output_dir,
                basename=basename,
                output_format=output_format,
                allow_missing=False,
            )
        except ValidationError:
            self.provenance[-1].notes = "completed without required HUMAnN tables"
            raise
        result.outputs = actual
        self.provenance[-1].outputs = [str(path) for path in actual]
        return result

    def build_join_command(
        self,
        input_dir: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        join_executable: str | os.PathLike[str] | None = None,
        file_name: str | None = None,
        search_subdirectories: bool = False,
        verbose: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``humann_join_tables``.

        ``join_executable`` is useful on clusters where the companion utility
        is not on ``PATH``; otherwise ``$HUMANN_JOIN_TABLES_EXE`` and then PATH
        discovery are used.
        """
        return [
            self._require_join_executable(join_executable),
            *self.build_args(
                flags={
                    "--input": Path(input_dir),
                    "--output": Path(output),
                    "--file_name": file_name,
                    "--search-subdirectories": search_subdirectories,
                    "--verbose": verbose,
                    **extra,
                }
            ),
        ]

    def join_tables(
        self,
        input_dir: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Join per-sample HUMAnN tables into one declared output file."""
        argv = self.build_join_command(input_dir, output, **kwargs)
        result = self.run(
            argv,
            inputs=[input_dir],
            outputs=[output],
            log_name=f"humann_join_{Path(output).stem}",
            operation="external.humann.join_tables",
        )
        path = Path(output)
        if not result.dry_run and not path.is_file():
            self.provenance[-1].notes = (
                "resume found non-file joined table"
                if result.skipped
                else "completed without declared joined table"
            )
            raise ValidationError(
                f"humann_join_tables completed successfully but did not create {path}"
            )
        return result

    @classmethod
    def _validate_output_format(cls, output_format: str) -> None:
        if output_format not in {"tsv", "biom"}:
            raise ValidationError("HUMAnN output_format must be 'tsv' or 'biom'")

    @classmethod
    def _discover_outputs(
        cls,
        output_dir: str | os.PathLike[str],
        *,
        basename: str,
        output_format: str,
        allow_missing: bool,
    ) -> list[Path]:
        cls._validate_output_format(output_format)
        directory = Path(output_dir)
        outputs: list[Path] = []
        missing: list[str] = []
        for kind in cls.table_kinds:
            number = cls._numbered_table_kinds[kind]
            candidates = [
                directory / f"{basename}_{kind}.{output_format}",
                directory / f"{basename}_{number}_{kind}.{output_format}",
            ]
            matches = [path for path in candidates if path.is_file()]
            if len(matches) > 1:
                raise ValidationError(
                    f"HUMAnN output is ambiguous for {kind!r}: "
                    + ", ".join(str(path) for path in matches)
                )
            if matches:
                outputs.append(matches[0])
            else:
                missing.append(kind)
        if missing:
            if allow_missing:
                return []
            raise ValidationError(
                f"HUMAnN completed without required {output_format} table(s) "
                f"for basename {basename!r}: {', '.join(missing)}"
            )
        return outputs

    def _require_join_executable(self, executable: str | os.PathLike[str] | None = None) -> str:
        if executable is not None:
            return str(executable)
        found = which(self.join_exe_name, env_var=self.join_exe_env_var)
        if found is not None:
            return found
        if self.dry_run:
            return self.join_exe_name
        raise ExecutableNotFoundError(
            self.join_exe_name,
            candidates=[self.join_exe_name],
            env_var=self.join_exe_env_var,
        )


class KofamScanRunner(ToolRunner):
    """KofamScan KEGG Orthology assignment.

    The executable is ``exec_annotation``. Its database is a directory holding
    ``profiles/`` and ``ko_list``, located as the ``kofam`` database.
    """

    exe_name = "exec_annotation"
    exe_aliases = ("kofamscan", "kofam_scan")
    exe_env_var = "KOFAMSCAN_EXE"
    version_args = ("--version",)
    database = "kofam"

    def build_command(
        self,
        proteins: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        db: str | os.PathLike[str] | None = None,
        profile: str | os.PathLike[str] | None = None,
        ko_list: str | os.PathLike[str] | None = None,
        evalue: float = 1e-5,
        output_format: str = "mapper",
        threads: int | None = None,
        tmp_dir: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for annotating a protein FASTA.

        Parameters
        ----------
        proteins
            Protein FASTA, positional and last.
        output
            Result table (``-o``).
        db
            KofamScan database directory. When given (or resolvable),
            ``profile`` defaults to ``<db>/profiles/prokaryote.hal`` and
            ``ko_list`` to ``<db>/ko_list``.
        profile, ko_list
            Explicit overrides for the two paths KofamScan actually needs.
        evalue
            E-value threshold.
        output_format
            ``"mapper"`` (default) gives two columns, gene and KO, which is the
            form the reader expects. ``"detail"`` and ``"detail-tsv"`` give the
            full per-hit table.
        """
        directory = self.resolve_database(db, required=False)
        profile_path = profile
        ko_list_path = ko_list
        if directory is not None:
            if profile_path is None:
                profile_path = Path(directory) / "profiles" / "prokaryote.hal"
            if ko_list_path is None:
                ko_list_path = Path(directory) / "ko_list"

        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-o": Path(output),
                    "--cpu": threads if threads is not None else settings.n_jobs,
                    "--e-value": evalue,
                    "--profile": profile_path,
                    "--ko-list": ko_list_path,
                    "-f": output_format,
                    "--tmp-dir": tmp_dir,
                    **extra,
                }
            ),
            str(proteins),
        ]

    def annotate(
        self,
        proteins: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Assign KO identifiers, declaring ``output``."""
        argv = self.build_command(proteins, output, **kwargs)
        return self.run(
            argv,
            inputs=[proteins],
            outputs=[output],
            log_name=f"kofamscan_{Path(proteins).stem}",
        )


class GenomadRunner(ToolRunner):
    """geNomad plasmid and virus identification.

    ``end-to-end`` takes three positional arguments in order: the input FASTA,
    the output directory, and the database directory.
    """

    exe_name = "genomad"
    exe_env_var = "GENOMAD_EXE"
    version_args = ("--version",)
    database = "genomad"

    def build_command(
        self,
        sequences: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        db: str | os.PathLike[str] | None = None,
        cleanup: bool = True,
        threads: int | None = None,
        splits: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for an end-to-end geNomad run.

        Raises
        ------
        DatabaseNotFoundError
            geNomad takes its database as a positional argument, so unlike the
            other adapters it cannot fall back to the tool's own default.
        """
        database = self.resolve_database(db, required=True)
        return [
            self.require_executable(),
            "end-to-end",
            *self.build_args(
                flags={
                    "--cleanup": cleanup,
                    "--threads": threads if threads is not None else settings.n_jobs,
                    "--splits": splits,
                    **extra,
                }
            ),
            str(sequences),
            str(Path(output_dir)),
            str(database),
        ]

    def detect(
        self,
        sequences: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Run geNomad, declaring the summary directory as the output."""
        argv = self.build_command(sequences, output_dir, **kwargs)
        stem = Path(sequences).stem
        return self.run(
            argv,
            inputs=[sequences],
            outputs=[Path(output_dir) / f"{stem}_summary"],
            log_name=f"genomad_{stem}",
        )


class MmseqsRunner(ToolRunner):
    """MMseqs2 sequence clustering.

    ``easy-cluster`` is used rather than the multi-step ``createdb``/
    ``cluster``/``createtsv`` sequence: it produces the representative FASTA
    and the cluster membership table in one call, which is all the pipeline
    needs.
    """

    exe_name = "mmseqs"
    exe_env_var = "MMSEQS_EXE"
    version_args = ("version",)

    def build_search_command(
        self,
        query: str | os.PathLike[str],
        target: str | os.PathLike[str],
        output: str | os.PathLike[str],
        tmp_dir: str | os.PathLike[str],
        *,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Build ``easy-search`` against a caller-supplied reference FASTA/database.

        Output is the standard twelve-column BLAST tabular alignment table;
        reference identifiers must be joined to annotation metadata separately.
        """
        return [
            self.require_executable(),
            "easy-search",
            str(query),
            str(target),
            str(output),
            str(tmp_dir),
            *self.build_args(
                flags={
                    "--threads": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def search(
        self,
        query: str | os.PathLike[str],
        target: str | os.PathLike[str],
        output: str | os.PathLike[str],
        tmp_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Search reference sequences and record both query and reference inputs."""
        return self.run(
            self.build_search_command(query, target, output, tmp_dir, **kwargs),
            inputs=[query, target],
            outputs=[output],
            operation="external.mmseqs.search",
        )

    def build_command(
        self,
        sequences: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        tmp_dir: str | os.PathLike[str],
        *,
        min_seq_id: float = 0.8,
        coverage: float = 0.9,
        cov_mode: int | None = None,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for clustering a protein FASTA.

        Parameters
        ----------
        min_seq_id
            Minimum sequence identity to cluster together.
        coverage
            Minimum alignment coverage.
        tmp_dir
            Scratch directory. MMseqs2 requires one and writes a lot into it.
        """
        return [
            self.require_executable(),
            "easy-cluster",
            str(sequences),
            str(Path(output_prefix)),
            str(Path(tmp_dir)),
            *self.build_args(
                flags={
                    "--min-seq-id": min_seq_id,
                    "-c": coverage,
                    "--cov-mode": cov_mode,
                    "--threads": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def cluster(
        self,
        sequences: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        tmp_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Cluster sequences, declaring the representative FASTA as the output."""
        argv = self.build_command(sequences, output_prefix, tmp_dir, **kwargs)
        return self.run(
            argv,
            inputs=[sequences],
            outputs=[Path(f"{output_prefix}_rep_seq.fasta")],
            log_name=f"mmseqs_{Path(sequences).stem}",
        )


#: Functional, mobile-element and clustering adapters, keyed by tool name.
FUNCTIONAL_RUNNERS: dict[str, type[ToolRunner]] = {
    "humann": HumannRunner,
    "kofamscan": KofamScanRunner,
    "genomad": GenomadRunner,
    "mmseqs": MmseqsRunner,
}
