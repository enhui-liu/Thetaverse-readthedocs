"""Adapters for assembly, binning and MAG quality assessment.

These extend the upstream end of the pipeline: reads to contigs (assembly),
contigs to bins (binning), and bins to quality-assessed MAGs. They follow the
same contract as the annotation adapters in :mod:`thetaverse.external._tools` —
argument lists only, never a shell — and inherit dry-run, resume, versioning,
logging and provenance from :class:`~thetaverse.external._runner.ToolRunner`.

None of these tools has to be installed for the adapters to be useful: a runner
can build and inspect its command line, and ``dry_run=True`` reports exactly
what would execute. That makes a pipeline reviewable before it consumes a
compute allocation.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner

__all__ = [
    "MegahitRunner",
    "SpadesRunner",
    "MetabatRunner",
    "MaxbinRunner",
    "CheckmRunner",
    "Bowtie2Runner",
    "SamtoolsRunner",
    "ASSEMBLY_RUNNERS",
]


def _validate_fasta_output(runner: ToolRunner, output: Path, tool: str) -> None:
    """Require a non-empty, parseable nucleotide FASTA output."""
    if not output.is_file():
        runner.provenance[-1].notes = (
            f"resume found non-file {tool} output"
            if runner.provenance[-1].notes == "skipped (resume)"
            else f"completed without declared {tool} output"
        )
        raise ValidationError(
            f"{tool} completed successfully but did not create the declared FASTA output {output}"
        )
    try:
        from ..mag import read_fasta_bins

        bins = read_fasta_bins(output, sample=tool)
        if bins.empty:
            raise ValueError("the FASTA output contains no records")
    except Exception as exc:
        runner.provenance[-1].notes = f"{tool} output failed ThetaVerse FASTA validation"
        raise ValidationError(f"{tool} wrote an invalid FASTA output {output}: {exc}") from exc


class MegahitRunner(ToolRunner):
    """MEGAHIT metagenomic assembler.

    Memory-efficient and fast, which is usually the right default for
    metagenomes; prefer :class:`SpadesRunner` when contig quality matters more
    than resources.
    """

    exe_name = "megahit"
    exe_env_var = "MEGAHIT_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        reads_1: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        reads_2: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        min_contig_len: int = 1000,
        memory: float | None = None,
        preset: str | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for assembling one read set.

        Parameters
        ----------
        reads_1
            Forward reads, or single-end reads when ``reads_2`` is omitted.
        output_dir
            MEGAHIT output directory. It must not already exist unless
            ``--force`` is passed through ``extra``.
        reads_2
            Reverse reads for a paired run.
        threads
            Worker threads. Defaults to ``settings.n_jobs``.
        min_contig_len
            Drop contigs shorter than this.
        memory
            Fraction of machine memory to use, in ``(0, 1]``.
        preset
            MEGAHIT preset, e.g. ``"meta-sensitive"`` or ``"meta-large"``.
        """
        flags: dict[str, Any] = {
            "--out-dir": Path(output_dir),
            "--num-cpu-threads": threads if threads is not None else settings.n_jobs,
            "--min-contig-len": min_contig_len,
            "--memory": memory,
            "--presets": preset,
        }
        if reads_2 is not None:
            flags["-1"] = Path(reads_1)
            flags["-2"] = Path(reads_2)
        else:
            flags["--read"] = Path(reads_1)
        flags.update(extra)
        return [self.require_executable(), *self.build_args(flags=flags)]

    def assemble(
        self,
        reads_1: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Assemble reads, declaring ``final.contigs.fa`` as the output."""
        argv = self.build_command(reads_1, output_dir, **kwargs)
        inputs = [reads_1]
        if kwargs.get("reads_2") is not None:
            inputs.append(kwargs["reads_2"])
        output = Path(output_dir) / "final.contigs.fa"
        if not self.dry_run:
            Path(output_dir).parent.mkdir(parents=True, exist_ok=True)
        result = self.run(
            argv,
            inputs=inputs,
            outputs=[output],
            log_name=f"megahit_{Path(reads_1).stem}",
            create_output_parents=False,
        )
        if result.dry_run:
            return result
        _validate_fasta_output(self, output, "megahit")
        result.outputs = [output]
        self.provenance[-1].outputs = [str(output)]
        return result


class SpadesRunner(ToolRunner):
    """SPAdes assembler, run in ``--meta`` mode by default."""

    exe_name = "spades.py"
    exe_aliases = ("spades", "metaspades.py")
    exe_env_var = "SPADES_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        reads_1: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        reads_2: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        memory_gb: int | None = None,
        meta: bool = True,
        only_assembler: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for a SPAdes run."""
        flags: dict[str, Any] = {
            "-o": Path(output_dir),
            "--threads": threads if threads is not None else settings.n_jobs,
            "--memory": memory_gb,
            "--meta": meta,
            "--only-assembler": only_assembler,
        }
        if reads_2 is not None:
            flags["-1"] = Path(reads_1)
            flags["-2"] = Path(reads_2)
        else:
            flags["-s"] = Path(reads_1)
        flags.update(extra)
        return [self.require_executable(), *self.build_args(flags=flags)]

    def assemble(
        self,
        reads_1: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Assemble reads, declaring ``contigs.fasta`` as the output."""
        argv = self.build_command(reads_1, output_dir, **kwargs)
        inputs = [reads_1]
        if kwargs.get("reads_2") is not None:
            inputs.append(kwargs["reads_2"])
        output = Path(output_dir) / "contigs.fasta"
        result = self.run(
            argv,
            inputs=inputs,
            outputs=[output],
            log_name=f"spades_{Path(reads_1).stem}",
        )
        if result.dry_run:
            return result
        _validate_fasta_output(self, output, "spades")
        result.outputs = [output]
        self.provenance[-1].outputs = [str(output)]
        return result


class Bowtie2Runner(ToolRunner):
    """Bowtie2 read alignment, used to produce the coverage binning needs."""

    exe_name = "bowtie2"
    exe_env_var = "BOWTIE2_EXE"
    version_args = ("--version",)

    def build_index_command(
        self, contigs: str | os.PathLike[str], index_prefix: str | os.PathLike[str], **extra: Any
    ) -> list[str]:
        """Return the argv for ``bowtie2-build``."""
        from ._runner import which

        builder = which("bowtie2-build", env_var="BOWTIE2_BUILD_EXE")
        if builder is None and self.dry_run:
            builder = "bowtie2-build"
        if builder is None:
            from ..core.exceptions import ExecutableNotFoundError

            raise ExecutableNotFoundError(
                "bowtie2-build", candidates=["bowtie2-build"], env_var="BOWTIE2_BUILD_EXE"
            )
        return [builder, *self.build_args(flags=extra), str(contigs), str(index_prefix)]

    def build_command(
        self,
        index_prefix: str | os.PathLike[str],
        reads_1: str | os.PathLike[str],
        output_sam: str | os.PathLike[str],
        *,
        reads_2: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for aligning reads against an index."""
        flags: dict[str, Any] = {
            "-x": str(index_prefix),
            "-S": Path(output_sam),
            "--threads": threads if threads is not None else settings.n_jobs,
        }
        if reads_2 is not None:
            flags["-1"] = Path(reads_1)
            flags["-2"] = Path(reads_2)
        else:
            flags["-U"] = Path(reads_1)
        flags.update(extra)
        return [self.require_executable(), *self.build_args(flags=flags)]

    def build_host_filter_command(
        self,
        index_prefix: str | os.PathLike[str],
        reads_1: str | os.PathLike[str],
        output_sam: str | os.PathLike[str],
        *,
        reads_2: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        mode: str = "local",
        sensitivity: str = "sensitive",
    ) -> list[str]:
        """Align to a host reference, retaining unmapped records and mixed pairs.

        This produces SAM for subsequent flag-based filtering, not filtered
        FASTQ. ``--un-conc`` alone is not a both-mates-unmapped filter.
        """
        if mode not in {"local", "end-to-end"}:
            raise ValueError("mode must be 'local' or 'end-to-end'")
        if sensitivity not in {"very-fast", "fast", "sensitive", "very-sensitive"}:
            raise ValueError("invalid Bowtie 2 sensitivity preset")
        threads = _worker_count(threads)
        preset = f"--{sensitivity}" + ("-local" if mode == "local" else "")
        return self.build_command(
            index_prefix,
            reads_1,
            output_sam,
            reads_2=reads_2,
            threads=threads,
            **{preset: True},
        )


def _worker_count(threads: int | None) -> int:
    value = settings.n_jobs if threads is None else threads
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError("threads must be a positive integer")
    return value


class SamtoolsRunner(ToolRunner):
    """samtools, for turning alignments into the sorted BAM binners expect."""

    exe_name = "samtools"
    exe_env_var = "SAMTOOLS_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        input_path: str | os.PathLike[str],
        output_bam: str | os.PathLike[str],
        *,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for ``samtools sort``.

        Sorting is what this pipeline uses samtools for, so it is the runner's
        default command and keeps every adapter's ``build_command`` uniform.
        """
        return [
            self.require_executable(),
            "sort",
            *self.build_args(
                flags={
                    "-o": Path(output_bam),
                    "-@": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
            str(input_path),
        ]

    #: Explicit alias for :meth:`build_command`, for call sites that want the
    #: subcommand named at the point of use.
    build_sort_command = build_command

    def build_index_command(self, bam: str | os.PathLike[str]) -> list[str]:
        """Return the argv for ``samtools index``."""
        return [self.require_executable(), "index", str(bam)]

    def build_unmapped_command(
        self,
        input_path: str | os.PathLike[str],
        output_bam: str | os.PathLike[str],
        *,
        paired: bool = False,
        threads: int | None = None,
    ) -> list[str]:
        """Select primary unmapped reads; paired mode requires both mates unmapped."""
        if not isinstance(paired, bool):
            raise ValueError("paired must be a boolean")
        return [
            self.require_executable(),
            "view",
            "-b",
            "-f",
            "12" if paired else "4",
            "-F",
            "2304",
            "-@",
            str(_worker_count(threads) - 1),
            "-o",
            str(output_bam),
            str(input_path),
        ]

    def build_name_sort_command(
        self,
        input_path: str | os.PathLike[str],
        output_bam: str | os.PathLike[str],
        *,
        threads: int | None = None,
    ) -> list[str]:
        """Group records by query name before paired FASTQ export."""
        return [
            self.require_executable(),
            "sort",
            "-n",
            "-@",
            str(_worker_count(threads) - 1),
            "-o",
            str(output_bam),
            str(input_path),
        ]

    def build_fastq_command(
        self,
        input_path: str | os.PathLike[str],
        output_1: str | os.PathLike[str],
        *,
        output_2: str | os.PathLike[str] | None = None,
        other: str | os.PathLike[str] | None = None,
        singletons: str | os.PathLike[str] | None = None,
        threads: int | None = None,
    ) -> list[str]:
        """Export name-grouped alignments; paired output keeps orphans separate.

        Paired mode requires explicit ``other`` and ``singletons`` output
        files, which should also be declared as workflow outputs.
        """
        if output_2 is not None:
            if other is None or singletons is None:
                raise ValueError("paired FASTQ export requires other and singletons paths")
            flags = {"-1": output_1, "-2": output_2, "-0": other, "-s": singletons}
        else:
            if other is not None or singletons is not None:
                raise ValueError("other and singletons require paired FASTQ output")
            flags = {"-0": output_1, "-1": os.devnull, "-2": os.devnull, "-s": os.devnull}
        outputs = [Path(p).resolve() for p in flags.values() if str(p) != os.devnull]
        if len(set(outputs)) != len(outputs) or Path(input_path).resolve() in outputs:
            raise ValueError("FASTQ outputs must be distinct from one another and the input")
        return [
            self.require_executable(),
            "fastq",
            "-n",
            "-@",
            str(_worker_count(threads) - 1),
            *self.build_args(flags=flags),
            str(input_path),
        ]

    def sort(
        self,
        input_path: str | os.PathLike[str],
        output_bam: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Sort an alignment into a BAM file."""
        argv = self.build_command(input_path, output_bam, **kwargs)
        return self.run(argv, inputs=[input_path], outputs=[output_bam], log_name="samtools_sort")


class MetabatRunner(ToolRunner):
    """MetaBAT2 metagenomic binner."""

    exe_name = "metabat2"
    exe_aliases = ("metabat",)
    exe_env_var = "METABAT_EXE"
    version_args = ("--help",)

    def build_depth_command(
        self,
        bams: list[str | os.PathLike[str]],
        depth_file: str | os.PathLike[str],
        **extra: Any,
    ) -> list[str]:
        """Return the argv for ``jgi_summarize_bam_contig_depths``."""
        from ._runner import which

        summariser = which("jgi_summarize_bam_contig_depths", env_var="JGI_SUMMARIZE_EXE")
        if summariser is None and self.dry_run:
            summariser = "jgi_summarize_bam_contig_depths"
        if summariser is None:
            from ..core.exceptions import ExecutableNotFoundError

            raise ExecutableNotFoundError(
                "jgi_summarize_bam_contig_depths",
                candidates=["jgi_summarize_bam_contig_depths"],
                env_var="JGI_SUMMARIZE_EXE",
            )
        return [
            summariser,
            *self.build_args(flags={"--outputDepth": Path(depth_file), **extra}),
            *[str(b) for b in bams],
        ]

    def build_command(
        self,
        contigs: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        depth_file: str | os.PathLike[str] | None = None,
        min_contig: int = 2500,
        threads: int | None = None,
        seed: int | None = 0,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for binning contigs.

        Parameters
        ----------
        contigs
            Assembled contigs.
        output_prefix
            Bin file prefix; MetaBAT2 writes ``<prefix>.1.fa``, ``.2.fa``, ...
        depth_file
            Coverage table from :meth:`build_depth_command`. Binning without
            coverage uses composition alone and is markedly less accurate.
        min_contig
            Minimum contig length. MetaBAT2 requires at least 1500.
        seed
            Random seed. Fixed by default so binning is reproducible.
        """
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "--inFile": Path(contigs),
                    "--outFile": Path(output_prefix),
                    "--abdFile": Path(depth_file) if depth_file is not None else None,
                    "--minContig": min_contig,
                    "--numThreads": threads if threads is not None else settings.n_jobs,
                    "--seed": seed,
                    **extra,
                }
            ),
        ]

    def bin_contigs(
        self,
        contigs: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Bin contigs, declaring the first bin as the expected output."""
        argv = self.build_command(contigs, output_prefix, **kwargs)
        output = Path(f"{output_prefix}.1.fa")
        inputs = [contigs]
        if kwargs.get("depth_file") is not None:
            inputs.append(kwargs["depth_file"])
        result = self.run(
            argv,
            inputs=inputs,
            outputs=[output],
            log_name=f"metabat2_{Path(contigs).stem}",
        )
        if result.dry_run:
            return result
        _validate_fasta_output(self, output, "metabat2")
        result.outputs = [output]
        self.provenance[-1].outputs = [str(output)]
        return result


class MaxbinRunner(ToolRunner):
    """MaxBin2 metagenomic binner, an alternative to MetaBAT2."""

    exe_name = "run_MaxBin.pl"
    exe_aliases = ("maxbin", "run_MaxBin")
    exe_env_var = "MAXBIN_EXE"
    version_args = ("-version",)

    def build_command(
        self,
        contigs: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        abundance_file: str | os.PathLike[str] | None = None,
        reads: str | os.PathLike[str] | None = None,
        min_contig_length: int = 1000,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for a MaxBin2 run."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-contig": Path(contigs),
                    "-out": Path(output_prefix),
                    "-abund": Path(abundance_file) if abundance_file is not None else None,
                    "-reads": Path(reads) if reads is not None else None,
                    "-min_contig_length": min_contig_length,
                    "-thread": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def bin_contigs(
        self,
        contigs: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Bin contigs, declaring the summary file as the expected output."""
        argv = self.build_command(contigs, output_prefix, **kwargs)
        inputs = [
            contigs,
            *[kwargs[key] for key in ("abundance_file", "reads") if kwargs.get(key) is not None],
        ]
        return self.run(
            argv,
            inputs=inputs,
            outputs=[Path(f"{output_prefix}.summary")],
            log_name=f"maxbin_{Path(contigs).stem}",
        )


class CheckmRunner(ToolRunner):
    """CheckM MAG completeness and contamination assessment.

    A completed run must produce a parseable quality table with finite
    completeness and contamination values.  This semantic check runs after
    real and resumed executions; dry-runs remain planning-only.
    """

    exe_name = "checkm"
    exe_env_var = "CHECKM_EXE"
    version_args = ("-h",)

    def build_command(
        self,
        bin_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        extension: str = "fa",
        threads: int | None = None,
        table_file: str | os.PathLike[str] | None = None,
        reduced_tree: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for ``checkm lineage_wf``.

        Parameters
        ----------
        bin_dir
            Directory of bin FASTA files.
        output_dir
            CheckM working directory.
        extension
            Bin file extension.
        table_file
            Write the results as a tab-separated table here. Strongly
            recommended: it is the only machine-readable output, and
            :func:`~thetaverse.mag.read_mag_quality` reads it.
        reduced_tree
            Use the reduced reference tree, which cuts memory from roughly
            40 GB to 16 GB at some cost in placement accuracy.
        """
        flags: dict[str, Any] = {
            "--extension": extension,
            "--threads": threads if threads is not None else settings.n_jobs,
            "--reduced_tree": reduced_tree,
        }
        if table_file is not None:
            flags["--tab_table"] = True
            flags["--file"] = Path(table_file)
        flags.update(extra)
        return [
            self.require_executable(),
            "lineage_wf",
            *self.build_args(flags=flags),
            str(bin_dir),
            str(output_dir),
        ]

    def assess(
        self,
        bin_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        table_file: str | os.PathLike[str] | None = None,
        **kwargs: Any,
    ) -> CommandResult:
        """Assess bins and validate the declared quality table."""
        table = Path(table_file) if table_file is not None else Path(output_dir) / "checkm.tsv"
        argv = self.build_command(bin_dir, output_dir, table_file=table, **kwargs)
        result = self.run(argv, inputs=[bin_dir], outputs=[table], log_name="checkm")
        if result.dry_run:
            return result
        self._validate_output(table)
        result.outputs = [table]
        self.provenance[-1].outputs = [str(table)]
        return result

    def _validate_output(self, table: Path) -> None:
        """Require a non-empty CheckM table accepted by the MAG quality screen."""
        if not table.is_file():
            self.provenance[-1].notes = (
                "resume found non-file CheckM output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared CheckM output"
            )
            raise ValidationError(
                f"checkm completed successfully but did not create the declared quality table {table}"
            )
        try:
            from ..mag import read_mag_quality, summarize_mag_quality

            quality = read_mag_quality(table)
            summarize_mag_quality(quality)
        except Exception as exc:
            self.provenance[-1].notes = "CheckM output failed ThetaVerse validation"
            raise ValidationError(f"checkm wrote an invalid output {table}: {exc}") from exc


#: Upstream adapters, keyed by tool name. Merged into
#: :data:`thetaverse.external.RUNNERS`.
ASSEMBLY_RUNNERS: dict[str, type[ToolRunner]] = {
    "megahit": MegahitRunner,
    "spades": SpadesRunner,
    "bowtie2": Bowtie2Runner,
    "samtools": SamtoolsRunner,
    "metabat2": MetabatRunner,
    "maxbin": MaxbinRunner,
    "checkm": CheckmRunner,
}
