"""Adapters for antimicrobial-resistance gene detection and harmonization.

Five ARG callers, and the two tools that reconcile them.

The callers disagree by construction. ABRicate does nucleotide alignment
against a choice of databases; AMRFinderPlus uses NCBI's curated hierarchy and
also reports resistance point mutations; DeepARG is a deep-learning classifier
that finds remote homologues alignment misses; fARGene uses HMMs targeted at
specific resistance classes; RGI (in :mod:`thetaverse.external._tools`) uses
CARD's ontology. They report different genes, in different schemas, with
different names for the same drug.

``HamronizeRunner`` converts any of their outputs into the hAMRonization common
schema, and ``ArgNormRunner`` maps the gene and drug names onto the ARO and
CARD ontologies so results from different tools are actually comparable rather
than merely side by side.

For merging harmonized reports without the executables installed, see
:func:`thetaverse.arg.harmonize_arg`.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from ..core.config import settings
from ._runner import CommandResult, ToolRunner

__all__ = [
    "AbricateRunner",
    "AmrFinderPlusRunner",
    "DeepArgRunner",
    "FargeneRunner",
    "HamronizeRunner",
    "ArgNormRunner",
    "ARG_RUNNERS",
]


class AbricateRunner(ToolRunner):
    """ABRicate mass screening for resistance and virulence genes.

    Aligns nucleotide sequences against a bundled database (``ncbi``, ``card``,
    ``resfinder``, ``vfdb``, ``plasmidfinder``, ...). Writes a tab-separated
    report to standard output, which this runner captures.
    """

    exe_name = "abricate"
    exe_env_var = "ABRICATE_EXE"
    version_args = ("--version",)
    database = "abricate"

    def build_command(
        self,
        assembly: str | os.PathLike[str],
        *,
        db: str = "ncbi",
        datadir: str | os.PathLike[str] | None = None,
        minid: float | None = None,
        mincov: float | None = None,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for screening one assembly.

        Notes
        -----
        ABRicate writes its report to stdout. The argv therefore contains no
        output path; :meth:`screen` captures stdout and writes it.
        """
        directory = self.resolve_database(datadir, required=False)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "--db": db,
                    "--datadir": directory,
                    "--minid": minid,
                    "--mincov": mincov,
                    "--threads": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
            str(assembly),
        ]

    def screen(
        self,
        assembly: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Screen one assembly, writing the captured report to ``output``."""
        argv = self.build_command(assembly, **kwargs)
        destination = Path(output)
        result = self.run(
            argv,
            inputs=[assembly],
            outputs=[destination],
            log_name=f"abricate_{Path(assembly).stem}",
        )
        # The report arrives on stdout; persist it on any real success,
        # including empty stdout. A tool that finds
        # nothing legitimately prints only a header, or nothing at all; leaving
        # the declared output absent would make a downstream reader raise
        # FileNotFoundError and would make resume re-run the step forever.
        if not result.dry_run and not result.skipped and result.ok:
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(result.stdout, encoding="utf-8")
        return result


class AmrFinderPlusRunner(ToolRunner):
    """NCBI AMRFinderPlus.

    Detects resistance genes and, with ``--organism``, resistance-conferring
    point mutations — which the alignment-only tools cannot find at all.
    """

    exe_name = "amrfinder"
    exe_env_var = "AMRFINDERPLUS_EXE"
    version_args = ("--version",)
    database = "amrfinderplus"

    def build_command(
        self,
        sequences: str | os.PathLike[str],
        *,
        input_type: str = "nucleotide",
        organism: str | None = None,
        db: str | os.PathLike[str] | None = None,
        mutation_output: str | os.PathLike[str] | None = None,
        ident_min: float | None = None,
        coverage_min: float | None = None,
        plus: bool = False,
        threads: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for one AMRFinderPlus run.

        Parameters
        ----------
        input_type
            ``"nucleotide"`` (``-n``) or ``"protein"`` (``-p``).
        organism
            Enables organism-specific screening, including point mutations.
        mutation_output
            Where to write the point-mutation report (``--mutation_all``).
            Only meaningful together with ``organism``.
        plus
            Include the "plus" set of stress, biocide and virulence genes.
        """
        if input_type not in {"nucleotide", "protein"}:
            from ..core.exceptions import ValidationError

            raise ValidationError(
                f"input_type must be 'nucleotide' or 'protein', got {input_type!r}"
            )
        database = self.resolve_database(db, required=False)
        flag = "-n" if input_type == "nucleotide" else "-p"
        return [
            self.require_executable(),
            flag,
            str(sequences),
            *self.build_args(
                flags={
                    "--organism": organism,
                    "--database": database,
                    "--mutation_all": mutation_output,
                    "--ident_min": ident_min,
                    "--coverage_min": coverage_min,
                    "--plus": plus,
                    "--threads": threads if threads is not None else settings.n_jobs,
                    **extra,
                }
            ),
        ]

    def screen(
        self,
        sequences: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Screen sequences, writing the captured report to ``output``."""
        argv = self.build_command(sequences, **kwargs)
        destination = Path(output)
        result = self.run(
            argv,
            inputs=[sequences],
            outputs=[destination],
            log_name=f"amrfinderplus_{Path(sequences).stem}",
        )
        # Write on any real success, including empty stdout. A tool that finds
        # nothing legitimately prints only a header, or nothing at all; leaving
        # the declared output absent would make a downstream reader raise
        # FileNotFoundError and would make resume re-run the step forever.
        if not result.dry_run and not result.skipped and result.ok:
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(result.stdout, encoding="utf-8")
        return result


class DeepArgRunner(ToolRunner):
    """DeepARG deep-learning ARG prediction.

    Finds remote homologues that alignment-based screening misses, at the cost
    of a higher false-positive rate — which is the reason to run it alongside
    the others rather than instead of them.
    """

    exe_name = "deeparg"
    exe_env_var = "DEEPARG_EXE"
    version_args = ("--version",)
    database = "deeparg"

    def build_command(
        self,
        sequences: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        *,
        model: str = "LS",
        db: str | os.PathLike[str] | None = None,
        model_version: str | None = None,
        arg_alignment_identity: float | None = None,
        arg_alignment_evalue: float | None = None,
        arg_num_alignments_per_entry: int | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for one DeepARG prediction.

        Parameters
        ----------
        model
            ``"LS"`` for long gene-like sequences (assemblies, ORFs) or
            ``"SS"`` for short reads.
        """
        if model not in {"LS", "SS"}:
            from ..core.exceptions import ValidationError

            raise ValidationError(f"model must be 'LS' or 'SS', got {model!r}")
        database = self.resolve_database(db, required=False)
        return [
            self.require_executable(),
            "predict",
            *self.build_args(
                flags={
                    "-i": Path(sequences),
                    "-o": Path(output_prefix),
                    "-d": database,
                    "--model": model,
                    "--model-version": model_version,
                    "--arg-alignment-identity": arg_alignment_identity,
                    "--arg-alignment-evalue": arg_alignment_evalue,
                    "--arg-num-alignments-per-entry": arg_num_alignments_per_entry,
                    **extra,
                }
            ),
        ]

    def predict(
        self,
        sequences: str | os.PathLike[str],
        output_prefix: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Predict ARGs, declaring the ``.mapping.ARG`` report as the output."""
        argv = self.build_command(sequences, output_prefix, **kwargs)
        return self.run(
            argv,
            inputs=[sequences],
            outputs=[Path(f"{output_prefix}.mapping.ARG")],
            log_name=f"deeparg_{Path(sequences).stem}",
        )


class FargeneRunner(ToolRunner):
    """fARGene HMM-based ARG detection.

    Each run targets one resistance class via its HMM model, so a full screen
    means several runs with different ``hmm_model`` values.
    """

    exe_name = "fargene"
    exe_env_var = "FARGENE_EXE"
    version_args = ("--version",)

    #: The HMM models fARGene ships, as accepted by ``--hmm-model``.
    HMM_MODELS: tuple[str, ...] = (
        "class_a",
        "class_b_1_2",
        "class_b_3",
        "class_c",
        "class_d_1",
        "class_d_2",
        "qnr",
        "tet_efflux",
        "tet_rpg",
        "tet_enzyme",
        "erm_type_a",
        "erm_type_f",
        "mph",
    )

    def build_command(
        self,
        sequences: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        *,
        hmm_model: str = "class_a",
        threads: int | None = None,
        meta: bool = False,
        min_orf_length: int | None = None,
        score: float | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for one fARGene run against one HMM model."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-i": Path(sequences),
                    "--hmm-model": hmm_model,
                    "-o": Path(output_dir),
                    "-p": threads if threads is not None else settings.n_jobs,
                    "--meta": meta,
                    "--min-orf-length": min_orf_length,
                    "--score": score,
                    **extra,
                }
            ),
        ]

    def screen(
        self,
        sequences: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Screen sequences, declaring the results summary as the output."""
        argv = self.build_command(sequences, output_dir, **kwargs)
        return self.run(
            argv,
            inputs=[sequences],
            outputs=[Path(output_dir) / "results_summary.txt"],
            log_name=f"fargene_{Path(sequences).stem}",
        )


class HamronizeRunner(ToolRunner):
    """hAMRonization: convert an ARG tool's report into the common schema.

    Each supported tool has its own subcommand. The conversion needs the
    analysis software version and the reference database version, because those
    are fields of the harmonized record — a harmonized report that cannot say
    which database version produced a call is not reproducible.
    """

    exe_name = "hamronize"
    exe_env_var = "HAMRONIZE_EXE"
    version_args = ("--version",)

    #: Tool subcommands hAMRonization accepts.
    TOOLS: tuple[str, ...] = (
        "abricate",
        "amrfinderplus",
        "deeparg",
        "fargene",
        "rgi",
        "resfinder",
        "srax",
        "staramr",
        "csstar",
        "ariba",
        "groot",
        "kmerresistance",
        "resfams",
        "amrplusplus",
    )

    def build_command(
        self,
        tool: str,
        report: str | os.PathLike[str],
        *,
        output_format: str = "tsv",
        analysis_software_version: str | None = None,
        reference_database_version: str | None = None,
        input_file_name: str | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for harmonizing one report.

        Notes
        -----
        hAMRonization writes to stdout; :meth:`harmonize` captures it.
        """
        if tool not in self.TOOLS:
            from ..core.exceptions import ValidationError

            raise ValidationError(
                f"Unknown hAMRonization tool {tool!r}. Available: {list(self.TOOLS)}"
            )
        return [
            self.require_executable(),
            tool,
            str(report),
            *self.build_args(
                flags={
                    "--format": output_format,
                    "--analysis_software_version": analysis_software_version,
                    "--reference_database_version": reference_database_version,
                    "--input_file_name": input_file_name,
                    **extra,
                }
            ),
        ]

    def harmonize(
        self,
        tool: str,
        report: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Harmonize one report, writing the captured result to ``output``."""
        argv = self.build_command(tool, report, **kwargs)
        destination = Path(output)
        result = self.run(
            argv,
            inputs=[report],
            outputs=[destination],
            log_name=f"hamronize_{tool}",
        )
        # Write on any real success, including empty stdout. A tool that finds
        # nothing legitimately prints only a header, or nothing at all; leaving
        # the declared output absent would make a downstream reader raise
        # FileNotFoundError and would make resume re-run the step forever.
        if not result.dry_run and not result.skipped and result.ok:
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(result.stdout, encoding="utf-8")
        return result

    def build_summarize_command(
        self,
        reports: list[str | os.PathLike[str]],
        output: str | os.PathLike[str],
        *,
        output_format: str = "tsv",
        **extra: Any,
    ) -> list[str]:
        """Return the argv for combining several harmonized reports."""
        return [
            self.require_executable(),
            "summarize",
            *[str(r) for r in reports],
            *self.build_args(flags={"-t": output_format, "-o": Path(output), **extra}),
        ]

    def summarize(
        self,
        reports: list[str | os.PathLike[str]],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Combine harmonized reports into one, declaring ``output``."""
        argv = self.build_summarize_command(reports, output, **kwargs)
        return self.run(
            argv, inputs=list(reports), outputs=[output], log_name="hamronize_summarize"
        )


class ArgNormRunner(ToolRunner):
    """argNorm: map ARG hits onto the ARO and CARD drug-class ontologies.

    hAMRonization makes the *columns* agree; argNorm makes the *values* agree.
    Without it, one tool's "beta-lactam" and another's "cephalosporin" stay
    distinct strings even after harmonization, and any counting across tools is
    wrong.
    """

    exe_name = "argnorm"
    exe_env_var = "ARGNORM_EXE"
    version_args = ("--version",)

    #: Tool subcommands argNorm accepts.
    TOOLS: tuple[str, ...] = (
        "abricate",
        "amrfinderplus",
        "deeparg",
        "resfinder",
        "argsoap",
        "groot",
        "hamronization",
    )

    def build_command(
        self,
        tool: str,
        report: str | os.PathLike[str],
        output: str | os.PathLike[str],
        *,
        db: str | None = None,
        hamronized: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return the argv for normalising one report.

        Parameters
        ----------
        db
            Source database the report came from, required by argNorm for the
            tools that support several (e.g. ``"ncbi"``, ``"resfinder"``,
            ``"card"`` for ABRicate).
        hamronized
            The input is already in hAMRonization format.
        """
        if tool not in self.TOOLS:
            from ..core.exceptions import ValidationError

            raise ValidationError(f"Unknown argNorm tool {tool!r}. Available: {list(self.TOOLS)}")
        return [
            self.require_executable(),
            tool,
            *self.build_args(
                flags={
                    "-i": Path(report),
                    "-o": Path(output),
                    "--db": db,
                    "--hamronized": hamronized,
                    **extra,
                }
            ),
        ]

    def normalize(
        self,
        tool: str,
        report: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Normalise one report, declaring ``output``."""
        argv = self.build_command(tool, report, output, **kwargs)
        return self.run(argv, inputs=[report], outputs=[output], log_name=f"argnorm_{tool}")


#: ARG detection and harmonization adapters, keyed by tool name.
ARG_RUNNERS: dict[str, type[ToolRunner]] = {
    "abricate": AbricateRunner,
    "amrfinderplus": AmrFinderPlusRunner,
    "deeparg": DeepArgRunner,
    "fargene": FargeneRunner,
    "hamronize": HamronizeRunner,
    "argnorm": ArgNormRunner,
}
