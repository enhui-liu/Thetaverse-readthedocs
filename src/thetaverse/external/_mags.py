"""Adapters for MAG *downstream* analysis (after bins exist).

Scope is intentionally narrow: quality, dereplication, coverage and ANI.
Assembly / binning adapters live in :mod:`thetaverse.external._assembly`;
annotation and strain profilers are separate families.

``Checkm2Runner``
    MAG completeness and contamination (CheckM2).
``GuncRunner``
    Chimerism / contamination screen for MAGs.
``BuscoRunner``
    Single-copy ortholog completeness.
``QuastRunner``
    Contig / assembly quality metrics (also useful on MAGs).
``DrepRunner``
    MAG dereplication.
``CovermRunner``
    Genome / contig coverage and relative abundance.
``SkaniRunner``
    Fast accurate ANI between MAGs (CLI). For FastANI without a binary, use
    :class:`~thetaverse.external.PyfastaniBridge` (``get_bridge("pyfastani")``).
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ValidationError
from ._runner import CommandResult, ToolRunner

__all__ = [
    "Checkm2Runner",
    "DrepRunner",
    "CovermRunner",
    "QuastRunner",
    "BuscoRunner",
    "GuncRunner",
    "SkaniRunner",
    "MAG_RUNNERS",
]


class Checkm2Runner(ToolRunner):
    """CheckM2 MAG quality assessment with strict report validation.

    A successful process exit is not sufficient evidence: a real run must
    create a non-empty, parseable ``quality_report.tsv`` containing finite
    completeness and contamination percentages. Dry-runs remain planning-only
    and therefore do not attempt to read an output file.
    """

    exe_name = "checkm2"
    exe_env_var = "CHECKM2_EXE"
    version_args = ("--version",)
    database = "checkm2"

    def build_command(
        self,
        input_dir: str | os.PathLike[str] = "bins",
        output_dir: str | os.PathLike[str] = "checkm2_out",
        *,
        threads: int | None = None,
        extension: str = "fa",
        database_path: str | os.PathLike[str] | None = None,
        force: bool = True,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``checkm2 predict -i BINS -o OUT``."""
        database_path = (
            database_path or self.env_overrides.get("CHECKM2DB") or os.environ.get("CHECKM2DB")
        )
        database = self.resolve_database(database_path, required=database_path is not None)
        if database is not None and database.is_dir():
            candidates = sorted(database.glob("*.dmnd"))
            if len(candidates) != 1:
                raise ValidationError(
                    "CheckM2 database directory must contain exactly one .dmnd file"
                )
            database = candidates[0]
        return [
            self.require_executable(),
            "predict",
            *self.build_args(
                flags={
                    "--input": Path(input_dir),
                    "--output-directory": Path(output_dir),
                    "--threads": threads if threads is not None else settings.n_jobs,
                    "--extension": extension,
                    "--database_path": database,
                    "--force": force,
                    **extra,
                }
            ),
        ]

    def assess(
        self,
        input_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(input_dir, output_dir, **kwargs)
        report = Path(output_dir) / "quality_report.tsv"
        result = self.run(
            argv,
            inputs=[input_dir],
            outputs=[report],
            log_name="checkm2",
            operation="external.checkm2.assess",
        )
        if result.dry_run:
            return result
        if not report.is_file():
            self.provenance[-1].notes = (
                "resume found non-file quality report"
                if result.skipped
                else "completed without declared quality report"
            )
            raise ValidationError(
                f"checkm2 completed successfully but did not create the declared quality report {report}"
            )
        try:
            from ..mag import read_mag_quality, summarize_mag_quality

            quality = read_mag_quality(report)
            summarize_mag_quality(quality)
        except Exception as exc:
            self.provenance[-1].notes = "quality report failed ThetaVerse validation"
            raise ValidationError(
                f"checkm2 wrote an invalid quality report {report}: {exc}"
            ) from exc
        result.outputs = [report]
        self.provenance[-1].outputs = [str(report)]
        return result


class DrepRunner(ToolRunner):
    """dRep MAG dereplication with strict FASTA output validation.

    A completed dRep run must produce at least one valid nucleotide FASTA in
    ``dereplicated_genomes``.  The output directory is checked after both real
    and resumed runs; dry-runs remain planning-only.
    """

    exe_name = "dRep"
    exe_aliases = ("drep",)
    exe_env_var = "DREP_EXE"
    # dRep exposes its version in the help banner but rejects --version.
    version_args = ("--help",)

    def build_command(
        self,
        genomes_list: str | os.PathLike[str] = "genomes.txt",
        output_dir: str | os.PathLike[str] = "drep_out",
        *,
        processors: int | None = None,
        completeness: int | None = 75,
        contamination: int | None = 25,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``dRep dereplicate OUT -g GENOMES``."""
        return [
            self.require_executable(),
            "dereplicate",
            str(output_dir),
            *self.build_args(
                flags={
                    "-g": Path(genomes_list),
                    "-p": processors if processors is not None else settings.n_jobs,
                    "-comp": completeness,
                    "-con": contamination,
                    **extra,
                }
            ),
        ]

    def dereplicate(
        self,
        genomes_list: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(genomes_list, output_dir, **kwargs)
        result_dir = Path(output_dir) / "dereplicated_genomes"
        result = self.run(
            argv,
            inputs=[genomes_list],
            outputs=[result_dir],
            log_name="drep",
        )
        if result.dry_run:
            return result
        self._validate_output(result_dir)
        result.outputs = [result_dir]
        self.provenance[-1].outputs = [str(result_dir)]
        return result

    def _validate_output(self, output: Path) -> None:
        """Require a non-empty directory of parseable nucleotide FASTA files."""
        if not output.is_dir():
            self.provenance[-1].notes = (
                "resume found non-directory dRep output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared dRep output directory"
            )
            raise ValidationError(
                f"dRep completed successfully but did not create the declared output directory {output}"
            )
        try:
            from ..mag import read_fasta_bins

            bins = read_fasta_bins(output, sample="drep")
            if bins.empty:
                raise ValueError("the dereplicated_genomes directory contains no FASTA records")
        except Exception as exc:
            self.provenance[-1].notes = "dRep output failed ThetaVerse FASTA validation"
            raise ValidationError(f"dRep wrote an invalid output {output}: {exc}") from exc


class CovermRunner(ToolRunner):
    """CoverM contig/genome coverage and abundance.

    A successful process exit is not sufficient evidence: real runs must write
    a non-empty, parseable CoverM table.  The declared output is checked with
    :func:`thetaverse.mag.read_coverm` after both fresh and resumed runs; dry
    runs remain planning-only and never inspect the filesystem.
    """

    exe_name = "coverm"
    exe_env_var = "COVERM_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        contigs: str | os.PathLike[str] = "contigs.fa",
        output: str | os.PathLike[str] = "coverm.tsv",
        *,
        bam_files: list[str | os.PathLike[str]] | None = None,
        coupled: list[str | os.PathLike[str]] | None = None,
        methods: str = "relative_abundance",
        threads: int | None = None,
        min_covered_fraction: float | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``coverm contig -r CONTIGS -o OUT``."""
        flags: dict[str, Any] = {
            "--reference": Path(contigs),
            "--methods": methods,
            "--threads": threads if threads is not None else settings.n_jobs,
            "--min-covered-fraction": min_covered_fraction,
            "--output-file": Path(output),
            **extra,
        }
        if bam_files:
            flags["--bam-files"] = [Path(b) for b in bam_files]
        if coupled:
            flags["--coupled"] = [Path(c) for c in coupled]
        return [self.require_executable(), "contig", *self.build_args(flags=flags)]

    def coverage(
        self,
        contigs: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(contigs, output, **kwargs)
        inputs: list[str | os.PathLike[str]] = [contigs]
        if kwargs.get("bam_files"):
            inputs.extend(kwargs["bam_files"])
        if kwargs.get("coupled"):
            inputs.extend(kwargs["coupled"])
        result = self.run(
            argv,
            inputs=inputs,
            outputs=[Path(output)],
            log_name=f"coverm_{Path(contigs).stem}",
        )
        if result.dry_run:
            return result
        self._validate_output(Path(output), kwargs.get("methods", "relative_abundance"))
        result.outputs = [Path(output)]
        self.provenance[-1].outputs = [str(Path(output))]
        return result

    def build_genome_command(
        self,
        reads_1: str | os.PathLike[str] = "R1.fq.gz",
        output: str | os.PathLike[str] = "MAG_abundance.tsv",
        *,
        reads_2: str | os.PathLike[str] | None = None,
        genome_fasta_files: list[str | os.PathLike[str]] | None = None,
        genome_fasta_directory: str | os.PathLike[str] | None = None,
        methods: str | Sequence[str] = (
            "trimmed_mean",
            "covered_fraction",
            "relative_abundance",
            "rpkm",
            "tpm",
        ),
        threads: int | None = None,
        min_read_aligned_percent: float | None = 75.0,
        min_read_percent_identity: float | None = 95.0,
        contig_end_exclusion: int | None = 0,
        trim_min: float | None = 0.10,
        trim_max: float | None = 0.90,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``coverm genome`` (MAG abundance; Anammox-style).

        Prefer ``--genome-fasta-files`` or ``--genome-fasta-directory`` for MAG
        folders. Methods may be a single string or a list (CoverM repeats
        ``-m``).
        """
        method_flags: Any = methods
        flags: dict[str, Any] = {
            "-1": Path(reads_1),
            "-2": Path(reads_2) if reads_2 is not None else None,
            "--genome-fasta-files": (
                [Path(p) for p in genome_fasta_files] if genome_fasta_files else None
            ),
            "--genome-fasta-directory": (
                Path(genome_fasta_directory) if genome_fasta_directory else None
            ),
            "-m": method_flags,
            "-o": Path(output),
            "-t": threads if threads is not None else settings.n_jobs,
            "--min-read-aligned-percent": min_read_aligned_percent,
            "--min-read-percent-identity": min_read_percent_identity,
            "--contig-end-exclusion": contig_end_exclusion,
            "--trim-min": trim_min,
            "--trim-max": trim_max,
            **extra,
        }
        return [self.require_executable(), "genome", *self.build_args(flags=flags)]

    def genome_abundance(
        self,
        reads_1: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        """Quantify MAG relative abundance with ``coverm genome``."""
        argv = self.build_genome_command(reads_1, output, **kwargs)
        inputs: list[str | os.PathLike[str]] = [reads_1]
        if kwargs.get("reads_2") is not None:
            inputs.append(kwargs["reads_2"])
        if kwargs.get("genome_fasta_files"):
            inputs.extend(kwargs["genome_fasta_files"])
        if kwargs.get("genome_fasta_directory") is not None:
            inputs.append(kwargs["genome_fasta_directory"])
        result = self.run(
            argv,
            inputs=inputs,
            outputs=[Path(output)],
            log_name="coverm_genome",
        )
        if result.dry_run:
            return result
        self._validate_output(
            Path(output),
            kwargs.get(
                "methods",
                (
                    "trimmed_mean",
                    "covered_fraction",
                    "relative_abundance",
                    "rpkm",
                    "tpm",
                ),
            ),
        )
        result.outputs = [Path(output)]
        self.provenance[-1].outputs = [str(Path(output))]
        return result

    def _validate_output(self, output: Path, methods: str | Sequence[str]) -> None:
        """Require a readable CoverM table with at least one sample/feature.

        CoverM can emit several metrics at once and the exact spelling of
        headers varies across versions.  Try the requested methods first, then
        the standard metric aliases, so a valid multi-metric table is accepted
        even when the first requested method is absent.  A parseable table with
        zero observations or variables is still rejected as an unusable result.
        """
        if not output.is_file():
            self.provenance[-1].notes = (
                "resume found non-file CoverM output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared CoverM output"
            )
            raise ValidationError(
                f"coverm completed successfully but did not create the declared output {output}"
            )

        requested: list[str] = [methods] if isinstance(methods, str) else [str(m) for m in methods]
        candidates = [
            *requested,
            "relative_abundance",
            "tpm",
            "trimmed_mean",
            "mean",
            "covered_fraction",
            "covered_bases",
            "rpkm",
        ]
        seen: set[str] = set()
        errors: list[str] = []
        try:
            from ..mag import read_coverm

            for method in candidates:
                key = method.strip().lower()
                if not key or key in seen:
                    continue
                seen.add(key)
                try:
                    tdata = read_coverm(output, method=method)
                except Exception as exc:
                    errors.append(f"{method}: {exc}")
                    continue
                if tdata.n_obs == 0 or tdata.n_vars == 0:
                    errors.append(f"{method}: empty matrix ({tdata.shape})")
                    continue
                if not self._has_numeric_values(output, method):
                    errors.append(f"{method}: no finite coverage values")
                    continue
                return
        except Exception as exc:
            errors.append(str(exc))

        self.provenance[-1].notes = "CoverM output failed ThetaVerse validation"
        detail = errors[-1] if errors else "no usable metric columns"
        raise ValidationError(f"coverm wrote an invalid output {output}: {detail}")

    @staticmethod
    def _has_numeric_values(output: Path, method: str) -> bool:
        """Return whether the selected CoverM metric contains a finite value."""
        import numpy as np

        from ..mag import read_coverm

        try:
            tdata = read_coverm(output, method=method)
        except Exception:
            return False
        values = tdata.X.to_numpy(dtype=float)
        return bool(np.isfinite(values).any())


class QuastRunner(ToolRunner):
    """QUAST assembly / MAG quality metrics.

    The declared ``report.tsv`` is validated after real and resumed runs.  A
    successful process exit without a non-empty tabular report containing a
    finite assembly metric is treated as an invalid result; dry-runs remain
    planning-only.
    """

    exe_name = "quast"
    exe_aliases = ("metaquast", "quast.py", "metaquast.py")
    exe_env_var = "QUAST_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        contigs: str | os.PathLike[str] = "contigs.fa",
        output_dir: str | os.PathLike[str] = "quast_out",
        *,
        threads: int | None = None,
        min_contig: int | None = None,
        reference: str | os.PathLike[str] | None = None,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``quast -o OUT CONTIGS``."""
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-o": Path(output_dir),
                    "-t": threads if threads is not None else settings.n_jobs,
                    "--min-contig": min_contig,
                    "-r": Path(reference) if reference is not None else None,
                    **extra,
                }
            ),
            str(contigs),
        ]

    def assess(
        self,
        contigs: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(contigs, output_dir, **kwargs)
        report = Path(output_dir) / "report.tsv"
        result = self.run(
            argv,
            inputs=[contigs],
            outputs=[report],
            log_name=f"quast_{Path(contigs).stem}",
        )
        if result.dry_run:
            return result
        self._validate_report(report)
        result.outputs = [report]
        self.provenance[-1].outputs = [str(report)]
        return result

    def _validate_report(self, report: Path) -> None:
        """Require a non-empty QUAST TSV with at least one finite metric."""
        if not report.is_file():
            self.provenance[-1].notes = (
                "resume found non-file QUAST report"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared QUAST report"
            )
            raise ValidationError(
                f"quast completed successfully but did not create the declared report {report}"
            )
        try:
            import numpy as np
            import pandas as pd

            frame = pd.read_csv(report, sep="\t")
            if frame.empty:
                raise ValueError("the report has a header but no rows")
            if frame.shape[1] < 2:
                raise ValueError("the report has no assembly metric columns")
            metrics = frame.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
            if metrics.size == 0 or not np.isfinite(metrics).any():
                raise ValueError("the report has no finite assembly metrics")
        except Exception as exc:
            self.provenance[-1].notes = "QUAST report failed ThetaVerse validation"
            raise ValidationError(f"quast wrote an invalid report {report}: {exc}") from exc


class BuscoRunner(ToolRunner):
    """BUSCO lineage completeness for MAGs / genomes.

    A completed run must contain a non-empty BUSCO ``short_summary*.txt`` with
    parseable complete, fragmented and missing percentages.  The summary is
    checked after both fresh and resumed runs; dry-runs remain planning-only.
    """

    exe_name = "busco"
    exe_env_var = "BUSCO_EXE"
    version_args = ("--version",)
    database = "busco"

    def build_command(
        self,
        input_file: str | os.PathLike[str] = "genome.fa",
        output: str = "busco_out",
        *,
        mode: str = "genome",
        lineage: str | None = None,
        out_path: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        force: bool = True,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``busco -i GENOME -o NAME -m MODE -l LINEAGE``."""
        database = self.resolve_database(None, required=False)
        return [
            self.require_executable(),
            *self.build_args(
                flags={
                    "-i": Path(input_file),
                    "-o": output,
                    "--out_path": Path(out_path) if out_path is not None else None,
                    "-m": mode,
                    "-l": lineage or database,
                    "-c": threads if threads is not None else settings.n_jobs,
                    "-f": force,
                    **extra,
                }
            ),
        ]

    def assess(
        self,
        input_file: str | os.PathLike[str],
        output: str = "busco_out",
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(input_file, output, **kwargs)
        out_path = kwargs.get("out_path")
        result_dir = Path(out_path) / output if out_path is not None else Path(output)
        result = self.run(
            argv,
            inputs=[input_file],
            outputs=[result_dir],
            log_name=f"busco_{Path(input_file).stem}",
        )
        if result.dry_run:
            return result
        self._validate_output(result_dir)
        result.outputs = [result_dir]
        self.provenance[-1].outputs = [str(result_dir)]
        return result

    def _validate_output(self, result_dir: Path) -> None:
        """Require a BUSCO short summary with finite C/F/M percentages."""
        import re

        import numpy as np

        if not result_dir.is_dir():
            self.provenance[-1].notes = (
                "resume found non-directory BUSCO output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared BUSCO output directory"
            )
            raise ValidationError(
                f"busco completed successfully but did not create the declared output directory {result_dir}"
            )
        summaries = sorted(result_dir.rglob("short_summary*.txt"))
        if not summaries:
            self.provenance[-1].notes = "BUSCO output failed ThetaVerse summary validation"
            raise ValidationError(
                f"busco wrote an invalid output {result_dir}: no short_summary*.txt found"
            )
        pattern = re.compile(
            r"C:\s*([0-9]+(?:\.[0-9]+)?)%.*?F:\s*([0-9]+(?:\.[0-9]+)?)%.*?M:\s*([0-9]+(?:\.[0-9]+)?)%"
        )
        try:
            for summary in summaries:
                text = summary.read_text(encoding="utf-8", errors="replace")
                match = pattern.search(text)
                if match is None:
                    continue
                values = [float(value) for value in match.groups()]
                if all(np.isfinite(value) and 0.0 <= value <= 100.0 for value in values):
                    return
        except (OSError, UnicodeError, ValueError) as exc:
            self.provenance[-1].notes = "BUSCO output failed ThetaVerse summary validation"
            raise ValidationError(f"busco wrote an invalid output {result_dir}: {exc}") from exc
        self.provenance[-1].notes = "BUSCO output failed ThetaVerse summary validation"
        raise ValidationError(
            f"busco wrote an invalid output {result_dir}: no finite C/F/M percentages in summaries"
        )


class GuncRunner(ToolRunner):
    """GUNC chimerism detection for MAGs with strict score-table validation.

    A completed run must contain a non-empty ``*maxCSS_level.tsv`` with genome
    identifiers and finite clade-separation scores.  The evidence check runs
    after fresh and resumed executions; dry-runs remain planning-only.
    """

    exe_name = "gunc"
    exe_env_var = "GUNC_EXE"
    version_args = ("--version",)
    database = "gunc"

    def build_command(
        self,
        input_dir: str | os.PathLike[str] = "bins",
        output_dir: str | os.PathLike[str] = "gunc_out",
        *,
        db_file: str | os.PathLike[str] | None = None,
        threads: int | None = None,
        file_suffix: str = ".fa",
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``gunc run -d BINS -o OUT -r DB``.

        GUNC uses -i for one FASTA file and -d for a genome directory.
        The Python input_dir parameter remains unchanged.
        """
        database = self.resolve_database(db_file, required=False)
        return [
            self.require_executable(),
            "run",
            *self.build_args(
                flags={
                    "-d": Path(input_dir),
                    "-o": Path(output_dir),
                    "-r": database,
                    "-t": threads if threads is not None else settings.n_jobs,
                    "--file_suffix": file_suffix,
                    **extra,
                }
            ),
        ]

    def assess(
        self,
        input_dir: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(input_dir, output_dir, **kwargs)
        result = self.run(
            argv,
            inputs=[input_dir],
            outputs=[Path(output_dir)],
            log_name="gunc",
        )
        if result.dry_run:
            return result
        self._validate_output(Path(output_dir))
        result.outputs = [Path(output_dir)]
        self.provenance[-1].outputs = [str(Path(output_dir))]
        return result

    def _validate_output(self, output_dir: Path) -> None:
        """Require a non-empty GUNC max-CSS table with finite scores."""
        if not output_dir.is_dir():
            self.provenance[-1].notes = (
                "resume found non-directory GUNC output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared GUNC output directory"
            )
            raise ValidationError(
                f"gunc completed successfully but did not create the declared output directory {output_dir}"
            )
        reports = sorted(output_dir.rglob("*maxCSS_level.tsv"))
        if not reports:
            self.provenance[-1].notes = "GUNC output failed ThetaVerse score validation"
            raise ValidationError(
                f"gunc wrote an invalid output {output_dir}: no *maxCSS_level.tsv found"
            )
        try:
            import numpy as np
            import pandas as pd

            for report in reports:
                frame = pd.read_csv(report, sep="\t")
                if frame.empty:
                    continue
                genome_col = next(
                    (column for column in frame.columns if str(column).strip().lower() == "genome"),
                    None,
                )
                score_col = next(
                    (
                        column
                        for column in frame.columns
                        if str(column).strip().lower() == "clade_separation_score"
                    ),
                    None,
                )
                if genome_col is None or score_col is None:
                    continue
                genomes = frame[genome_col].astype(str).str.strip()
                scores = pd.to_numeric(frame[score_col], errors="coerce").to_numpy(dtype=float)
                if genomes.eq("").any() or not np.isfinite(scores).all():
                    continue
                if ((scores < 0.0) | (scores > 1.0)).any():
                    continue
                return
        except (OSError, UnicodeError, ValueError, pd.errors.ParserError) as exc:
            self.provenance[-1].notes = "GUNC output failed ThetaVerse score validation"
            raise ValidationError(f"gunc wrote an invalid output {output_dir}: {exc}") from exc
        self.provenance[-1].notes = "GUNC output failed ThetaVerse score validation"
        raise ValidationError(
            f"gunc wrote an invalid output {output_dir}: no finite 0–1 clade separation scores"
        )


class SkaniRunner(ToolRunner):
    """skani fast accurate ANI for MAG comparison.

    Real and resumed runs validate the declared TSV through
    :func:`thetaverse.mag.read_ani_table`, including finite ANI values in the
    documented percentage range.  A successful exit without a usable hit is
    never reported as a completed comparison; dry-runs remain planning-only.
    """

    exe_name = "skani"
    exe_env_var = "SKANI_EXE"
    version_args = ("--version",)

    def build_command(
        self,
        query: str | os.PathLike[str] = "query.fa",
        reference: str | os.PathLike[str] = "ref.fa",
        output: str | os.PathLike[str] = "skani.tsv",
        *,
        threads: int | None = None,
        robust: bool = False,
        **extra: Any,
    ) -> list[str]:
        """Return argv for ``skani dist -q QUERY -r REF -o OUT``."""
        return [
            self.require_executable(),
            "dist",
            *self.build_args(
                flags={
                    "-q": Path(query),
                    "-r": Path(reference),
                    "-o": Path(output),
                    "-t": threads if threads is not None else settings.n_jobs,
                    "--robust": robust,
                    **extra,
                }
            ),
        ]

    def dist(
        self,
        query: str | os.PathLike[str],
        reference: str | os.PathLike[str],
        output: str | os.PathLike[str],
        **kwargs: Any,
    ) -> CommandResult:
        argv = self.build_command(query, reference, output, **kwargs)
        result = self.run(
            argv,
            inputs=[query, reference],
            outputs=[Path(output)],
            log_name=f"skani_{Path(query).stem}",
        )
        if result.dry_run:
            return result
        self._validate_output(Path(output))
        result.outputs = [Path(output)]
        self.provenance[-1].outputs = [str(Path(output))]
        return result

    def _validate_output(self, output: Path) -> None:
        """Require a non-empty ANI table with finite 0–100 percentage values."""
        if not output.is_file():
            self.provenance[-1].notes = (
                "resume found non-file skani output"
                if self.provenance[-1].notes == "skipped (resume)"
                else "completed without declared skani output"
            )
            raise ValidationError(
                f"skani completed successfully but did not create the declared output {output}"
            )
        try:
            from ..mag import read_ani_table

            table = read_ani_table(output)
            if table.empty:
                raise ValueError("the ANI table has no rows")
            if (
                table["query"].str.strip().eq("").any()
                or table["reference"].str.strip().eq("").any()
            ):
                raise ValueError("query/reference identifiers must not be empty")
            ani = table["ani"].astype(float)
            import numpy as np

            if not np.isfinite(ani.to_numpy()).all():
                raise ValueError("ANI values must be finite")
            if ((ani < 0) | (ani > 100)).any():
                raise ValueError("ANI values must be percentages in the range 0–100")
        except Exception as exc:
            self.provenance[-1].notes = "skani output failed ThetaVerse validation"
            raise ValidationError(f"skani wrote an invalid output {output}: {exc}") from exc


#: MAG downstream adapters (quality, derep, coverage, ANI).
MAG_RUNNERS: dict[str, type[ToolRunner]] = {
    "checkm2": Checkm2Runner,
    "drep": DrepRunner,
    "coverm": CovermRunner,
    "quast": QuastRunner,
    "busco": BuscoRunner,
    "gunc": GuncRunner,
    "skani": SkaniRunner,
}
