"""Readers for the per-sample ARG screening tools.

ABRicate, AMRFinderPlus, DeepARG and fARGene each write one report per sample,
so these readers accept either:

*one file*
    A single sample's report. The sample name comes from ``sample=`` or the
    file stem.
*a directory*
    One report per sample. The sample name comes from each file's stem, with
    the tool's usual suffix stripped, so ``S01_abricate.tsv`` becomes ``S01``.

The tool-specific column mappings live in :data:`thetaverse.arg.ARG_TOOLS` and
are shared with :func:`~thetaverse.arg.harmonize_arg`, so a report read here and
a report harmonized there agree by construction rather than by coincidence.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData

__all__ = [
    "read_abricate",
    "read_amrfinderplus",
    "read_deeparg",
    "read_fargene",
    "read_arg_reports",
    "read_arg_reports_chunked",
]

_logger = get_logger(__name__)

Level = Literal["gene_symbol", "drug_class", "resistance_mechanism"]

#: Per-tool file globs and the suffixes stripped to recover a sample name.
_TOOL_FILES: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "abricate": (("*abricate*.tsv", "*abricate*.txt", "*.tsv"), ("_abricate", ".abricate")),
    "amrfinderplus": (
        ("*amrfinder*.tsv", "*amrfinderplus*.tsv", "*.tsv"),
        ("_amrfinderplus", "_amrfinder", ".amrfinder"),
    ),
    "deeparg": (("*.mapping.ARG", "*mapping.ARG", "*.ARG"), (".mapping", "_deeparg")),
    "rgi": (("*rgi*.txt", "*rgi*.tsv", "*.txt"), ("_rgi", ".rgi")),
}


def _sample_from_filename(path: Path, tool: str) -> str:
    """Recover a sample name from a per-sample report filename."""
    name = path.name
    # DeepARG writes "<sample>.mapping.ARG"; strip the whole compound suffix.
    for suffix in (".mapping.ARG", ".mapping.potential.ARG"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    else:
        name = path.stem
    for marker in _TOOL_FILES.get(tool, ((), ()))[1]:
        if name.endswith(marker):
            name = name[: -len(marker)]
    return re.sub(r"[._-]+$", "", name) or path.stem


def read_arg_reports(
    path: str | os.PathLike[str],
    *,
    tool: str,
    level: Level = "gene_symbol",
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    min_identity: float | None = None,
    min_coverage: float | None = None,
    assay_type: str = "arg",
    name: str | None = None,
    pattern: str | None = None,
) -> ThetaData:
    """Read one ARG tool's reports into a samples-by-ARG tdata.

    Parameters
    ----------
    path
        A single report, or a directory of per-sample reports.
    tool
        Which tool wrote them: ``"abricate"``, ``"amrfinderplus"``,
        ``"deeparg"`` or ``"rgi"``.
    level
        Feature axis. ``"gene_symbol"`` (default), ``"drug_class"`` or
        ``"resistance_mechanism"``.
    sample
        Sample name for a single-file read. Defaults to the file stem.
    samples
        Full sample list, so a screened-but-empty sample becomes an all-zero
        row rather than being absent.
    min_identity, min_coverage
        Drop hits below these thresholds. A hit whose value is missing is also
        dropped — DeepARG reports no coverage at all, so ``min_coverage``
        removes it entirely.
    assay_type, name
        Metadata for the resulting tdata.
    pattern
        Glob overriding the tool's default file patterns when reading a
        directory.

    Returns
    -------
    ThetaData
        Samples by ARG feature, with ``var`` carrying the reference database,
        the drug class and which tool called each feature.

    Raises
    ------
    ValidationError
        If ``tool`` is unknown, or nothing survives the filters.
    FileNotFoundError
        If ``path`` does not exist, or a directory holds no matching report.

    Examples
    --------
    >>> arg = read_arg_reports("results/arg", tool="abricate")   # doctest: +SKIP
    >>> arg.var["called_by"].unique()                            # doctest: +SKIP
    array(['abricate'], dtype=object)
    """
    from ._arg import ARG_TOOLS, arg_tdata, harmonize_arg

    if tool not in ARG_TOOLS:
        raise ValidationError(f"Unknown ARG tool {tool!r}. Available: {sorted(ARG_TOOLS)}")

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"{tool}: no such file or directory: {source}")

    if source.is_file():
        reports = {sample or _sample_from_filename(source, tool): source}
    else:
        if sample is not None:
            raise ValidationError(
                f"{tool}: sample={sample!r} names a single sample, but {source} is a "
                "directory of per-sample reports. Every report would be collapsed into "
                "one row. Pass a single file, or use samples= to give the full list."
            )
        globs = (pattern,) if pattern else _TOOL_FILES.get(tool, (("*.tsv",), ()))[0]
        matches: list[Path] = []
        for glob in globs:
            matches = sorted(p for p in source.glob(glob) if p.is_file())
            if matches:
                break
        if not matches:
            raise FileNotFoundError(f"{tool}: no report found in {source}. Tried: {list(globs)}")
        reports = {_sample_from_filename(p, tool): p for p in matches}
        _logger.info("%s: reading %d per-sample report(s) from %s", tool, len(reports), source)

    frames: list[pd.DataFrame] = []
    for sample_id, report in reports.items():
        try:
            harmonized = harmonize_arg({tool: report}, sample=sample_id)
        except ValidationError as exc:
            # An empty report is a real result: that sample was screened and
            # nothing was found. Keep it as a zero row instead of failing.
            _logger.info("%s: %s has no hits (%s)", tool, report.name, exc)
            continue
        frames.append(harmonized)

    if not frames:
        raise ValidationError(
            f"{tool}: every report under {source} was empty, so no tdata can be built"
        )

    combined = pd.concat(frames, axis=0, ignore_index=True)
    wanted = list(samples) if samples is not None else sorted(reports)

    tdata = arg_tdata(
        combined,
        level=level,
        samples=wanted,
        min_identity=min_identity,
        min_coverage=min_coverage,
        assay_type=assay_type,
        name=name or f"{tool} {level.replace('_', ' ')}",
    )
    # Record the read itself. arg_tdata logs its own step, but without this the
    # reports a ThetaData was built from are nowhere in the object, which is the
    # one thing the provenance log exists to answer.
    tdata.record(
        "io.read_arg_reports",
        tool=tool,
        level=level,
        min_identity=min_identity,
        min_coverage=min_coverage,
        inputs=[str(p) for p in reports.values()],
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} feature(s) from {len(reports)} report(s)",
    )
    return tdata


def read_arg_reports_chunked(
    path: str | os.PathLike[str],
    *,
    tool: str,
    chunksize: int = 100_000,
    sample: str | None = None,
    min_identity: float | None = None,
    min_coverage: float | None = None,
    pattern: str | None = None,
) -> Iterator[pd.DataFrame]:
    """Stream canonical hAMRonization rows from one or more ARG reports.

    Each yielded frame is a bounded row block with the same columns as
    :func:`~thetaverse.arg.harmonize_arg`. A directory is visited report by
    report, while a file is read with ``pandas.read_csv(chunksize=...)``; no
    complete hit table is assembled in memory. The iterator is intentionally a
    *row* stream rather than a feature-block ``ThetaData`` stream because the
    same ARG can occur in later reports/chunks and must be aggregated by the
    caller (or by :func:`read_arg_reports`) before pivoting.

    ``min_identity`` and ``min_coverage`` use the same missing-values-fail
    policy as :func:`read_arg_reports`. Empty reports are skipped; if every
    report is empty or all rows fail the thresholds, iteration raises
    :class:`~thetaverse.core.exceptions.ValidationError`.
    """
    from ._arg import ARG_TOOLS, harmonize_arg

    if tool not in ARG_TOOLS:
        raise ValidationError(f"Unknown ARG tool {tool!r}. Available: {sorted(ARG_TOOLS)}")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    for label, value in (("min_identity", min_identity), ("min_coverage", min_coverage)):
        if value is None:
            continue
        try:
            finite = np.isfinite(float(value))
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"{label} must be a finite number") from exc
        if not finite:
            raise ValidationError(f"{label} must be finite")

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"{tool}: no such file or directory: {source}")
    if source.is_file():
        reports = [(sample or _sample_from_filename(source, tool), source)]
    else:
        if sample is not None:
            raise ValidationError(
                f"{tool}: sample={sample!r} names a single sample, but {source} is a directory"
            )
        globs = (pattern,) if pattern else _TOOL_FILES.get(tool, (("*.tsv",), ()))[0]
        matches: list[Path] = []
        for glob in globs:
            matches = sorted(p for p in source.glob(glob) if p.is_file())
            if matches:
                break
        if not matches:
            raise FileNotFoundError(f"{tool}: no report found in {source}. Tried: {list(globs)}")
        reports = [(_sample_from_filename(report, tool), report) for report in matches]

    yielded = False
    for sample_id, report in reports:
        try:
            reader = pd.read_csv(report, sep="\t", dtype=str, chunksize=chunksize)
        except Exception as exc:
            raise ParserError(str(report), f"pandas could not stream it: {exc}") from exc
        for chunk_number, raw in enumerate(reader, start=1):
            if raw.empty:
                continue
            try:
                harmonized = harmonize_arg({tool: raw}, sample=sample_id)
            except ValidationError:
                continue
            for threshold, column in (
                (min_identity, "sequence_identity"),
                (min_coverage, "coverage_percentage"),
            ):
                if threshold is not None:
                    values = pd.to_numeric(harmonized[column], errors="coerce")
                    harmonized = harmonized.loc[values >= float(threshold)].copy()
            if harmonized.empty:
                continue
            harmonized.attrs.update(
                {
                    "source": str(report),
                    "tool": tool,
                    "sample": sample_id,
                    "chunk": chunk_number,
                    "chunksize": chunksize,
                }
            )
            yielded = True
            yield harmonized
    if not yielded:
        raise ValidationError(
            f"{tool}: every report was empty or all rows failed the requested thresholds"
        )


def read_abricate(path: str | os.PathLike[str], **kwargs) -> ThetaData:
    """Read ABRicate reports into a samples-by-ARG tdata.

    ABRicate's report carries ``GENE``, ``%IDENTITY``, ``%COVERAGE``,
    ``DATABASE``, ``ACCESSION``, ``PRODUCT`` and ``RESISTANCE``. See
    :func:`read_arg_reports` for the full parameter list.
    """
    kwargs.setdefault("assay_type", "arg")
    return read_arg_reports(path, tool="abricate", **kwargs)


def read_amrfinderplus(path: str | os.PathLike[str], **kwargs) -> ThetaData:
    """Read AMRFinderPlus reports into a samples-by-ARG tdata.

    AMRFinderPlus reports ``Gene symbol``, ``Class`` and ``Subclass``, plus
    resistance point mutations that alignment-only tools cannot find. See
    :func:`read_arg_reports` for the full parameter list.
    """
    kwargs.setdefault("assay_type", "arg")
    return read_arg_reports(path, tool="amrfinderplus", **kwargs)


def read_deeparg(path: str | os.PathLike[str], **kwargs) -> ThetaData:
    """Read DeepARG ``.mapping.ARG`` reports into a samples-by-ARG tdata.

    DeepARG reports no coverage, so passing ``min_coverage`` removes every hit.
    Its identity is rescaled from a fraction to a percentage where needed. See
    :func:`read_arg_reports` for the full parameter list.
    """
    kwargs.setdefault("assay_type", "arg")
    return read_arg_reports(path, tool="deeparg", **kwargs)


def read_fargene(
    path: str | os.PathLike[str],
    *,
    model: str | None = None,
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    assay_type: str = "arg",
    name: str | None = None,
) -> ThetaData:
    """Read fARGene results into a samples-by-metric tdata.

    fARGene is unlike the other ARG tools: one run targets one resistance-class
    HMM and writes a ``results_summary.txt`` of *counts* — predicted genes,
    retrieved contigs — rather than a per-hit table. There is no gene-level
    table to pivot, so the feature axis is the summary metric and the value is
    its count.

    A full screen means one run per HMM model, so pass ``model`` to label which
    one this call is reading; the metric names are then prefixed with it and
    several models can be merged with
    :func:`~thetaverse.integrate.merge_tdata`.

    Parameters
    ----------
    path
        A ``results_summary.txt``, or a directory containing one (searched
        recursively, since fARGene nests output under its own run directory).
    model
        HMM model this run used, e.g. ``"class_a"``. Prefixed onto each metric
        name so a merge across models stays unambiguous.
    sample
        Sample name. Defaults to the run directory's name.
    samples
        Full sample list, so a screened-but-empty sample is an all-zero row.
    assay_type, name
        Metadata for the resulting tdata.

    Returns
    -------
    ThetaData
        Samples by summary metric, values being counts.

    Raises
    ------
    FileNotFoundError
        If no ``results_summary.txt`` is found.
    ParserError
        If the summary holds no parseable counts.
    """
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"fargene: no such file or directory: {source}")

    if source.is_file():
        summaries = [source]
    else:
        summaries = sorted(source.rglob("results_summary.txt"))
        if not summaries:
            raise FileNotFoundError(f"fargene: no results_summary.txt found under {source}")

    rows: list[dict[str, object]] = []
    for summary in summaries:
        # fARGene nests as <run>/results_summary.txt, so the run directory is
        # the sample unless the caller says otherwise.
        sample_id = sample or (summary.parent.name if summary.parent != source else source.name)
        text = summary.read_text(encoding="utf-8", errors="replace")
        found = False
        for line in text.splitlines():
            # Lines look like "Number of predicted genes: 12" or
            # "<model>\t<count>"; accept both shapes.
            match = re.search(r"(?P<label>[\w .+-]+?)\s*[:\t]\s*(?P<count>\d+)\s*$", line)
            if not match:
                continue
            label = match.group("label").strip()
            if not label:
                continue
            rows.append(
                {
                    "sample": sample_id,
                    "metric": f"{model}:{label}" if model else label,
                    "count": float(match.group("count")),
                }
            )
            found = True
        if not found:
            _logger.info("fargene: %s held no parseable counts", summary)

    if not rows:
        raise ParserError(str(source), "no predicted-gene counts could be parsed")

    from ..io._shared import long_to_tdata

    frame = pd.DataFrame(rows)
    tdata = long_to_tdata(
        frame,
        sample_col="sample",
        feature_col="metric",
        value_col="count",
        assay_type=assay_type,
        name=name or (f"fargene {model}" if model else "fargene summary"),
        samples=list(samples) if samples is not None else None,
    )
    tdata.record(
        "io.read_fargene",
        model=model,
        inputs=[str(s) for s in summaries],
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} metric(s)",
    )
    return tdata
