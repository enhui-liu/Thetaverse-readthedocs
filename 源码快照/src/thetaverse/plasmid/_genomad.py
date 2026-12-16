"""Reader for geNomad mobile-element predictions.

geNomad identifies plasmids and viruses. Whether an ARG sits on a mobile
element changes what the ARG result means, so this is read alongside the
resistance assays rather than instead of them.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._shared import long_to_tdata, pick_column, read_delimited

__all__ = ["read_genomad", "read_genomad_chunked"]

_logger = get_logger(__name__)

MgeKind = Literal["plasmid", "virus"]


def _strip_marker(path: Path, marker: str) -> str:
    """Return the file stem with a tool marker removed."""
    stem = path.stem
    return stem[: -len(marker)] if stem.endswith(marker) else stem


def read_genomad(
    path: str | os.PathLike[str],
    *,
    kind: MgeKind = "plasmid",
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    min_score: float | None = None,
    max_fdr: float | None = None,
    assay_type: str | None = None,
    name: str | None = None,
) -> ThetaData:
    """Read geNomad summaries into a samples-by-sequence tdata.

    Parameters
    ----------
    path
        A ``*_plasmid_summary.tsv`` / ``*_virus_summary.tsv``, or any directory
        containing one — geNomad nests them under
        ``<out>/<prefix>_summary/``, which is searched recursively.
    kind
        ``"plasmid"`` (default) or ``"virus"``.
    sample
        Sample name for a single-file read. Defaults to the summary's prefix.
    samples
        Full sample list, so a screened-but-empty sample is an all-zero row.
    min_score
        Drop predictions below this ``plasmid_score``/``virus_score``.
    max_fdr
        Drop predictions above this estimated FDR, where geNomad reports one.
    assay_type
        Defaults to ``"plasmid"`` or ``"virus"`` to match ``kind``.
    name
        Assay label.

    Returns
    -------
    ThetaData
        Samples by predicted sequence, values being 1 for a prediction. ``var``
        carries the score, sequence length, topology and — for plasmids — the
        conjugation and AMR gene counts, which is what says whether a
        resistance gene is on something mobile.

    Raises
    ------
    ValidationError
        If ``kind`` is unknown, or nothing survives the filters.
    FileNotFoundError
        If no summary is found.
    """
    if kind not in {"plasmid", "virus"}:
        raise ValidationError(f"kind must be 'plasmid' or 'virus', got {kind!r}")

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"genomad: no such file or directory: {source}")

    if source.is_file():
        summaries = [source]
    else:
        summaries = sorted(source.rglob(f"*_{kind}_summary.tsv"))
        if not summaries:
            raise FileNotFoundError(f"genomad: no *_{kind}_summary.tsv found under {source}")

    frames: list[pd.DataFrame] = []
    for summary in summaries:
        sample_id = sample or _strip_marker(summary, f"_{kind}_summary")
        try:
            table = read_delimited(summary)
        except ParserError as exc:
            _logger.info("genomad: %s (%s)", summary.name, exc)
            continue
        table = table.copy()
        table["sample"] = sample_id
        frames.append(table)

    if not frames:
        raise ValidationError(f"genomad: every {kind} summary under {source} was empty")

    combined = pd.concat(frames, axis=0, ignore_index=True)

    sequence_col = pick_column(
        combined, ("seq_name", "sequence", "contig"), label="sequence column"
    )
    score_col = pick_column(
        combined, (f"{kind}_score", "score"), required=False, label="score column"
    )
    fdr_col = pick_column(combined, ("fdr",), required=False, label="fdr column")

    for threshold, column, comparison in (
        (min_score, score_col, "min"),
        (max_fdr, fdr_col, "max"),
    ):
        if threshold is None:
            continue
        if column is None:
            raise ValidationError(
                f"genomad: cannot apply the {comparison} threshold — the summary has no "
                f"{'score' if comparison == 'min' else 'fdr'} column. "
                f"Available: {[str(c) for c in combined.columns]}"
            )
        values = pd.to_numeric(combined[column], errors="coerce")
        combined = (
            combined[values >= threshold] if comparison == "min" else combined[values <= threshold]
        )

    if combined.empty:
        raise ValidationError(
            f"genomad: no {kind} prediction survives the filters "
            f"(min_score={min_score}, max_fdr={max_fdr})"
        )

    annotations = [
        c
        for c in (
            score_col,
            fdr_col,
            "length",
            "topology",
            "n_genes",
            "n_hallmarks",
            "conjugation_genes",
            "amr_genes",
            "taxonomy",
        )
        if c is not None and c in combined.columns
    ]

    tdata = long_to_tdata(
        combined,
        sample_col="sample",
        feature_col=sequence_col,
        assay_type=assay_type or kind,
        name=name or f"geNomad {kind}s",
        var_columns=annotations,
        samples=list(samples) if samples is not None else None,
    )
    tdata.record(
        "io.read_genomad",
        kind=kind,
        min_score=min_score,
        max_fdr=max_fdr,
        inputs=[str(s) for s in summaries],
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} {kind}(s)",
    )
    return tdata


_GENOMAD_NUMERIC_COLUMNS: tuple[str, ...] = (
    "length",
    "n_genes",
    "plasmid_score",
    "virus_score",
    "score",
    "fdr",
    "n_hallmarks",
    "conjugation_genes",
    "amr_genes",
    "marker_enrichment",
    "genetic_code",
)


def _coerce_genomad_numeric(frame: pd.DataFrame, source: Path) -> pd.DataFrame:
    """Coerce known geNomad metrics while rejecting malformed values."""
    result = frame.copy()
    for column in _GENOMAD_NUMERIC_COLUMNS:
        if column not in result.columns:
            continue
        raw = result[column]
        numeric = pd.to_numeric(raw, errors="coerce")
        text = raw.astype(str).str.strip().str.lower()
        missing = raw.isna() | text.isin({"", "na", "nan", "none", "null"})
        invalid = (~missing) & numeric.isna()
        if invalid.any():
            raise ParserError(str(source), f"geNomad column {column!r} contains non-numeric values")
        values = numeric.to_numpy(dtype=float, na_value=np.nan)
        finite = np.isfinite(values[~missing.to_numpy()])
        if not finite.all():
            raise ParserError(str(source), f"geNomad column {column!r} must be finite")
        if column in {"length", "n_genes", "n_hallmarks", "conjugation_genes", "amr_genes"}:
            present = values[~missing.to_numpy()]
            if (present < 0).any():
                raise ParserError(str(source), f"geNomad column {column!r} must be non-negative")
        if column in {"fdr", "plasmid_score", "virus_score", "score"}:
            present = values[~missing.to_numpy()]
            if (present < 0).any() or (present > 1).any():
                raise ParserError(str(source), f"geNomad column {column!r} must be between 0 and 1")
        result[column] = numeric
    return result


def read_genomad_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    kind: MgeKind = "plasmid",
    sample: str | None = None,
    min_score: float | None = None,
    max_fdr: float | None = None,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream geNomad prediction summaries as bounded row blocks.

    The yielded frames retain the original summary columns and add canonical
    ``sample`` and ``sequence`` columns. Score/FDR filters are applied before
    yielding, while known numeric metrics are validated and converted to
    numeric dtypes. A directory is searched recursively for the selected
    ``*_plasmid_summary.tsv`` or ``*_virus_summary.tsv`` files. Repeated
    ``sample``/``sequence`` pairs are rejected; rows that survive in different
    chunks remain visible for explicit downstream joins with ARG assays.
    """
    if kind not in {"plasmid", "virus"}:
        raise ValidationError(f"kind must be 'plasmid' or 'virus', got {kind!r}")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    for label, value in (("min_score", min_score), ("max_fdr", max_fdr)):
        if value is None:
            continue
        try:
            numeric = float(value)
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"{label} must be a finite number") from exc
        if not np.isfinite(numeric):
            raise ValidationError(f"{label} must be finite")

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"genomad: no such file or directory: {source}")
    if source.is_file():
        summaries = [source]
    else:
        summaries = sorted(source.rglob(f"*_{kind}_summary.tsv"))
        if not summaries:
            raise FileNotFoundError(f"genomad: no *_{kind}_summary.tsv found under {source}")

    yielded = False
    global_chunk = 0
    seen_pairs: set[tuple[str, str]] = set()
    for summary in summaries:
        sample_id = sample or _strip_marker(summary, f"_{kind}_summary")
        try:
            reader = pd.read_csv(summary, sep=sep, dtype=str, chunksize=chunksize)
        except Exception as exc:
            raise ParserError(str(summary), f"pandas could not stream it: {exc}") from exc

        sequence_col: str | None = None
        score_col: str | None = None
        fdr_col: str | None = None
        for chunk_number, raw in enumerate(reader, start=1):
            if raw.empty:
                continue
            if sequence_col is None:
                sequence_col = pick_column(
                    raw, ("seq_name", "sequence", "contig"), label="sequence column"
                )
                score_col = pick_column(
                    raw, (f"{kind}_score", "score"), required=False, label="score column"
                )
                fdr_col = pick_column(raw, ("fdr",), required=False, label="fdr column")
                if min_score is not None and score_col is None:
                    raise ValidationError(
                        f"genomad: cannot apply min_score — {summary.name} has no score column"
                    )
                if max_fdr is not None and fdr_col is None:
                    raise ValidationError(
                        f"genomad: cannot apply max_fdr — {summary.name} has no fdr column"
                    )
            elif sequence_col not in raw.columns:
                raise ParserError(str(summary), "geNomad columns changed between chunks")

            frame = _coerce_genomad_numeric(raw, summary)
            labels_raw = frame[sequence_col]
            labels = labels_raw.astype(str).str.strip()
            invalid_labels = labels_raw.isna() | labels.eq("") | labels.str.lower().eq("nan")
            if invalid_labels.any():
                raise ParserError(str(summary), "geNomad sequence identifiers contain empty labels")

            keep = pd.Series(True, index=frame.index)
            if min_score is not None and score_col is not None:
                keep &= pd.to_numeric(frame[score_col], errors="coerce") >= float(min_score)
            if max_fdr is not None and fdr_col is not None:
                keep &= pd.to_numeric(frame[fdr_col], errors="coerce") <= float(max_fdr)
            frame = frame.loc[keep].copy()
            labels = labels.loc[keep]
            if frame.empty:
                continue

            pairs = list(zip([sample_id] * len(labels), labels.tolist()))
            if len(set(pairs)) != len(pairs):
                raise ParserError(str(summary), "duplicate geNomad sequence identifiers in a chunk")
            duplicates = sorted(set(pairs).intersection(seen_pairs))
            if duplicates:
                raise ParserError(
                    str(summary),
                    f"duplicate geNomad sequence identifiers across chunks: {[p[1] for p in duplicates[:5]]}",
                )
            seen_pairs.update(pairs)

            if "sample" in frame.columns:
                frame["sample"] = sample_id
                sample_values = frame.pop("sample")
            else:
                sample_values = pd.Series(sample_id, index=frame.index)
            if "sequence" in frame.columns:
                frame["sequence"] = labels.to_numpy()
                sequence_values = frame.pop("sequence")
            else:
                sequence_values = pd.Series(labels.to_numpy(), index=frame.index)
            frame.insert(0, "sample", sample_values.to_numpy())
            frame.insert(1, "sequence", sequence_values.to_numpy())
            frame.attrs.update(
                {
                    "source": str(summary),
                    "sample": sample_id,
                    "kind": kind,
                    "chunk": chunk_number,
                    "global_chunk": global_chunk + 1,
                    "chunksize": chunksize,
                    "min_score": min_score,
                    "max_fdr": max_fdr,
                }
            )
            global_chunk += 1
            yielded = True
            yield frame.reset_index(drop=True)
    if not yielded:
        raise ValidationError(
            f"genomad: no {kind} prediction survives the filters "
            f"(min_score={min_score}, max_fdr={max_fdr})"
        )
