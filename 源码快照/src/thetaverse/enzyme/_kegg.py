"""Reader for KEGG/diamond-like hit tables.

These normalize headered or headerless pipeline dumps onto the
:data:`~thetaverse.io.schemas.KEGG_HIT_COLUMNS` contract so
the analysis namespaces never depend on ad-hoc column names.
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from pathlib import Path

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..io._shared import pick_column, read_delimited, resolve_tool_output
from ..io.schemas import KEGG_HIT_COLUMNS

__all__ = [
    "read_kegg_hits",
    "read_kegg_hits_chunked",
]


def _as_path(path: str | os.PathLike[str]) -> Path:
    return Path(path).expanduser()


def _normalise_kegg_hits_frame(frame: pd.DataFrame) -> pd.DataFrame:
    """Normalize one headered or already-positioned KEGG hit block."""
    q = pick_column(frame, ("qseqid", "query", "gene", "Gene"), required=True, label="qseqid")
    p = pick_column(frame, ("pident", "pident%", "identity"), required=True, label="pident")
    qc = pick_column(
        frame, ("qcovhsp", "qcov", "qcovs", "coverage"), required=False, label="qcovhsp"
    )
    ev = pick_column(frame, ("evalue", "e_value", "E-value"), required=False, label="evalue")
    ko = pick_column(frame, ("ko", "KO", "kegg", "ortholog"), required=True, label="ko")

    out = pd.DataFrame(
        {
            "qseqid": frame[q].astype(str),
            "pident": pd.to_numeric(frame[p], errors="coerce"),
            "qcovhsp": (pd.to_numeric(frame[qc], errors="coerce") if qc is not None else 100.0),
            "evalue": frame[ev] if ev is not None else pd.NA,
            "ko": frame[ko].astype(str),
        }
    )
    # strip empty KO
    out = out.loc[out["ko"].str.len() > 0]
    return out.loc[:, list(KEGG_HIT_COLUMNS)].reset_index(drop=True)


def _resolve_kegg_hits_path(path: str | os.PathLike[str]) -> Path:
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=(
                "*kegg*.tsv",
                "*kegg*.txt",
                "KEGG_des_ko*.txt",
                "*diamond*",
                "*.m8",
                "*.m8.gz",
            ),
            label="KEGG hits",
        )
    return file_path


def _is_kegg_header(columns: pd.Index) -> bool:
    """Return whether a peeked header contains a recognizable KEGG field."""
    names = {str(column).strip().lower() for column in columns}
    return bool(names.intersection({"ko", "pident", "qseqid"}))


def read_kegg_hits(
    path: str | os.PathLike[str],
    *,
    sep: str = "\t",
) -> pd.DataFrame:
    """Load KEGG/diamond-like hits into :data:`~thetaverse.io.schemas.KEGG_HIT_COLUMNS`.

    Accepts either a headered table or a headerless ≥8-column diamond-style
    dump (qseqid, …, ko in column 8).
    """
    file_path = _resolve_kegg_hits_path(path)

    # Prefer headered if 'ko' or 'pident' present
    peek = pd.read_csv(file_path, sep=sep, nrows=2)
    if _is_kegg_header(peek.columns):
        frame = read_delimited(file_path, sep=sep)
    else:
        raw = pd.read_csv(file_path, sep=sep, header=None)
        if raw.shape[1] >= 8:
            frame = pd.DataFrame(
                {
                    "qseqid": raw.iloc[:, 0].astype(str),
                    "pident": pd.to_numeric(raw.iloc[:, 2], errors="coerce"),
                    "qcovhsp": pd.to_numeric(raw.iloc[:, 4], errors="coerce"),
                    "evalue": raw.iloc[:, 5],
                    "ko": raw.iloc[:, 7].astype(str),
                }
            )
        else:
            frame = raw
            # try rename first columns
            mapping = {
                i: name
                for i, name in enumerate(["qseqid", "pident", "qcovhsp", "evalue", "ko"])
                if i < raw.shape[1]
            }
            frame = frame.rename(columns=mapping)
    return _normalise_kegg_hits_frame(frame)


def read_kegg_hits_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream KEGG/diamond-like hits as canonical bounded-memory blocks.

    Headered tables and headerless DIAMOND dumps use the same detection and
    column mapping as :func:`read_kegg_hits`. Each yielded frame has exactly
    :data:`~thetaverse.io.schemas.KEGG_HIT_COLUMNS`; empty/invalid files fail
    with :class:`~thetaverse.core.ParserError` instead of silently yielding no
    data.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    file_path = _resolve_kegg_hits_path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"KEGG hits not found: {file_path}")
    if not file_path.is_file():
        raise FileNotFoundError(f"KEGG hits is not a file: {file_path}")

    try:
        peek = pd.read_csv(file_path, sep=sep, nrows=2)
        headered = _is_kegg_header(peek.columns)
        reader = pd.read_csv(
            file_path,
            sep=sep,
            chunksize=chunksize,
            header=0 if headered else None,
        )
    except (OSError, TypeError, ValueError) as exc:
        raise ParserError(str(file_path), f"pandas could not stream it: {exc}") from exc

    yielded = False
    try:
        for chunk_number, raw in enumerate(reader, start=1):
            if raw.empty:
                continue
            if headered:
                frame = raw
            elif raw.shape[1] >= 8:
                frame = pd.DataFrame(
                    {
                        "qseqid": raw.iloc[:, 0].astype(str),
                        "pident": pd.to_numeric(raw.iloc[:, 2], errors="coerce"),
                        "qcovhsp": pd.to_numeric(raw.iloc[:, 4], errors="coerce"),
                        "evalue": raw.iloc[:, 5],
                        "ko": raw.iloc[:, 7].astype(str),
                    }
                )
            else:
                mapping = {
                    i: name
                    for i, name in enumerate(["qseqid", "pident", "qcovhsp", "evalue", "ko"])
                    if i < raw.shape[1]
                }
                frame = raw.rename(columns=mapping)
            out = _normalise_kegg_hits_frame(frame)
            if out.empty:
                continue
            out.attrs.update(
                {"source": str(file_path), "chunk": chunk_number, "chunksize": chunksize}
            )
            yielded = True
            yield out
    except ParserError:
        raise
    except (OSError, TypeError, ValueError) as exc:
        raise ParserError(str(file_path), f"pandas could not read it incrementally: {exc}") from exc

    if not yielded:
        raise ParserError(str(file_path), "KEGG hits table is empty")
