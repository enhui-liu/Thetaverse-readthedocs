"""Reader for KEGG Orthology assignments.

``read_kofamscan``
    KofamScan assigns KEGG Orthology identifiers, which are what pathway- and
    module-level reconstruction needs. The COG categories eggNOG reports cannot
    support that.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterator, Sequence
from pathlib import Path

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._shared import long_to_tdata

__all__ = [
    "read_kofamscan",
    "read_kofamscan_chunked",
]

_logger = get_logger(__name__)

_KO_RE = re.compile(r"^K\d{5}$")


def _kofamscan_files(path: str | os.PathLike[str], pattern: str) -> tuple[Path, list[Path]]:
    """Resolve a KofamScan file or per-sample result directory."""
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"kofamscan: no such file or directory: {source}")
    if source.is_file():
        return source, [source]
    files = sorted(p for p in source.glob(pattern) if p.is_file())
    if not files:
        files = sorted(p for p in source.glob("*.tsv") if p.is_file())
    if not files:
        raise FileNotFoundError(f"kofamscan: no result file found in {source} matching {pattern!r}")
    return source, files


def _parse_kofamscan_line(line: str) -> tuple[str, str] | None:
    """Parse one mapper/detail line, returning ``(gene, KO)`` when present."""
    stripped = line.strip()
    if not stripped or stripped.startswith("#"):
        return None
    if stripped.startswith("*"):
        stripped = stripped[1:].strip()
    fields = [field.strip() for field in stripped.split("\t") if field.strip()]
    if len(fields) < 2:
        return None
    # Mapper output is gene/KO; detail output has additional columns. Looking
    # for the first exact KO token handles both without accepting headers.
    ko_index = next((i for i, field in enumerate(fields) if _KO_RE.fullmatch(field)), None)
    if ko_index is None or ko_index == 0:
        return None
    gene = fields[ko_index - 1]
    if not gene or gene.lower() in {"gene", "gene_name", "query"}:
        return None
    return gene, fields[ko_index]


def read_kofamscan(
    path: str | os.PathLike[str],
    *,
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    assay_type: str = "ko",
    name: str | None = None,
    pattern: str = "*kofamscan*.tsv",
) -> ThetaData:
    """Read KofamScan output into a samples-by-KO tdata.

    Parameters
    ----------
    path
        A KofamScan result file, or a directory of per-sample results.
    sample
        Sample name for a single-file read. Defaults to the file stem with a
        ``_kofamscan`` suffix stripped.
    samples
        Full sample list, so an annotated-but-empty sample becomes an all-zero
        row.
    assay_type, name
        Metadata for the resulting tdata.
    pattern
        Glob used when ``path`` is a directory.

    Returns
    -------
    ThetaData
        Samples by KO identifier, values being the number of genes assigned.

    Raises
    ------
    FileNotFoundError
        If nothing matches.
    ParserError
        If no KO assignment could be parsed.

    Notes
    -----
    Written for the ``-f mapper`` format, which is two columns: gene, then the
    KO assigned to it. Genes with no significant hit are omitted by KofamScan
    itself, and the ``detail`` formats are also accepted — a leading ``*``
    significance marker and a header line are both tolerated.
    """
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"kofamscan: no such file or directory: {source}")

    if source.is_file():
        files = [source]
    else:
        files = sorted(p for p in source.glob(pattern) if p.is_file())
        if not files:
            files = sorted(p for p in source.glob("*.tsv") if p.is_file())
        if not files:
            raise FileNotFoundError(
                f"kofamscan: no result file found in {source} matching {pattern!r}"
            )

    rows: list[dict[str, object]] = []
    for result in files:
        sample_id = sample or _strip_marker(result, "_kofamscan")
        for line in result.read_text(encoding="utf-8", errors="replace").splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            # detail format prefixes a significance marker; mapper does not.
            if stripped.startswith("*"):
                stripped = stripped[1:].strip()
            fields = [f for f in stripped.split("\t") if f.strip()]
            if len(fields) < 2:
                continue
            gene, ko = fields[0].strip(), fields[1].strip()
            # A KO identifier is always K followed by five digits; anything else
            # is a header row or a detail-format column that is not a KO.
            if not (len(ko) == 6 and ko.startswith("K") and ko[1:].isdigit()):
                continue
            rows.append({"sample": sample_id, "ko": ko, "gene": gene})

    if not rows:
        raise ParserError(str(source), "no KO assignments were found")

    frame = pd.DataFrame(rows)
    tdata = long_to_tdata(
        frame,
        sample_col="sample",
        feature_col="ko",
        assay_type=assay_type,
        name=name or "KEGG orthology",
        samples=list(samples) if samples is not None else None,
    )
    tdata.record(
        "io.read_kofamscan",
        inputs=[str(f) for f in files],
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} KO(s)",
    )
    _logger.info(
        "kofamscan: %d assignment(s) over %d sample(s) x %d KO(s)",
        len(frame),
        tdata.n_obs,
        tdata.n_vars,
    )
    return tdata


def read_kofamscan_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    sample: str | None = None,
    pattern: str = "*kofamscan*.tsv",
) -> Iterator[pd.DataFrame]:
    """Stream KofamScan assignments as bounded ``sample``/``ko``/``gene`` blocks.

    KofamScan mapper output is irregular (detail rows contain more columns than
    mapper rows), so this reader streams lines directly instead of asking
    pandas to infer a rectangular schema. A directory is read report by
    report. The same KO may occur in later chunks and is deliberately not
    aggregated; callers can group by ``sample`` and ``ko`` before constructing
    a complete assay. Empty/unassigned reports raise :class:`ParserError` only
    after the iterator is exhausted.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source, files = _kofamscan_files(path, pattern)
    yielded = False
    global_chunk = 0
    for result in files:
        sample_id = sample or _strip_marker(result, "_kofamscan")
        block: list[dict[str, str]] = []
        try:
            handle = result.open("r", encoding="utf-8", errors="replace")
        except OSError as exc:
            raise ParserError(str(result), f"could not open KofamScan output: {exc}") from exc
        with handle:
            for line_number, line in enumerate(handle, start=1):
                parsed = _parse_kofamscan_line(line)
                if parsed is None:
                    continue
                gene, ko = parsed
                block.append({"sample": sample_id, "ko": ko, "gene": gene})
                if len(block) < chunksize:
                    continue
                global_chunk += 1
                frame = pd.DataFrame.from_records(block, columns=["sample", "ko", "gene"])
                frame.attrs.update(
                    {
                        "source": str(result),
                        "sample": sample_id,
                        "chunk": global_chunk,
                        "chunksize": chunksize,
                        "line_end": line_number,
                    }
                )
                yielded = True
                yield frame
                block = []
        if block:
            global_chunk += 1
            frame = pd.DataFrame.from_records(block, columns=["sample", "ko", "gene"])
            frame.attrs.update(
                {
                    "source": str(result),
                    "sample": sample_id,
                    "chunk": global_chunk,
                    "chunksize": chunksize,
                }
            )
            yielded = True
            yield frame
    if not yielded:
        raise ParserError(str(source), "no KO assignments were found")


def _strip_marker(path: Path, marker: str) -> str:
    """Return the file stem with a tool marker removed."""
    stem = path.stem
    return stem[: -len(marker)] if stem.endswith(marker) else stem
