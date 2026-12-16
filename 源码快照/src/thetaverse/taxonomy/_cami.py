"""CAMI / Bioboxes taxonomic profiling format interchange.

The format stores one or more samples as taxon abundances at several ranks.
ThetaVerse represents each ``(rank, TAXID)`` pair as one feature so taxon IDs
that appear at different ranks cannot collide.
"""

from __future__ import annotations

import gzip
import math
import os
from collections import OrderedDict
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO, cast

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.thetadata import ThetaData

__all__ = ["read_cami_profile", "read_cami_profile_chunked"]


def _open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8", newline="")
    return path.open(mode="r", encoding="utf-8", newline="")


def _metadata_key(value: str) -> str:
    return value.strip().upper().replace(" ", "")


def read_cami_profile(
    path: str | os.PathLike[str],
    *,
    normalize: bool = False,
    rank: str | None = None,
    name: str | None = None,
) -> ThetaData:
    """Read a CAMI/Bioboxes taxonomic profiling file.

    Parameters
    ----------
    path
        Plain-text or gzip-compressed CAMI profiling file.
    normalize
        Renormalize each sample and taxonomic rank to sum to one. By default,
        preserve the reported mass, including unclassified mass.
    rank
        Optionally retain one rank, case-insensitively.
    name
        Human-readable assay name. Defaults to the file stem.

    Returns
    -------
    ThetaData
        Samples by ``rank:TAXID`` features. Values are fractions, while
        ``var`` retains ``taxid``, ``rank``, ``taxpath`` and ``taxpath_name``.

    Notes
    -----
    Exact zero rows are omitted, matching OPAL's reference parser. Repeated
    rows for the same sample/rank/TAXID are summed.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"CAMI profile not found: {file_path}")
    if not file_path.is_file():
        raise ParserError(str(file_path), "expected a file")

    wanted_rank = rank.strip().lower() if rank is not None else None
    if wanted_rank == "":
        raise ParserError(str(file_path), "rank cannot be empty")

    samples: list[str] = []
    sample_headers: dict[str, dict[str, str]] = {}
    feature_metadata: OrderedDict[str, dict[str, str]] = OrderedDict()
    abundance: OrderedDict[tuple[str, str], float] = OrderedDict()
    header: dict[str, str] = {}
    pending_header: dict[str, str] = {}
    columns: dict[str, int] | None = None
    current_sample: str | None = None
    section_has_data = False

    try:
        handle = _open_text(file_path)
        with handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.rstrip("\r\n")
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue

                if line.startswith("@@"):
                    names = [_metadata_key(item) for item in line[2:].split("\t")]
                    if len(names) != len(set(names)):
                        raise ParserError(
                            str(file_path), f"duplicate data column at line {line_number}"
                        )
                    columns = {column: index for index, column in enumerate(names)}
                    required = {"TAXID", "RANK", "TAXPATH", "PERCENTAGE"}
                    missing = sorted(required - set(columns))
                    if missing:
                        raise ParserError(
                            str(file_path),
                            f"data header at line {line_number} is missing {missing}",
                        )
                    continue

                if line.startswith("@"):
                    if ":" not in line[1:]:
                        raise ParserError(
                            str(file_path), f"malformed metadata at line {line_number}"
                        )
                    metadata_name, metadata_value = line[1:].split(":", 1)
                    metadata_name = _metadata_key(metadata_name)
                    metadata_value = metadata_value.strip()
                    if not metadata_name or not metadata_value:
                        raise ParserError(str(file_path), f"empty metadata at line {line_number}")
                    if metadata_name == "SAMPLEID":
                        if metadata_value in sample_headers:
                            raise ParserError(
                                str(file_path), f"duplicate sample ID {metadata_value!r}"
                            )
                        current_sample = metadata_value
                        samples.append(metadata_value)
                        header = dict(pending_header)
                        pending_header.clear()
                        header["SAMPLEID"] = metadata_value
                        sample_headers[metadata_value] = header
                        columns = None
                        section_has_data = False
                    elif current_sample is None or section_has_data:
                        # The Bioboxes examples permit @Version before
                        # @SampleID. A metadata line after data similarly
                        # starts the next sample header.
                        current_sample = None
                        columns = None
                        section_has_data = False
                        pending_header[metadata_name] = metadata_value
                    else:
                        header[metadata_name] = metadata_value
                    continue

                if current_sample is None:
                    raise ParserError(
                        str(file_path), f"data appears before @SampleID at line {line_number}"
                    )
                if columns is None:
                    raise ParserError(
                        str(file_path),
                        f"data appears before an @@ column header at line {line_number}",
                    )
                fields = line.split("\t")
                if len(fields) <= max(columns.values()):
                    raise ParserError(str(file_path), f"short data row at line {line_number}")

                taxid = fields[columns["TAXID"]].strip()
                tax_rank = fields[columns["RANK"]].strip().lower()
                taxpath = fields[columns["TAXPATH"]].strip()
                taxpath_name = (
                    fields[columns["TAXPATHSN"]].strip() if "TAXPATHSN" in columns else ""
                )
                if not taxid or not tax_rank or not taxpath:
                    raise ParserError(
                        str(file_path),
                        f"empty TAXID, RANK or TAXPATH at line {line_number}",
                    )
                try:
                    percentage = float(fields[columns["PERCENTAGE"]])
                except ValueError as exc:
                    raise ParserError(
                        str(file_path), f"invalid PERCENTAGE at line {line_number}"
                    ) from exc
                if not math.isfinite(percentage) or percentage < 0:
                    raise ParserError(
                        str(file_path),
                        f"PERCENTAGE must be finite and non-negative at line {line_number}",
                    )
                if percentage == 0 or (wanted_rank is not None and tax_rank != wanted_rank):
                    section_has_data = True
                    continue

                feature = f"{tax_rank}:{taxid}"
                metadata = {
                    "taxid": taxid,
                    "rank": tax_rank,
                    "taxpath": taxpath,
                    "taxpath_name": taxpath_name,
                }
                previous = feature_metadata.get(feature)
                if previous is not None and previous != metadata:
                    raise ParserError(
                        str(file_path),
                        f"conflicting taxonomy metadata for {feature!r} at line {line_number}",
                    )
                feature_metadata.setdefault(feature, metadata)
                abundance_key = (current_sample, feature)
                abundance[abundance_key] = abundance.get(abundance_key, 0.0) + percentage / 100.0
                section_has_data = True
    except (OSError, UnicodeError) as exc:
        raise ParserError(str(file_path), f"could not read text: {exc}") from exc

    if not samples:
        raise ParserError(str(file_path), "no @SampleID sections found")
    for sample in samples:
        missing = sorted({"SAMPLEID", "VERSION", "RANKS"} - set(sample_headers[sample]))
        if missing:
            raise ParserError(str(file_path), f"sample {sample!r} is missing metadata {missing}")
    if not feature_metadata:
        scope = f" at rank {wanted_rank!r}" if wanted_rank is not None else ""
        raise ParserError(str(file_path), f"no positive taxon rows found{scope}")

    matrix = pd.DataFrame(
        0.0,
        index=pd.Index(samples, name="sample"),
        columns=pd.Index(feature_metadata, name="feature"),
    )
    for (sample, feature), abundance_value in abundance.items():
        matrix.loc[sample, feature] = abundance_value

    var = pd.DataFrame.from_dict(feature_metadata, orient="index").reindex(matrix.columns)
    var.index.name = "feature"
    if normalize:
        for _tax_rank, rank_features in var.groupby("rank", sort=False).groups.items():
            rank_columns = list(rank_features)
            totals = matrix.loc[:, rank_columns].sum(axis=1)
            positive = totals > 0
            matrix.loc[positive, rank_columns] = matrix.loc[positive, rank_columns].div(
                totals.loc[positive], axis=0
            )

    obs = pd.DataFrame(index=matrix.index)
    metadata_columns = {
        "VERSION": "cami_version",
        "RANKS": "cami_ranks",
        "TAXONOMYID": "cami_taxonomy_id",
        "__PROGRAM__": "cami_program",
    }
    for source, target in metadata_columns.items():
        values = [sample_headers[sample].get(source) for sample in samples]
        if any(value is not None for value in values):
            obs[target] = values

    result = ThetaData(
        matrix,
        obs=obs,
        var=var,
        assay_type="taxonomy",
        name=name or file_path.name.removesuffix(".gz"),
    )
    result.uns["cami_profile"] = {
        "format": "CAMI taxonomic profiling",
        "scale": "fraction",
        "normalized_per_rank": normalize,
        "rank_filter": wanted_rank,
    }
    result.record(
        "io.read_cami_profile",
        path=str(file_path),
        normalize=normalize,
        rank=wanted_rank,
        shape=list(result.shape),
    )
    return result


_CAMI_ROW_METADATA: tuple[str, ...] = (
    "cami_version",
    "cami_ranks",
    "cami_taxonomy_id",
    "cami_program",
)


def _iter_cami_profile_rows(
    file_path: Path, *, wanted_rank: str | None
) -> Iterator[dict[str, object]]:
    """Yield validated positive CAMI rows without accumulating a matrix."""
    samples: list[str] = []
    sample_headers: dict[str, dict[str, str]] = {}
    feature_metadata: dict[str, dict[str, str]] = {}
    pending_header: dict[str, str] = {}
    columns: dict[str, int] | None = None
    current_sample: str | None = None
    section_has_data = False
    yielded = False
    metadata_columns = {
        "VERSION": "cami_version",
        "RANKS": "cami_ranks",
        "TAXONOMYID": "cami_taxonomy_id",
        "__PROGRAM__": "cami_program",
    }

    try:
        handle = _open_text(file_path)
        with handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.rstrip("\r\n")
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                if line.startswith("@@"):
                    names = [_metadata_key(item) for item in line[2:].split("\t")]
                    if len(names) != len(set(names)):
                        raise ParserError(
                            str(file_path), f"duplicate data column at line {line_number}"
                        )
                    columns = {column: index for index, column in enumerate(names)}
                    required = {"TAXID", "RANK", "TAXPATH", "PERCENTAGE"}
                    missing = sorted(required - set(columns))
                    if missing:
                        raise ParserError(
                            str(file_path),
                            f"data header at line {line_number} is missing {missing}",
                        )
                    continue
                if line.startswith("@"):
                    if ":" not in line[1:]:
                        raise ParserError(
                            str(file_path), f"malformed metadata at line {line_number}"
                        )
                    metadata_name, metadata_value = line[1:].split(":", 1)
                    metadata_name = _metadata_key(metadata_name)
                    metadata_value = metadata_value.strip()
                    if not metadata_name or not metadata_value:
                        raise ParserError(str(file_path), f"empty metadata at line {line_number}")
                    if metadata_name == "SAMPLEID":
                        if metadata_value in sample_headers:
                            raise ParserError(
                                str(file_path), f"duplicate sample ID {metadata_value!r}"
                            )
                        current_sample = metadata_value
                        samples.append(metadata_value)
                        header = dict(pending_header)
                        pending_header.clear()
                        header["SAMPLEID"] = metadata_value
                        sample_headers[metadata_value] = header
                        columns = None
                        section_has_data = False
                    elif current_sample is None or section_has_data:
                        current_sample = None
                        columns = None
                        section_has_data = False
                        pending_header[metadata_name] = metadata_value
                    else:
                        sample_headers[current_sample][metadata_name] = metadata_value
                    continue
                if current_sample is None:
                    raise ParserError(
                        str(file_path), f"data appears before @SampleID at line {line_number}"
                    )
                if columns is None:
                    raise ParserError(
                        str(file_path),
                        f"data appears before an @@ column header at line {line_number}",
                    )
                fields = line.split("\t")
                if len(fields) <= max(columns.values()):
                    raise ParserError(str(file_path), f"short data row at line {line_number}")
                taxid = fields[columns["TAXID"]].strip()
                tax_rank = fields[columns["RANK"]].strip().lower()
                taxpath = fields[columns["TAXPATH"]].strip()
                taxpath_name = (
                    fields[columns["TAXPATHSN"]].strip() if "TAXPATHSN" in columns else ""
                )
                if not taxid or not tax_rank or not taxpath:
                    raise ParserError(
                        str(file_path), f"empty TAXID, RANK or TAXPATH at line {line_number}"
                    )
                try:
                    percentage = float(fields[columns["PERCENTAGE"]])
                except ValueError as exc:
                    raise ParserError(
                        str(file_path), f"invalid PERCENTAGE at line {line_number}"
                    ) from exc
                if not math.isfinite(percentage) or percentage < 0:
                    raise ParserError(
                        str(file_path),
                        f"PERCENTAGE must be finite and non-negative at line {line_number}",
                    )
                section_has_data = True
                if percentage == 0 or (wanted_rank is not None and tax_rank != wanted_rank):
                    continue
                feature = f"{tax_rank}:{taxid}"
                metadata = {
                    "taxid": taxid,
                    "rank": tax_rank,
                    "taxpath": taxpath,
                    "taxpath_name": taxpath_name,
                }
                previous = feature_metadata.get(feature)
                if previous is not None and previous != metadata:
                    raise ParserError(
                        str(file_path),
                        f"conflicting taxonomy metadata for {feature!r} at line {line_number}",
                    )
                feature_metadata.setdefault(feature, metadata)
                row: dict[str, object] = {
                    "sample": current_sample,
                    "feature": feature,
                    "taxid": taxid,
                    "rank": tax_rank,
                    "taxpath": taxpath,
                    "taxpath_name": taxpath_name,
                    "percentage": percentage,
                    "abundance": percentage / 100.0,
                }
                header = sample_headers[current_sample]
                for source, target in metadata_columns.items():
                    row[target] = header.get(source)
                yielded = True
                yield row
    except (OSError, UnicodeError) as exc:
        raise ParserError(str(file_path), f"could not read text: {exc}") from exc

    if not samples:
        raise ParserError(str(file_path), "no @SampleID sections found")
    for sample in samples:
        missing = sorted({"SAMPLEID", "VERSION", "RANKS"} - set(sample_headers[sample]))
        if missing:
            raise ParserError(str(file_path), f"sample {sample!r} is missing metadata {missing}")
    if not yielded:
        scope = f" at rank {wanted_rank!r}" if wanted_rank is not None else ""
        raise ParserError(str(file_path), f"no positive taxon rows found{scope}")


def read_cami_profile_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    normalize: bool = False,
    rank: str | None = None,
) -> Iterator[pd.DataFrame]:
    """Stream CAMI/Bioboxes profile rows as bounded long-table blocks.

    Each block contains ``sample``, ``feature`` (``rank:TAXID``), taxonomy
    metadata, reported ``percentage`` and fractional ``abundance``. Repeated
    rows are kept visible rather than aggregated, which allows callers to join
    them with truth tables before pivoting. ``normalize=True`` performs a
    memory-bounded two-pass read to renormalize each sample/rank; gzip inputs
    remain supported. Zero-abundance rows are omitted exactly as in
    :func:`read_cami_profile`.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"CAMI profile not found: {file_path}")
    if not file_path.is_file():
        raise ParserError(str(file_path), "expected a file")
    wanted_rank = rank.strip().lower() if rank is not None else None
    if wanted_rank == "":
        raise ParserError(str(file_path), "rank cannot be empty")

    totals: dict[tuple[str, str], float] = {}
    if normalize:
        for row in _iter_cami_profile_rows(file_path, wanted_rank=wanted_rank):
            key = (str(row["sample"]), str(row["rank"]))
            totals[key] = totals.get(key, 0.0) + cast(float, row["abundance"])

    columns = [
        "sample",
        "feature",
        "taxid",
        "rank",
        "taxpath",
        "taxpath_name",
        "percentage",
        "abundance",
        *_CAMI_ROW_METADATA,
    ]
    block: list[dict[str, object]] = []
    yielded = False
    chunk_number = 0
    for row in _iter_cami_profile_rows(file_path, wanted_rank=wanted_rank):
        if normalize:
            total = totals.get((str(row["sample"]), str(row["rank"])), 0.0)
            row["abundance"] = cast(float, row["abundance"]) / total if total > 0 else 0.0
        block.append(row)
        if len(block) < chunksize:
            continue
        chunk_number += 1
        frame = pd.DataFrame.from_records(block, columns=columns)
        frame.attrs.update(
            {
                "source": str(file_path),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "normalize": normalize,
                "rank": wanted_rank,
            }
        )
        yielded = True
        yield frame
        block = []
    if block:
        chunk_number += 1
        frame = pd.DataFrame.from_records(block, columns=columns)
        frame.attrs.update(
            {
                "source": str(file_path),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "normalize": normalize,
                "rank": wanted_rank,
            }
        )
        yielded = True
        yield frame
    if not yielded:
        # The private iterator normally raises this itself; keep a defensive
        # guard so an accidental future change cannot return an empty stream.
        raise ParserError(str(file_path), "no positive taxon rows found")
