"""Strict interoperability between per-bin FASTA files and CAMI assignments."""

from __future__ import annotations

import gzip
import hashlib
import math
import os
import tempfile
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

import pandas as pd

from ..core.exceptions import ParserError

__all__ = [
    "FastaBinExport",
    "read_fasta_bins",
    "read_fasta_bins_chunked",
    "write_fasta_bins",
]


_FASTA_SUFFIXES = (
    ".fasta.gz",
    ".fna.gz",
    ".fas.gz",
    ".fa.gz",
    ".fasta",
    ".fna",
    ".fas",
    ".fa",
)
_NUCLEOTIDE_ALPHABET = frozenset("ACGTURYSWKMBDHVN.-")
_WINDOWS_RESERVED_NAMES = frozenset(
    {"con", "prn", "aux", "nul"}
    | {f"com{index}" for index in range(1, 10)}
    | {f"lpt{index}" for index in range(1, 10)}
)
_SUMMARY_COLUMNS = (
    "sample",
    "bin_id",
    "path",
    "sequence_count",
    "total_length",
    "sha256",
)


@dataclass(frozen=True)
class FastaBinExport:
    """Auditable result of exporting CAMI assignments as per-bin FASTA files.

    ``summary`` has one row per emitted bin and records its relative path,
    sequence count, total nucleotide length and SHA256 digest.
    """

    directory: Path
    files: tuple[Path, ...]
    summary: pd.DataFrame


@dataclass(frozen=True)
class _FastaRecord:
    identifier: str
    header: str
    sequence: str


def _open_fasta(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8", newline="")
    return path.open(mode="r", encoding="utf-8", newline="")


def _validate_label(value: object, *, label: str) -> str:
    if pd.isna(value):
        raise ValueError(f"{label} cannot contain missing values")
    clean = str(value).strip()
    if not clean or any(character in clean for character in "\t\r\n"):
        raise ValueError(f"{label} must contain non-empty one-line labels")
    return clean


def _iter_fasta_records(path: Path, *, wanted: set[str] | None = None) -> Iterator[_FastaRecord]:
    """Yield validated FASTA records without retaining the assembled file."""
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    if not path.is_file():
        raise ParserError(str(path), "expected a FASTA file")

    identifiers: set[str] = set()
    record_count = 0
    header: str | None = None
    sequence: list[str] = []

    def finish_record(line_number: int) -> _FastaRecord | None:
        nonlocal header, record_count, sequence
        if header is None:
            return None
        identifier = header.split(maxsplit=1)[0]
        if identifier in identifiers:
            raise ParserError(
                str(path),
                f"duplicate FASTA sequence ID {identifier!r} before line {line_number}",
            )
        assembled = "".join(sequence)
        if not assembled:
            raise ParserError(str(path), f"FASTA record {identifier!r} has no sequence")
        invalid = sorted(set(assembled.upper()) - _NUCLEOTIDE_ALPHABET)
        if invalid:
            rendered = "".join(invalid[:10])
            raise ParserError(
                str(path),
                f"FASTA record {identifier!r} contains non-IUPAC nucleotide symbols {rendered!r}",
            )
        identifiers.add(identifier)
        record_count += 1
        record = _FastaRecord(identifier, header, assembled)
        header = None
        sequence = []
        if wanted is None or identifier in wanted:
            return record
        return None

    try:
        with _open_fasta(path) as handle:
            line_number = 0
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.rstrip("\r\n")
                if line.startswith(">"):
                    record = finish_record(line_number)
                    if record is not None:
                        yield record
                    header = line[1:].strip()
                    if not header:
                        raise ParserError(str(path), f"empty FASTA header at line {line_number}")
                    if any(character in header for character in "\t\r\n"):
                        raise ParserError(str(path), f"invalid FASTA header at line {line_number}")
                    continue
                if not line.strip():
                    continue
                if header is None:
                    raise ParserError(
                        str(path), f"sequence data appears before a header at line {line_number}"
                    )
                if any(character.isspace() for character in line):
                    raise ParserError(
                        str(path), f"whitespace inside sequence at line {line_number}"
                    )
                sequence.append(line)
            record = finish_record(line_number + 1)
            if record is not None:
                yield record
    except (OSError, UnicodeError) as exc:
        raise ParserError(str(path), f"could not read FASTA text: {exc}") from exc

    if record_count == 0:
        raise ParserError(str(path), "no FASTA records found")


def _read_fasta(path: Path, *, wanted: set[str] | None = None) -> tuple[_FastaRecord, ...]:
    """Read all validated FASTA records (the explicit materialising boundary)."""
    return tuple(_iter_fasta_records(path, wanted=wanted))


def _remove_fasta_suffix(path: Path) -> str:
    name = path.name
    folded = name.casefold()
    for suffix in _FASTA_SUFFIXES:
        if folded.endswith(suffix):
            return name[: -len(suffix)]
    raise ValueError(f"not a supported FASTA filename: {path}")


def _discover_bins(path: Path) -> tuple[Path, ...]:
    if not path.exists():
        raise FileNotFoundError(f"FASTA bin path not found: {path}")
    if path.is_file():
        _remove_fasta_suffix(path)
        return (path,)
    if not path.is_dir():
        raise ParserError(str(path), "expected a FASTA file or directory")
    files = tuple(
        sorted(
            (
                candidate
                for candidate in path.iterdir()
                if candidate.is_file()
                and any(candidate.name.casefold().endswith(suffix) for suffix in _FASTA_SUFFIXES)
            ),
            key=lambda candidate: candidate.name.casefold(),
        )
    )
    if not files:
        raise ParserError(str(path), "no .fa/.fna/.fas/.fasta bin files found")
    return files


def _normalise_bin_sources(
    bins: str | os.PathLike[str] | Mapping[str, str | os.PathLike[str]],
    *,
    sample: str | None,
) -> tuple[tuple[str, Path], ...]:
    if isinstance(bins, Mapping):
        if sample is not None:
            raise ValueError("sample cannot be supplied when bins is a sample-to-path mapping")
        if not bins:
            raise ValueError("bins mapping cannot be empty")
        sources: list[tuple[str, Path]] = []
        seen: set[str] = set()
        for raw_sample, raw_path in bins.items():
            sample_id = _validate_label(raw_sample, label="sample")
            if sample_id in seen:
                raise ValueError(f"duplicate sample label {sample_id!r}")
            seen.add(sample_id)
            sources.append((sample_id, Path(raw_path).expanduser()))
        return tuple(sources)
    if sample is None:
        raise ValueError("sample is required when bins is one FASTA file or directory")
    return ((_validate_label(sample, label="sample"), Path(bins).expanduser()),)


def read_fasta_bins(
    bins: str | os.PathLike[str] | Mapping[str, str | os.PathLike[str]],
    *,
    sample: str | None = None,
) -> pd.DataFrame:
    """Convert per-bin nucleotide FASTA files to a canonical CAMI assignment table.

    Parameters
    ----------
    bins
        One FASTA bin, a directory of bins, or a mapping from sample IDs to
        those paths. Supported suffixes are ``.fa``, ``.fna``, ``.fas`` and
        ``.fasta``, optionally gzip-compressed.
    sample
        Sample ID for a single path. Omit it when ``bins`` is a mapping.

    Returns
    -------
    pandas.DataFrame
        CAMI-compatible columns ``sample``, ``sequence_id``, ``bin_id``,
        ``length`` and ``taxid``. The bin ID is the complete filename with
        only the recognised FASTA suffix removed.

    Notes
    -----
    Sequence length is computed from the actual IUPAC nucleotide record.
    Duplicate sequence IDs across bins in one sample are rejected as
    overlapping assignments.
    """
    records: list[dict[str, object]] = []
    source_metadata: dict[str, list[str]] = {}
    for sample_id, source in _normalise_bin_sources(bins, sample=sample):
        files = _discover_bins(source)
        bin_ids = [_validate_label(_remove_fasta_suffix(path), label="bin_id") for path in files]
        folded = [value.casefold() for value in bin_ids]
        if len(folded) != len(set(folded)):
            raise ParserError(
                str(source), "FASTA filenames produce duplicate case-insensitive bin IDs"
            )
        source_metadata[sample_id] = [str(path.resolve()) for path in files]
        assigned: dict[str, str] = {}
        for bin_id, path in zip(bin_ids, files, strict=True):
            clean_bin = bin_id
            for record in _read_fasta(path):
                previous = assigned.get(record.identifier)
                if previous is not None:
                    raise ParserError(
                        str(source),
                        "a sequence has overlapping FASTA bins: "
                        f"sample={sample_id!r}, sequence_id={record.identifier!r}, "
                        f"bins={[previous, clean_bin]!r}",
                    )
                assigned[record.identifier] = clean_bin
                records.append(
                    {
                        "sample": sample_id,
                        "sequence_id": record.identifier,
                        "bin_id": clean_bin,
                        "length": len(record.sequence),
                        "taxid": pd.NA,
                    }
                )

    result = pd.DataFrame.from_records(
        records, columns=("sample", "sequence_id", "bin_id", "length", "taxid")
    )
    for column in ("sample", "sequence_id", "bin_id", "taxid"):
        result[column] = result[column].astype("string")
    result["length"] = pd.array(result["length"], dtype="UInt64")
    result.attrs["fasta_bins"] = {
        "format": "per-bin nucleotide FASTA",
        "sources": source_metadata,
        "length_source": "sequence",
    }
    return result


def read_fasta_bins_chunked(
    bins: str | os.PathLike[str] | Mapping[str, str | os.PathLike[str]],
    *,
    sample: str | None = None,
    chunksize: int = 100_000,
) -> Iterator[pd.DataFrame]:
    """Stream per-bin FASTA assignments in bounded record blocks.

    The parser validates each sequence as it is read and yields canonical
    ``sample``, ``sequence_id``, ``bin_id``, ``length`` and ``taxid`` blocks.
    Unlike :func:`read_fasta_bins`, sequence strings are never retained after
    their assignment row is emitted. Duplicate sequence IDs are still tracked
    per sample so overlapping bins fail explicitly.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValueError("chunksize must be a positive integer")

    normalised = _normalise_bin_sources(bins, sample=sample)
    discovered: list[tuple[str, Path, tuple[Path, ...], tuple[str, ...]]] = []
    source_metadata: dict[str, list[str]] = {}
    for sample_id, source in normalised:
        files = _discover_bins(source)
        bin_ids = tuple(
            _validate_label(_remove_fasta_suffix(path), label="bin_id") for path in files
        )
        folded = [value.casefold() for value in bin_ids]
        if len(folded) != len(set(folded)):
            raise ParserError(
                str(source), "FASTA filenames produce duplicate case-insensitive bin IDs"
            )
        source_metadata[sample_id] = [str(path.resolve()) for path in files]
        discovered.append((sample_id, source, files, bin_ids))

    rows: list[dict[str, object]] = []
    chunk_number = 0
    yielded = False

    def emit() -> pd.DataFrame:
        frame = pd.DataFrame.from_records(
            rows, columns=("sample", "sequence_id", "bin_id", "length", "taxid")
        )
        for column in ("sample", "sequence_id", "bin_id", "taxid"):
            frame[column] = frame[column].astype("string")
        frame["length"] = pd.array(frame["length"], dtype="UInt64")
        frame.attrs.update(
            {
                "source": [str(source) for _, source, _, _ in discovered],
                "chunksize": chunksize,
                "chunk": chunk_number,
                "fasta_bins": {
                    "format": "per-bin nucleotide FASTA",
                    "sources": source_metadata,
                    "length_source": "sequence",
                },
            }
        )
        return frame

    for sample_id, source, files, bin_ids in discovered:
        assigned: dict[str, str] = {}
        for bin_id, path in zip(bin_ids, files, strict=True):
            for record in _iter_fasta_records(path):
                previous = assigned.get(record.identifier)
                if previous is not None:
                    raise ParserError(
                        str(source),
                        "a sequence has overlapping FASTA bins: "
                        f"sample={sample_id!r}, sequence_id={record.identifier!r}, "
                        f"bins={[previous, bin_id]!r}",
                    )
                assigned[record.identifier] = bin_id
                rows.append(
                    {
                        "sample": sample_id,
                        "sequence_id": record.identifier,
                        "bin_id": bin_id,
                        "length": len(record.sequence),
                        "taxid": pd.NA,
                    }
                )
                if len(rows) >= chunksize:
                    chunk_number += 1
                    yielded = True
                    yield emit()
                    rows.clear()

    if rows:
        chunk_number += 1
        yielded = True
        yield emit()
    if not yielded:
        raise ParserError(str(normalised[0][1]), "no FASTA records found")


def _normalise_assignments(table: pd.DataFrame, *, sample: str | None) -> pd.DataFrame:
    if not isinstance(table, pd.DataFrame):
        raise TypeError("assignments must be a pandas DataFrame")
    required = {"sample", "sequence_id", "bin_id"}
    if missing := sorted(required - set(table.columns)):
        raise ValueError(f"assignments are missing columns {missing}")
    if table.empty:
        raise ValueError("assignments cannot be empty")
    output = table.copy(deep=True)
    for column in ("sample", "sequence_id", "bin_id"):
        output[column] = [_validate_label(value, label=column) for value in output[column]]
    if sample is not None:
        sample_id = _validate_label(sample, label="sample")
        if sample_id not in set(output["sample"]):
            raise ValueError(f"sample {sample_id!r} is absent from assignments")
        output = output.loc[output["sample"] == sample_id].copy()
    if output.duplicated(["sample", "sequence_id"]).any():
        raise ValueError("assignments have repeated or overlapping sample/sequence rows")
    if "length" in output:
        present = output["length"].notna()
        numeric = pd.to_numeric(output.loc[present, "length"], errors="coerce")
        values = numeric.to_numpy(dtype=float, na_value=float("nan"))
        if not all(
            math.isfinite(value) and value > 0 and value == round(value) for value in values
        ):
            raise ValueError("length must contain positive integers where supplied")
    return output


def _normalise_sequence_sources(
    sequences: str | os.PathLike[str] | Mapping[str, str | os.PathLike[str]],
    *,
    samples: tuple[str, ...],
) -> dict[str, Path]:
    if isinstance(sequences, Mapping):
        converted: dict[str, Path] = {}
        for key, value in sequences.items():
            sample_id = _validate_label(key, label="sequence source sample")
            if sample_id in converted:
                raise ValueError(f"duplicate sequence source sample {sample_id!r}")
            converted[sample_id] = Path(value).expanduser()
        missing = sorted(set(samples) - set(converted))
        extra = sorted(set(converted) - set(samples))
        if missing or extra:
            raise ValueError(
                "sequence source mapping must exactly cover selected samples; "
                f"missing={missing}, extra={extra}"
            )
        return converted
    if len(samples) != 1:
        raise ValueError("multi-sample assignments require a sample-to-FASTA mapping")
    return {samples[0]: Path(sequences).expanduser()}


def _portable_file_label(value: str, *, label: str) -> str:
    stem = value.split(".", 1)[0].casefold()
    if (
        value in {".", ".."}
        or value.endswith((".", " "))
        or any(character in value for character in '<>:"/\\|?*')
        or any(ord(character) < 32 for character in value)
        or stem in _WINDOWS_RESERVED_NAMES
    ):
        raise ValueError(f"{label} {value!r} is not portable as a FASTA filename")
    return value


def _encode_fasta(records: list[_FastaRecord], *, line_width: int, gzip_output: bool) -> bytes:
    lines: list[str] = []
    for record in records:
        lines.append(f">{record.header}")
        lines.extend(
            record.sequence[start : start + line_width]
            for start in range(0, len(record.sequence), line_width)
        )
    content = ("\n".join(lines) + "\n").encode("utf-8")
    return gzip.compress(content, mtime=0) if gzip_output else content


def write_fasta_bins(
    assignments: pd.DataFrame,
    sequences: str | os.PathLike[str] | Mapping[str, str | os.PathLike[str]],
    directory: str | os.PathLike[str],
    *,
    sample: str | None = None,
    extension: str = ".fasta",
    line_width: int = 80,
) -> FastaBinExport:
    """Materialise CAMI assignments as an atomic directory of bin FASTAs.

    ``sequences`` is one assembly FASTA for single-sample assignments or an
    exact sample-to-FASTA mapping for multiple samples. Every assigned contig
    must exist in its source. Supplied CAMI lengths are checked against the
    real sequences before any output is committed.

    For one sample, files are written directly under ``directory``. For
    multiple samples, each sample gets a subdirectory. The destination must
    not already exist; this prevents stale bins from surviving a rerun.
    """
    table = _normalise_assignments(assignments, sample=sample)
    samples = tuple(dict.fromkeys(str(value) for value in table["sample"]))
    sources = _normalise_sequence_sources(sequences, samples=samples)
    clean_extension = str(extension).casefold()
    if clean_extension not in _FASTA_SUFFIXES:
        raise ValueError(f"extension must be one of {list(_FASTA_SUFFIXES)}")
    if isinstance(line_width, bool) or not isinstance(line_width, int) or line_width <= 0:
        raise ValueError("line_width must be a positive integer")

    destination = Path(directory).expanduser().resolve()
    if destination.exists():
        raise FileExistsError(f"Refusing to replace existing FASTA bin directory: {destination}")

    records_by_sample: dict[str, dict[str, _FastaRecord]] = {}
    order_by_sample: dict[str, dict[str, int]] = {}
    for sample_id in samples:
        wanted = set(table.loc[table["sample"] == sample_id, "sequence_id"])
        source_records = _read_fasta(sources[sample_id], wanted=wanted)
        records_by_sample[sample_id] = {record.identifier: record for record in source_records}
        order_by_sample[sample_id] = {
            record.identifier: index for index, record in enumerate(source_records)
        }

    prepared: list[tuple[str, str, Path, list[_FastaRecord], int]] = []
    seen_relative: set[str] = set()
    for (sample_id, bin_id), group in table.groupby(["sample", "bin_id"], sort=True, observed=True):
        clean_sample = str(sample_id)
        if len(samples) > 1:
            clean_sample = _portable_file_label(clean_sample, label="sample")
        clean_bin = _portable_file_label(str(bin_id), label="bin_id")
        lookup = records_by_sample[clean_sample]
        missing = sorted(set(group["sequence_id"]) - set(lookup))
        if missing:
            raise ValueError(
                f"sample {clean_sample!r} has {len(missing)} assigned sequences absent from "
                f"{sources[clean_sample]}: {missing[:5]}"
            )
        selected = [lookup[str(identifier)] for identifier in group["sequence_id"]]
        selected.sort(key=lambda record: order_by_sample[clean_sample][record.identifier])
        if "length" in group:
            expected = group.set_index("sequence_id")["length"]
            conflicts = [
                record.identifier
                for record in selected
                if pd.notna(expected.loc[record.identifier])
                and int(expected.loc[record.identifier]) != len(record.sequence)
            ]
            if conflicts:
                identifier = conflicts[0]
                raise ValueError(
                    f"sequence length conflicts with FASTA for sample={clean_sample!r}, "
                    f"sequence_id={identifier!r}: assignment={int(expected.loc[identifier])}, "
                    f"FASTA={len(lookup[identifier].sequence)}"
                )
        relative = (
            Path(clean_bin + clean_extension)
            if len(samples) == 1
            else Path(clean_sample) / (clean_bin + clean_extension)
        )
        folded_relative = relative.as_posix().casefold()
        if folded_relative in seen_relative:
            raise ValueError(f"assignments produce a duplicate output path {relative}")
        seen_relative.add(folded_relative)
        prepared.append(
            (
                clean_sample,
                clean_bin,
                relative,
                selected,
                sum(len(record.sequence) for record in selected),
            )
        )

    destination.parent.mkdir(parents=True, exist_ok=True)
    summary_rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(
        prefix=f".{destination.name}.", dir=destination.parent
    ) as temporary_name:
        staging = Path(temporary_name)
        for sample_id, bin_id, relative, selected, total_length in prepared:
            encoded = _encode_fasta(
                selected,
                line_width=line_width,
                gzip_output=clean_extension.endswith(".gz"),
            )
            output = staging / relative
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes(encoded)
            summary_rows.append(
                {
                    "sample": sample_id,
                    "bin_id": bin_id,
                    "path": relative.as_posix(),
                    "sequence_count": len(selected),
                    "total_length": total_length,
                    "sha256": hashlib.sha256(encoded).hexdigest(),
                }
            )
        from ..io._serialize import _replace_with_retry

        _replace_with_retry(staging, destination)

    summary = pd.DataFrame.from_records(
        summary_rows,
        columns=_SUMMARY_COLUMNS,
    )
    summary["sample"] = summary["sample"].astype("string")
    summary["bin_id"] = summary["bin_id"].astype("string")
    summary["path"] = summary["path"].astype("string")
    summary["sha256"] = summary["sha256"].astype("string")
    summary["sequence_count"] = pd.array(summary["sequence_count"], dtype="UInt64")
    summary["total_length"] = pd.array(summary["total_length"], dtype="UInt64")
    files = tuple(destination / Path(str(relative)) for relative in summary["path"])
    return FastaBinExport(destination, files, summary)
