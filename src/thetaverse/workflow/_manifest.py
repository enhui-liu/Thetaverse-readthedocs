"""Explicit paired FASTQ input manifests for local reference preparation."""

import gzip
import hashlib
import re
from itertools import zip_longest
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..core.spec import detached_frame, identifier


def _records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", encoding="ascii") as handle:
            while True:
                header = handle.readline()
                if not header:
                    return
                sequence, plus, quality = (handle.readline().rstrip("\r\n") for _ in range(3))
                header = header.rstrip("\r\n")
                if not header.startswith("@") or not header[1:].strip() or not plus.startswith("+"):
                    raise ValidationError(f"malformed four-line FASTQ record in {path}")
                if (
                    not sequence
                    or len(sequence) != len(quality)
                    or any(c.isspace() for c in sequence)
                    or any(not 33 <= ord(c) <= 126 for c in quality)
                ):
                    raise ValidationError(f"invalid FASTQ sequence/quality in {path}")
                parts = header[1:].split()
                if plus[1:].strip() and plus[1:].split()[0] != parts[0]:
                    raise ValidationError("FASTQ plus-line identifier disagrees with header")
                token = parts[0]
                mate = int(token[-1]) if token.endswith(("/1", "/2")) else None
                if mate is not None:
                    token = token[:-2]
                if len(parts) > 1 and parts[1].startswith(("1:", "2:")):
                    casava = int(parts[1][0])
                    if mate is not None and mate != casava:
                        raise ValidationError("conflicting FASTQ mate declarations")
                    mate = casava
                yield token, mate
    except (UnicodeError, OSError, EOFError) as exc:
        raise ValidationError(f"cannot read FASTQ {path}: {exc}") from exc


def validate_paired_manifest(manifest, *, base_dir=None, scan_reads=False, hash_files=False):
    """Validate sample_id/reads_1/reads_2 without guessing IDs from filenames.

    Optional sha256_1/sha256_2 values are verified when hash_files=True.
    scan_reads performs a full four-line ASCII FASTQ/FASTQ.gz scan with paired
    identifier/mate checks. Empty samples are refused. This validates software
    input structure, not biological independence or original CAMI provenance.
    No programs are executed and no files are written.
    """
    if (
        not isinstance(manifest, pd.DataFrame)
        or manifest.columns.has_duplicates
        or not {"sample_id", "reads_1", "reads_2"} <= set(manifest)
        or manifest.empty
    ):
        raise ValidationError(
            "paired manifest needs nonempty unique columns sample_id, reads_1, reads_2"
        )
    out = detached_frame(manifest)
    if out.index.has_duplicates:
        raise ValidationError("manifest row index must be unique")
    out["sample_id"] = [identifier(x, "sample_id") for x in out.sample_id]
    if out.sample_id.duplicated().any():
        raise ValidationError("sample IDs must be unique")
    root = Path(base_dir or Path.cwd()).expanduser().resolve()
    observed = set()
    expected_count = 0
    for row_index, row in out.iterrows():
        paths = []
        for mate in [1, 2]:
            value = row[f"reads_{mate}"]
            if not isinstance(value, (str, Path)) or not str(value).strip():
                raise ValidationError("read paths must be explicit nonempty paths")
            path = Path(value).expanduser()
            path = (root / path).resolve() if not path.is_absolute() else path.resolve()
            if not path.is_file() or path.stat().st_size == 0:
                raise ValidationError(f"missing or empty FASTQ {path}")
            if path in observed:
                raise ValidationError("a read path cannot be reused as a mate or another sample")
            observed.add(path)
            paths.append(path)
            out.at[row_index, f"reads_{mate}"] = str(path)
            expected = row.get(f"sha256_{mate}")
            has_expected = (
                expected is not None and pd.notna(expected) and bool(str(expected).strip())
            )
            if has_expected:
                expected = str(expected).strip().lower()
                if re.fullmatch(r"[a-f0-9]{64}", expected) is None:
                    raise ValidationError("expected FASTQ checksum must be SHA256 hex")
                expected_count += 1
            if hash_files:
                with path.open("rb") as handle:
                    digest = hashlib.file_digest(handle, "sha256").hexdigest()
                if has_expected and expected != digest:
                    raise ValidationError(f"FASTQ checksum mismatch for {path}")
                column = f"observed_sha256_{mate}"
                if column not in out.columns:
                    out[column] = pd.NA
                out.at[row_index, column] = digest
        if scan_reads:
            count = 0
            for a, b in zip_longest(_records(paths[0]), _records(paths[1])):
                if (
                    a is None
                    or b is None
                    or a[0] != b[0]
                    or a[1] not in (None, 1)
                    or b[1] not in (None, 2)
                ):
                    raise ValidationError(
                        "paired FASTQ IDs, mate declarations or record counts disagree"
                    )
                count += 1
            if count == 0:
                raise ValidationError("FASTQ sample has zero pairs")
            if "verified_pairs" not in out.columns:
                out["verified_pairs"] = pd.NA
            out.at[row_index, "verified_pairs"] = count
    if scan_reads:
        out["verified_pairs"] = out.verified_pairs.astype("int64")
    out.attrs["input_verification"] = {
        "paths_checked": True,
        "four_line_fastq_scanned": bool(scan_reads),
        "raw_file_hashes_computed": bool(hash_files),
        "expected_checksums_supplied": expected_count,
        "all_expected_checksums_verified": bool(hash_files and expected_count == 2 * len(out)),
        "biological_independence_verified": False,
        "complete_workflow_verified": False,
    }
    return out
