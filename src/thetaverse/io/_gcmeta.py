"""Offline gcMeta exports: metadata, sequence assets and supplied MD5 manifests.

No scraper, undocumented API, login or automatic bulk download is used. The
canonical headers follow the gcMeta Guidebook, Download section (page 27).
"""

from __future__ import annotations

import gzip
import hashlib
import re
import tarfile
from collections.abc import Mapping, Sequence
from pathlib import Path, PurePosixPath

import pandas as pd

from ..catalogue._catalogue import Catalogue
from ..core.exceptions import ValidationError
from ..metadata import normalize_gcmeta

__all__ = ["read_gcmeta_catalogue", "verify_gcmeta_files"]


def _digest(path: Path, algorithm: str) -> str:
    digest = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _manifest(path: str | Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for raw in Path(path).read_text(encoding="utf-8-sig").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        match = re.fullmatch(r"([0-9a-fA-F]{32})\s+\*?(.+)", line)
        bsd = re.fullmatch(r"MD5\s*\((.+)\)\s*=\s*([0-9a-fA-F]{32})", line)
        if match:
            digest, name = match[1].lower(), match[2]
        elif bsd:
            name, digest = bsd[1], bsd[2].lower()
        elif re.fullmatch(r"[0-9a-fA-F]{32}", line):
            name, digest = "", line.lower()
        else:
            raise ValidationError(f"malformed MD5 manifest line: {line[:100]!r}")
        # Names are lookup keys only, never extraction or write destinations.
        name = name.replace("\\", "/")
        if name in result and result[name] != digest:
            raise ValidationError(f"conflicting MD5 entries for {name!r}")
        result[name] = digest
    if not result:
        raise ValidationError("MD5 manifest is empty")
    return result


def verify_gcmeta_files(
    files: Mapping[str, str | Path],
    md5: str | Path | Sequence[str | Path],
) -> pd.DataFrame:
    """Verify only explicitly supplied files against published MD5 entries.

    Keys are exact manifest filenames (relative prefixes may be included).
    A digest-only sidecar is accepted for one supplied file. Checksums refer to
    the downloaded compressed bytes, not the decompressed sequence stream.
    Failure raises before a catalogue is returned. MD5 checks integrity, not
    cryptographic authenticity of a remote source.
    """
    if not files:
        raise ValidationError("supply at least one file to verify")
    manifests = [md5] if isinstance(md5, (str, Path)) else list(md5)
    expected: dict[str, str] = {}
    for manifest in manifests:
        for name, value in _manifest(manifest).items():
            if name in expected and expected[name] != value:
                raise ValidationError(f"conflicting MD5 manifests for {name!r}")
            expected[name] = value
    rows = []
    for key, file_value in files.items():
        path = Path(file_value).expanduser().resolve()
        name = str(key).replace("\\", "/")
        wanted = expected.get(name)
        if wanted is None and len(files) == 1:
            wanted = expected.get("")
        if wanted is None:
            raise ValidationError(f"no exact MD5 entry for {key!r}")
        actual = _digest(path, "md5")
        if actual != wanted:
            raise ValidationError(f"MD5 mismatch for {key!r}: expected {wanted}, got {actual}")
        rows.append(
            {
                "manifest_name": key,
                "path": str(path),
                "md5": actual,
                "size_bytes": path.stat().st_size,
                "verified": True,
            }
        )
    return pd.DataFrame(rows)


def _fasta_records(handle, genome_id: str) -> list[dict]:
    rows, seen = [], set()
    current, length = None, 0
    alphabet = set("ACGTRYSWKMBDHVNacgtryswkmbdhvn")
    for number, raw in enumerate(handle, 1):
        line = raw.decode("ascii") if isinstance(raw, bytes) else raw
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current is not None:
                if not length:
                    raise ValidationError(f"empty FASTA record {current!r}")
                rows.append({"genome_id": genome_id, "contig_id": current, "length_bp": length})
            fields = line[1:].split()
            if not fields or fields[0] in seen:
                raise ValidationError(
                    "FASTA contig identifiers must be nonempty and unique per genome"
                )
            current, length = fields[0], 0
            seen.add(current)
        else:
            if current is None or set(line) - alphabet:
                raise ValidationError(f"invalid DNA FASTA record at line {number}")
            length += len(line)
    if current is None or not length:
        raise ValidationError("FASTA has no complete sequence records")
    rows.append({"genome_id": genome_id, "contig_id": current, "length_bp": length})
    return rows


def _sequence_stem(name: str) -> str | None:
    value = PurePosixPath(name).name
    if value.endswith(".gz"):
        value = value[:-3]
    for suffix in (".fasta", ".fna", ".fa"):
        if value.endswith(suffix):
            return value[: -len(suffix)]
    return None


def read_gcmeta_catalogue(
    metadata: str | Path | Sequence[str | Path] | pd.DataFrame,
    *,
    fasta: Mapping[str, str | Path] | None = None,
    archives: Mapping[str, str | Path] | None = None,
    md5: str | Path | Sequence[str | Path] | None = None,
    require_checksums: bool = False,
    archive_genomes: Mapping[str, str] | None = None,
    column_map: Mapping[str, str] | None = None,
    source_url: str | None = None,
    release: str | None = None,
    name: str = "gcMeta catalogue",
    conflicts: str = "error",
) -> Catalogue:
    """Read local official downloads into a genome-level ``Catalogue``.

    Metadata alone is useful for descriptive species-set comparisons; it does
    not imply any genome sequence or functional annotation was imported.
    ``fasta`` explicitly maps genome IDs to individual FASTA(.gz) paths.
    ``archives`` maps published archive filenames to tar(.gz) paths. Archives
    are streamed and NEVER extracted. Member basenames must exactly match MAG
    IDs, or be supplied in ``archive_genomes``. Repeated contig names in
    different genomes remain scoped by genome_id.

    When MD5 manifests are supplied, every supplied sequence file/archive must
    match an exact entry. A tar checksum does not authenticate separate metadata;
    metadata and manifests also receive local SHA256 provenance fingerprints.
    Unknown release and source are recorded as unknown, not guessed.
    ``conflicts='preserve'`` retains inconsistent source snapshots and masks
    disputed shared metadata; the default rejects conflicts.
    """
    sources = []
    if isinstance(metadata, pd.DataFrame):
        frame = metadata.copy()
    else:
        paths = [metadata] if isinstance(metadata, (str, Path)) else list(metadata)
        if not paths:
            raise ValidationError("supply metadata files")
        frames = []
        for item in paths:
            path = Path(item).expanduser().resolve()
            from ._annotation import read_evidence

            table = read_evidence(path, set(), sep=None)
            frames.append(normalize_gcmeta(table, column_map=column_map))
            sources.append({"path": str(path), "sha256": _digest(path, "sha256")})
        frame = pd.concat(frames, ignore_index=True, sort=False)
        column_map = None
    catalogue = Catalogue(
        normalize_gcmeta(frame, column_map=column_map), name=name, conflicts=conflicts
    )
    assets = dict(archives or {})
    for genome, fasta_path in (fasta or {}).items():
        catalogue._genome_set([genome])
        filename = Path(fasta_path).name
        if filename in assets and Path(assets[filename]).resolve() != Path(fasta_path).resolve():
            raise ValidationError(f"duplicate asset manifest key {filename!r}")
        assets[filename] = fasta_path
    if require_checksums and (md5 is None or not assets):
        raise ValidationError("require_checksums needs supplied sequence assets and MD5 manifests")
    verified = verify_gcmeta_files(assets, md5) if md5 is not None and assets else pd.DataFrame()
    verified_paths = set(verified.path) if len(verified) else set()
    contigs, sequence_genomes = [], set()
    for genome, sequence_path in (fasta or {}).items():
        path = Path(sequence_path).expanduser().resolve()
        if genome in sequence_genomes:
            raise ValidationError(f"multiple sequence assets for genome {genome}")
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rb") as handle:
            contigs.extend(_fasta_records(handle, genome))
        sequence_genomes.add(genome)
    for _, archive_path in (archives or {}).items():
        path = Path(archive_path).expanduser().resolve()
        with tarfile.open(path, mode="r|*") as archive:
            for member in archive:
                member_path = PurePosixPath(member.name)
                if (
                    member.issym()
                    or member.islnk()
                    or member_path.is_absolute()
                    or ".." in member_path.parts
                ):
                    raise ValidationError(f"unsafe archive member {member.name!r}")
                stem = _sequence_stem(member.name)
                if not member.isfile() or stem is None:
                    continue
                genome = (archive_genomes or {}).get(member.name, stem)
                catalogue._genome_set([genome])
                if genome in sequence_genomes:
                    raise ValidationError(f"multiple FASTA members for genome {genome!r}")
                raw = archive.extractfile(member)
                if raw is None:
                    raise ValidationError(f"unreadable archive member {member.name!r}")
                with raw:
                    if member.name.endswith(".gz"):
                        with gzip.GzipFile(fileobj=raw) as handle:
                            contigs.extend(_fasta_records(handle, genome))
                    else:
                        contigs.extend(_fasta_records(raw, genome))
                sequence_genomes.add(genome)
    for i, (key, asset_path) in enumerate(assets.items()):
        path = Path(asset_path).expanduser().resolve()
        catalogue.artifacts[f"sequence_asset_{i}"] = {
            "path": str(path),
            "kind": "genome_sequence",
            "source": source_url,
            "manifest_name": key,
            "md5_verified": str(path) in verified_paths,
        }
    catalogue.genomes["sequence_available"] = catalogue.genomes.index.isin(sequence_genomes)
    catalogue.contigs = pd.DataFrame(contigs, columns=["genome_id", "contig_id", "length_bp"])
    manifests = [] if md5 is None else [md5] if isinstance(md5, (str, Path)) else list(md5)
    catalogue.source = {
        "resource": "gcMeta",
        "source_url": source_url,
        "release": release,
        "metadata": sources,
        "md5_manifests": [
            {"path": str(Path(p).resolve()), "sha256": _digest(Path(p), "sha256")}
            for p in manifests
        ],
        "verified_sequence_assets": len(verified),
        "n_sequence_genomes": len(sequence_genomes),
        "functional_annotation_imported": False,
    }
    catalogue.provenance.record(
        "io.read_gcmeta_catalogue", inputs=[s["path"] for s in sources], **catalogue.source
    )
    return catalogue
