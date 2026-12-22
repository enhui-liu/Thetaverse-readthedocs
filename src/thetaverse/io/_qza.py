"""Read BIOM-backed QZA feature tables without loading an external framework."""

from __future__ import annotations

import hashlib
import os
import re
import stat
import tempfile
import zipfile
from pathlib import Path
from uuid import UUID

from ..core.exceptions import MissingDependencyError, ParserError
from ..core.lazy import require
from ..core.thetadata import ThetaData
from ._biom import _table_to_tdata

__all__ = ["read_qza"]

_TYPES = {
    "FeatureTable[Frequency]",
    "FeatureTable[RelativeFrequency]",
    "FeatureTable[PresenceAbsence]",
    "FeatureTable[Composition]",
}
_FORMATS = {"BIOMV100DirFmt", "BIOMV210DirFmt"}
_UNIT_REFINEMENTS = {"FeatureTable[Frequency % Properties('tpm')]": "TPM"}


def _members(archive: zipfile.ZipFile, max_bytes: int) -> tuple[str, dict[str, zipfile.ZipInfo]]:
    files = archive.infolist()
    if not files or len(files) > 100_000:
        raise ValueError("QZA must contain between 1 and 100000 ZIP entries")
    members: dict[str, zipfile.ZipInfo] = {}
    roots: set[str] = set()
    total = 0
    for item in files:
        name = item.filename
        parts = name.rstrip("/").split("/")
        if (
            name != item.orig_filename
            or "\\" in name
            or any(ord(c) < 32 for c in name)
            or any(p in {"", ".", ".."} for p in parts)
            or name in members
        ):
            raise ValueError("unsafe or duplicate ZIP member name")
        mode = stat.S_IFMT(item.external_attr >> 16)
        if mode not in {0, stat.S_IFREG, stat.S_IFDIR} or item.flag_bits & 1:
            raise ValueError("QZA may not contain symlinks, special files or encrypted entries")
        roots.add(parts[0])
        members[name] = item
        total += item.file_size
        if total > max_bytes:
            raise ValueError("QZA uncompressed size exceeds max_bytes")
    if len(roots) != 1:
        raise ValueError("QZA must have a single UUID root directory")
    root = roots.pop()
    if str(UUID(root)) != root or UUID(root).version != 4:
        raise ValueError("QZA root must be a canonical version-4 UUID")
    return root, members


def _small(archive: zipfile.ZipFile, name: str, limit: int = 65536) -> bytes:
    info = archive.getinfo(name)
    if info.is_dir() or info.file_size > limit:
        raise ValueError(f"invalid or oversized archive metadata: {name}")
    with archive.open(info) as handle:
        value = handle.read(limit + 1)
    if len(value) > limit:
        raise ValueError(f"oversized archive metadata: {name}")
    return value


def _metadata(raw: bytes) -> dict[str, str]:
    yaml = require("yaml", purpose="to read QZA metadata")
    try:
        # Inspect scalar nodes only: no YAML object construction or provenance loading.
        node = yaml.compose(raw.decode("utf-8"), Loader=yaml.SafeLoader)
        if not isinstance(node, yaml.nodes.MappingNode) or node.tag != "tag:yaml.org,2002:map":
            raise ValueError("metadata.yaml must be a mapping")
        result: dict[str, str] = {}
        keys: set[str] = set()
        for key, value in node.value:
            if not isinstance(key, yaml.nodes.ScalarNode) or key.value in keys:
                raise ValueError("duplicate or non-scalar QZA metadata key")
            keys.add(key.value)
            if key.value in {"uuid", "type", "format"}:
                if (
                    not isinstance(value, yaml.nodes.ScalarNode)
                    or value.tag != "tag:yaml.org,2002:str"
                ):
                    raise ValueError(f"QZA metadata {key.value} must be a string")
                result[key.value] = value.value
        if set(result) != {"uuid", "type", "format"}:
            raise ValueError("QZA metadata must contain uuid, type and format")
        return result
    except yaml.YAMLError as exc:
        raise ValueError(f"invalid QZA metadata YAML: {exc}") from exc


def _checksums(raw: bytes, algorithm: str) -> dict[str, str]:
    length = hashlib.new(algorithm).digest_size * 2
    result: dict[str, str] = {}
    for line in raw.decode("utf-8").splitlines():
        match = re.fullmatch(rf"([0-9a-fA-F]{{{length}}}) [ *](.+)", line)
        if match is None or match[2] in result:
            raise ValueError("malformed or duplicate QZA checksum entry")
        result[match[2]] = match[1].lower()
    return result


def read_qza(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "taxonomy",
    name: str | None = None,
    sparse: bool = True,
    max_bytes: int = 2 * 1024**3,
) -> ThetaData:
    """Import a BIOM-backed QZA feature table into samples-by-features storage.

    Supports Frequency, RelativeFrequency, PresenceAbsence and Composition
    feature tables in archive versions 0–6 and 7.x. Install ``thetaverse[qza]``.
    The default preserves CSR storage. The archive UUID, type and version are
    retained in ``uns['qza']`` and provenance.

    ``max_bytes`` bounds the total advertised uncompressed archive size.
    Only the BIOM payload is streamed into a private temporary file. Versions
    5+ must have valid checksums for VERSION, metadata.yaml and the BIOM file;
    older archives have no checksum manifest. Provenance graphs, signatures,
    visualizations and non-table artifacts are not imported or validated.
    """
    if isinstance(max_bytes, bool) or not isinstance(max_bytes, int) or max_bytes < 1:
        raise ValueError("max_bytes must be a positive integer")
    source = Path(path).expanduser()
    if not source.is_file():
        raise FileNotFoundError(f"QZA file not found: {source}")
    try:
        with zipfile.ZipFile(source) as archive:
            root, members = _members(archive, max_bytes)
            version_raw = _small(archive, f"{root}/VERSION")
            version = re.fullmatch(
                r"[^\r\n]+\narchive: ([0-9]+(?:\.[0-9]+)?)\nframework: ([^\r\n]+)\n?",
                version_raw.decode("utf-8"),
            )
            if version is None or int(version[1].split(".")[0]) > 7:
                raise ValueError("unsupported or malformed QZA VERSION")
            major = int(version[1].split(".")[0])
            metadata_raw = _small(archive, f"{root}/metadata.yaml")
            metadata = _metadata(metadata_raw)
            if metadata["uuid"] != root:
                raise ValueError("QZA UUID disagrees with metadata.yaml")
            if (
                metadata["type"] not in _TYPES | set(_UNIT_REFINEMENTS)
                or metadata["format"] not in _FORMATS
            ):
                raise ValueError("read_qza supports only BIOM-backed FeatureTable artifacts")
            payload = f"{root}/data/feature-table.biom"
            data_files = {
                n
                for n, item in members.items()
                if n.startswith(f"{root}/data/") and not item.is_dir()
            }
            if data_files != {payload}:
                raise ValueError("QZA feature table must contain exactly data/feature-table.biom")
            algorithm = "sha512" if major >= 7 else "md5"
            expected: dict[str, str] = {}
            if major >= 5:
                expected = _checksums(
                    _small(archive, f"{root}/checksums.{algorithm}", 16 * 1024**2), algorithm
                )
                for relative, raw in (("VERSION", version_raw), ("metadata.yaml", metadata_raw)):
                    if expected.get(relative) != hashlib.new(algorithm, raw).hexdigest():
                        raise ValueError(f"QZA checksum mismatch or missing entry: {relative}")
            digest = hashlib.new(algorithm)
            with tempfile.TemporaryDirectory(prefix="thetaverse-qza-") as directory:
                temporary = Path(directory) / "feature-table.biom"
                with archive.open(payload) as reader, temporary.open("wb") as writer:
                    size = 0
                    for chunk in iter(lambda: reader.read(1024**2), b""):
                        size += len(chunk)
                        if size > max_bytes:
                            raise ValueError("QZA payload exceeds max_bytes")
                        digest.update(chunk)
                        writer.write(chunk)
                if major >= 5 and expected.get("data/feature-table.biom") != digest.hexdigest():
                    raise ValueError(
                        "QZA checksum mismatch or missing entry: data/feature-table.biom"
                    )
                biom = require("biom", purpose="to read QZA feature tables")
                data = _table_to_tdata(
                    biom.load_table(str(temporary)),
                    assay_type=assay_type,
                    name=name or source.stem,
                    source=f"{source}!/{payload}",
                    sparse=sparse,
                )
            info = {
                "uuid": root,
                "semantic_type": metadata["type"],
                "format": metadata["format"],
                "archive_version": version[1],
                "framework_version": version[2],
                "source": str(source),
                "payload_checksum_verified": major >= 5,
                "checksum_algorithm": algorithm if major >= 5 else None,
            }
            data.uns["qza"] = info
            if metadata["type"] in _UNIT_REFINEMENTS:
                from ..core.spec import set_measurement

                unit = _UNIT_REFINEMENTS[metadata["type"]]
                set_measurement(
                    data, entity_type="Sample", measurement_type="normalized_abundance", unit=unit
                )
                data.uns["qza"]["measurement_unit_from_semantic_type"] = unit
            data.record("io.read_qza", **info, storage="csr" if sparse else "dense")
            return data
    except MissingDependencyError:
        raise
    except (
        zipfile.BadZipFile,
        KeyError,
        ValueError,
        OSError,
        RuntimeError,
        RecursionError,
        NotImplementedError,
    ) as exc:
        raise ParserError(str(source), f"could not read QZA feature table: {exc}") from exc
