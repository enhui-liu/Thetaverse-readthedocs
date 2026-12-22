"""Project-level container: many assays plus the files they came from.

A metagenomics study produces several feature tables over the same samples
(taxonomy, genes, pathways, ARGs, virulence factors, CAZymes) alongside files
that are not matrices at all: read sets, contigs, MAG bins, trees and raw tool
output directories. :class:`MuThetaData` holds both — assays in
:attr:`~MuThetaData.assays` and file-shaped things as
:class:`Artifact` entries in :attr:`~MuThetaData.artifacts`.
"""

from __future__ import annotations

import copy as _copy
import hashlib
import os
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .exceptions import ValidationError
from .provenance import ProvenanceLog, ProvenanceRecord, utc_now
from .relations import RelationalState
from .spec import detached_value
from .thetadata import ThetaData

__all__ = ["Artifact", "MuThetaData", "ARTIFACT_KINDS"]

#: Recognised artifact kinds. Any other string is accepted but not validated.
ARTIFACT_KINDS: frozenset[str] = frozenset(
    {
        "reads",
        "contigs",
        "mag",
        "bins",
        "proteins",
        "genes",
        "tree",
        "alignment",
        "tool_output",
        "table",
        "figure",
        "report",
    }
)


def _iter_integrity_files(path: Path) -> Iterator[tuple[str, Path]]:
    """Yield ``(relative_posix_name, file)`` pairs in deterministic order.

    Symlinks are rejected so hashing never reads content outside the
    declared artifact path.
    """
    if path.is_symlink():
        raise ValidationError(f"cannot fingerprint a symlink artifact: {path}")
    if path.is_file():
        yield path.name, path
        return
    if not path.is_dir():
        raise ValidationError(f"artifact path is not a regular file or directory: {path}")
    for child in sorted(path.rglob("*")):
        if child.is_symlink():
            raise ValidationError(f"cannot fingerprint symlink inside artifact: {child}")
        if child.is_file():
            yield child.relative_to(path).as_posix(), child


def _content_integrity(path: str | Path) -> tuple[int, str, str, str]:
    """Return ``(bytes, sha256, scope, framing)`` with unambiguous v2 framing."""
    source = Path(path).expanduser()
    if not source.exists():
        raise ValidationError(f"cannot fingerprint missing artifact: {source}")
    if source.is_symlink():
        raise ValidationError(f"cannot fingerprint a symlink artifact: {source}")
    if source.is_file():
        digest = hashlib.sha256()
        size = 0
        with source.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                size += len(chunk)
                digest.update(chunk)
        return size, digest.hexdigest(), "file", "thetaverse.content-integrity/v2"
    if not source.is_dir():
        raise ValidationError(f"artifact path is not a regular file or directory: {source}")
    files = list(_iter_integrity_files(source))
    digest = hashlib.sha256(b"thetaverse.directory-sha256/v2\0")
    size = 0
    for relative, member in files:
        member_digest = hashlib.sha256()
        member_size = 0
        with member.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                member_size += len(chunk)
                member_digest.update(chunk)
        name = relative.encode("utf-8")
        digest.update(len(name).to_bytes(8, "big"))
        digest.update(name)
        digest.update(member_size.to_bytes(8, "big"))
        digest.update(member_digest.digest())
        size += member_size
    return size, digest.hexdigest(), "directory", "thetaverse.content-integrity/v2"


def _legacy_directory_integrity(path: str | Path) -> tuple[int, str, str]:
    """Reproduce the historical directory digest for legacy recorded evidence."""
    source = Path(path).expanduser()
    if source.is_symlink() or not source.is_dir():
        raise ValidationError(f"legacy directory artifact is unsafe: {source}")
    digest = hashlib.sha256()
    size = 0
    for relative, member in _iter_integrity_files(source):
        digest.update(b"file\0")
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        with member.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                size += len(chunk)
                digest.update(chunk)
    return size, digest.hexdigest(), "directory"


@dataclass(init=False)
class Artifact:
    """A file or directory produced by, or fed into, an analysis.

    Attributes
    ----------
    name
        Unique key within a MuThetaData.
    path
        Location on disk. Not required to exist yet; :meth:`exists` reports it.
    kind
        What sort of thing it is. See :data:`ARTIFACT_KINDS`.
    sample
        Sample this artifact belongs to, when it is per-sample.
    tool
        External tool that produced it, e.g. ``"bakta"``.
    metadata
        Free-form annotations, e.g. assembly N50 or bin completeness. The
        reserved ``artifact_type``, ``integrity_algorithm``, ``sha256``,
        ``size_bytes`` and ``integrity_scope`` keys carry semantic and content
        evidence recorded by :meth:`record_integrity`.
    created
        ISO-8601 UTC timestamp of registration.
    artifact_type
        Optional exact semantic type ID (e.g. ``FeatureTable[Frequency]``)
        recorded by an official format bridge.
        The value is mirrored into ``metadata["artifact_type"]`` so older
        serialized records and callers that treat metadata as the extension
        point remain compatible.
    """

    name: str
    path: Path
    kind: str = "tool_output"
    sample: str | None = None
    tool: str | None = None
    metadata: dict[str, Any] = field(default_factory=dict)
    created: str = field(default_factory=utc_now)

    def __init__(
        self,
        name: str,
        path: Path,
        kind: str = "tool_output",
        sample: str | None = None,
        tool: str | None = None,
        metadata: Mapping[str, Any] | None = None,
        created: str | None = None,
        *,
        artifact_type: str | None = None,
    ) -> None:
        """Create an artifact, optionally declaring its semantic type.

        ``artifact_type`` is keyword-only and appended after the historical
        positional fields, preserving the constructor used by existing
        projects while making typed artifacts discoverable without manually
        editing the metadata mapping.
        """
        self.name = name
        self.path = path
        self.kind = kind
        self.sample = sample
        self.tool = tool
        self.metadata = dict(metadata or {})
        if artifact_type is not None:
            identifier = str(artifact_type).strip()
            if not identifier:
                raise ValidationError("artifact_type must be a non-empty semantic type ID")
            existing = self.metadata.get("artifact_type")
            if existing is not None and str(existing).strip() != identifier:
                raise ValidationError(
                    "artifact_type conflicts with metadata['artifact_type']: "
                    f"{artifact_type!r} != {existing!r}"
                )
            self.metadata["artifact_type"] = identifier
        self.created = utc_now() if created is None else created
        self.__post_init__()

    def __post_init__(self) -> None:
        self.path = Path(self.path).expanduser()

    @property
    def artifact_type(self) -> str | None:
        """Exact semantic type recorded by an official format bridge."""
        value = self.metadata.get("artifact_type")
        return value.strip() if isinstance(value, str) and value.strip() else None

    @property
    def type(self) -> str | None:
        """Alias for :attr:`artifact_type`."""
        return self.artifact_type

    @property
    def sha256(self) -> str | None:
        """Recorded SHA-256 digest, or ``None`` when the artifact is unverified."""
        value = self.metadata.get("sha256")
        return value if isinstance(value, str) and value else None

    @property
    def integrity_recorded(self) -> bool:
        """Whether a complete SHA-256 record is present in metadata."""
        return (
            self.metadata.get("integrity_algorithm") == "sha256"
            and self.sha256 is not None
            and len(self.sha256) == 64
            and all(character in "0123456789abcdef" for character in self.sha256)
            and isinstance(self.metadata.get("size_bytes"), int)
            and not isinstance(self.metadata.get("size_bytes"), bool)
        )

    def exists(self) -> bool:
        """Return whether the path is present on disk."""
        return self.path.exists()

    def size_bytes(self) -> int | None:
        """Return the file size, or the recursive size of a directory.

        Returns ``None`` if the path does not exist.
        """
        if not self.path.exists():
            return None
        if self.path.is_file():
            return self.path.stat().st_size
        return sum(p.stat().st_size for p in self.path.rglob("*") if p.is_file())

    def compute_integrity(self) -> dict[str, Any]:
        """Compute and return content-integrity evidence without mutating metadata."""
        size, digest, scope, framing = _content_integrity(self.path)
        return {
            "integrity_algorithm": "sha256",
            "sha256": digest,
            "size_bytes": size,
            "integrity_scope": scope,
            "integrity_framing": framing,
        }

    def record_integrity(self) -> Artifact:
        """Record a deterministic SHA-256 digest and byte count in metadata."""
        self.metadata.update(self.compute_integrity())
        return self

    def verify_integrity(self, *, require_record: bool = False) -> bool:
        """Verify recorded content evidence, returning ``False`` if absent.

        A mismatch is raised as :class:`ValidationError`; a missing record is
        distinguishable from a mismatch so callers can report unverified legacy
        artifact references without confusing them with corruption.
        """
        algorithm = self.metadata.get("integrity_algorithm")
        expected = self.metadata.get("sha256")
        expected_size = self.metadata.get("size_bytes")
        if algorithm is None and expected is None and expected_size is None:
            if require_record:
                raise ValidationError(f"artifact has no integrity evidence: {self.path}")
            return False
        if algorithm != "sha256" or not isinstance(expected, str) or len(expected) != 64:
            raise ValidationError(f"artifact has invalid SHA-256 integrity evidence: {self.path}")
        if (
            isinstance(expected_size, bool)
            or not isinstance(expected_size, int)
            or expected_size < 0
        ):
            raise ValidationError(f"artifact has invalid recorded size: {self.path}")
        scope = self.metadata.get("integrity_scope")
        framing = self.metadata.get("integrity_framing")
        if framing is None and scope == "directory":
            size, digest, observed_scope = _legacy_directory_integrity(self.path)
            observed = {
                "size_bytes": size,
                "sha256": digest,
                "integrity_scope": observed_scope,
                "integrity_framing": "thetaverse.directory-sha256/v1",
            }
        else:
            observed = self.compute_integrity()
        if observed["size_bytes"] != expected_size or observed["sha256"] != expected:
            raise ValidationError(
                f"artifact integrity mismatch for {self.path}: expected {expected} "
                f"({expected_size} bytes), observed {observed['sha256']} "
                f"({observed['size_bytes']} bytes)"
            )
        if scope is not None and scope != observed["integrity_scope"]:
            raise ValidationError(
                f"artifact integrity scope mismatch for {self.path}: expected {scope!r}, "
                f"observed {observed['integrity_scope']!r}"
            )
        if framing is not None and framing != observed["integrity_framing"]:
            raise ValidationError(
                f"artifact integrity framing mismatch for {self.path}: expected {framing!r}, "
                f"observed {observed['integrity_framing']!r}"
            )
        return True

    def validate(
        self,
        *,
        expected_type: str | Any | None = None,
        require_exists: bool = False,
        require_integrity: bool = False,
    ) -> Artifact:
        """Validate declared semantic type, path existence and integrity evidence."""
        if expected_type is not None and self.artifact_type != str(expected_type):
            raise ValidationError(
                f"artifact semantic type is {self.artifact_type!r}, expected {str(expected_type)!r}"
            )
        if require_exists and not self.path.exists():
            raise ValidationError(f"artifact path does not exist: {self.path}")
        if require_integrity:
            self.verify_integrity(require_record=True)
        return self

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serialisable mapping."""
        return {
            "name": self.name,
            "path": str(self.path),
            "kind": self.kind,
            "sample": self.sample,
            "tool": self.tool,
            "artifact_type": self.artifact_type,
            "metadata": dict(self.metadata),
            "created": self.created,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> Artifact:
        """Rebuild an artifact from :meth:`to_dict` output."""
        metadata = dict(data.get("metadata") or {})
        declared_type = data.get("artifact_type")
        if declared_type is not None and "artifact_type" not in metadata:
            metadata["artifact_type"] = declared_type
        return cls(
            name=data["name"],
            path=Path(data["path"]),
            kind=data.get("kind", "tool_output"),
            sample=data.get("sample"),
            tool=data.get("tool"),
            metadata=metadata,
            created=data.get("created") or utc_now(),
        )

    def __repr__(self) -> str:
        marker = "" if self.exists() else " (missing)"
        owner = f" sample={self.sample}" if self.sample else ""
        return f"Artifact({self.name!r}, kind={self.kind!r}{owner}){marker}"


def _artifact_integrity_status(artifact: Artifact) -> bool | None:
    """Return a compact integrity status for :meth:`MuThetaData.artifact_table`."""
    if "sha256" not in artifact.metadata and "integrity_algorithm" not in artifact.metadata:
        return None
    try:
        return artifact.verify_integrity()
    except (OSError, ValidationError):
        return False


class MuThetaData:
    """A collection of assays and artifacts sharing one sample space.

    Parameters
    ----------
    assays
        Mapping of tdata name to :class:`~thetaverse.core.thetadata.ThetaData`.
    sample_metadata
        Study-level sample table. Sample metadata attached here is broadcast
        onto a ThetaData's ``obs`` by :meth:`sync_sample_metadata`.
    artifacts
        Mapping of artifact name to :class:`Artifact`.
    name
        Study or project label.
    uns
        Project-level unstructured results.

    Notes
    -----
    ``obs`` and ``obs_names`` are compatibility aliases for the project sample
    table and its deterministic union of sample IDs. Use :meth:`copy` before
    mutating a project in an independent branch and :meth:`query_samples` for
    one metadata selection across all assays. ``subset`` and
    ``mtdata[obs, mod]`` apply one aligned slice across selected assays.
    Axis-free project DataFrames are kept in :attr:`tables` rather than being
    coerced into an assay.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData, MuThetaData
    >>> X = pd.DataFrame([[5, 1], [2, 8]], index=["s1", "s2"], columns=["g1", "g2"])
    >>> mtdata = MuThetaData(name="demo")
    >>> _ = mtdata.add_tdata("taxonomy", ThetaData(X, assay_type="taxonomy"))
    >>> sorted(mtdata.tdata_names)
    ['taxonomy']
    >>> mtdata.samples
    ['s1', 's2']
    """

    __slots__ = (
        "assays",
        "artifacts",
        "_sample_metadata",
        "uns",
        "name",
        "provenance",
        "relational",
        "_reader_entity_registration",
    )

    def __init__(
        self,
        assays: Mapping[str, ThetaData] | None = None,
        sample_metadata: pd.DataFrame | None = None,
        artifacts: Mapping[str, Artifact] | None = None,
        *,
        name: str | None = None,
        uns: Mapping[str, Any] | None = None,
        provenance: ProvenanceLog | None = None,
        relational: RelationalState | None = None,
        entities=None,
        relations=None,
        evidence=None,
        provenance_graph=None,
        schema_version=None,
    ):
        self.assays: dict[str, ThetaData] = {}
        for key, tdata in (assays or {}).items():
            registry_name = self._registry_name(key, "assay")
            if not isinstance(tdata, ThetaData):
                raise ValidationError(
                    f"assays[{registry_name!r}] must be a ThetaData, got {type(tdata).__name__}"
                )
            if registry_name in self.assays:
                raise ValidationError(
                    f"Duplicate assay name after string conversion: {registry_name!r}"
                )
            self.assays[registry_name] = tdata

        self.artifacts: dict[str, Artifact] = {}
        for key, artifact in (artifacts or {}).items():
            registry_name = self._registry_name(key, "artifact")
            if not isinstance(artifact, Artifact):
                raise ValidationError(
                    f"artifacts[{registry_name!r}] must be an Artifact, "
                    f"got {type(artifact).__name__}"
                )
            if artifact.name != registry_name:
                raise ValidationError(
                    f"Artifact registry key {registry_name!r} does not match artifact.name "
                    f"{artifact.name!r}"
                )
            if registry_name in self.artifacts:
                raise ValidationError(
                    f"Duplicate artifact name after string conversion: {registry_name!r}"
                )
            self.artifacts[registry_name] = artifact

        self._sample_metadata = pd.DataFrame()
        if sample_metadata is not None:
            self.sample_metadata = sample_metadata
        self.name = name
        self.uns: dict[str, Any] = dict(uns or {})
        self.provenance = provenance.copy() if provenance is not None else ProvenanceLog()
        if relational is not None and any(
            x is not None for x in [entities, relations, evidence, provenance_graph, schema_version]
        ):
            raise ValidationError("supply relational state or separate semantic stores, not both")
        from .spec import THETASPEC_VERSION

        self.relational = (
            relational.copy()
            if relational is not None
            else RelationalState(
                entities=entities,
                relations=relations,
                evidence=evidence,
                provenance_graph=provenance_graph,
                schema_version=schema_version or THETASPEC_VERSION,
            )
        )
        # Reader-typed observations are declarations, not inferred biological
        # relations. Preserve the established reader -> project -> save path.
        self._reader_entity_registration = relational is None and all(
            x is None for x in (entities, relations, evidence, provenance_graph)
        )
        if self._reader_entity_registration:
            for assay in self.assays.values():
                self._register_reader_observations(assay)

    def _register_reader_observations(self, assay):
        if not self._reader_entity_registration:
            return
        if assay.entity_type is None or "reader_contract" not in assay.uns:
            return
        from .relations import EntityStore

        rows = [
            {
                "entity_type": assay.entity_type,
                "entity_id": str(key),
                "declaration_source": "reader_observation",
            }
            for key in assay.obs_names
            if (assay.entity_type, str(key)) not in self.entities.keys
        ]
        if rows:
            self.relational.entities = EntityStore(
                pd.concat([self.entities.table, pd.DataFrame(rows)], ignore_index=True)
            )

    @property
    def entities(self):
        return self.relational.entities

    @property
    def relations(self):
        return self.relational.relations

    @property
    def evidence(self):
        return self.relational.evidence

    @property
    def provenance_graph(self):
        return self.relational.provenance_graph

    @property
    def schema_version(self):
        return self.relational.schema_version

    @property
    def loss_report(self):
        return self.relational.loss_report

    def validate_semantics(self, *, strict=True):
        """Check ThetaSpec 1.0, without treating legacy objects as certified."""
        from .project_tables import validate_project_tables
        from .spec import validate_measurement

        report = self.relational.validate(strict=False)
        validate_project_tables(self)
        for name, assay in self.assays.items():
            for issue in validate_measurement(assay).issues:
                report.issues.append({"assay": name, **issue})
            if assay.entity_type is not None:
                missing = {
                    (assay.entity_type, str(key)) for key in assay.obs_names
                } - self.entities.keys
                if missing:
                    raise ValidationError(
                        f"assay {name!r} has dangling observation entities: {sorted(missing)[:5]}"
                    )
            if "entity_type" in assay.var:
                missing_features = {
                    (str(kind), str(key))
                    for key, kind in assay.var.entity_type.items()
                    if pd.notna(kind)
                } - self.entities.keys
                if missing_features:
                    raise ValidationError(
                        f"assay {name!r} has dangling feature entities: {sorted(missing_features)[:5]}"
                    )
        if strict and report.blocking_issues:
            raise ValidationError(f"ThetaSpec conformance incomplete: {report.blocking_issues[0]}")
        return report

    @staticmethod
    def _registry_name(value: object, kind: str) -> str:
        """Return a non-empty string key for an assay or artifact registry."""
        name = str(value)
        if not name.strip():
            raise ValidationError(f"{kind} name must not be empty")
        return name

    # -- assays ---------------------------------------------------------------

    @property
    def mod(self) -> dict[str, ThetaData]:
        """Alias of :attr:`assays`."""
        return self.assays

    @property
    def mod_names(self) -> list[str]:
        """Names of registered modalities in insertion order."""
        return list(self.assays)

    @property
    def n_mod(self) -> int:
        """Number of registered modalities."""
        return len(self.assays)

    @property
    def is_backed(self) -> bool:
        """Whether at least one assay is backed by a native mmap store."""
        return any(tdata.is_backed for tdata in self.assays.values())

    def close(self) -> None:
        """Close every mmap-backed assay registered in the project.

        In-memory assays are left untouched. The operation is idempotent and
        mirrors :meth:`ThetaData.close`, so a project loaded with
        ``load_mtdata(..., backed=True)`` has one obvious lifecycle boundary.
        """
        for tdata in self.assays.values():
            tdata.close()

    def __enter__(self) -> MuThetaData:
        """Return the project for use as a backed context manager."""
        return self

    def __exit__(self, exc_type: Any, exc_value: Any, traceback: Any) -> None:
        """Close all backed assays when leaving a context manager."""
        self.close()

    @property
    def tdata_names(self) -> list[str]:
        """Names of the registered assays."""
        return list(self.assays)

    def add_tdata(self, name: str, tdata: ThetaData, *, overwrite: bool = False) -> ThetaData:
        """Register a ThetaData and return it.

        Raises
        ------
        KeyError
            If ``name`` is taken and ``overwrite`` is false.
        ValidationError
            If ``tdata`` is not a :class:`ThetaData`.
        """
        name = self._registry_name(name, "assay")
        if not isinstance(tdata, ThetaData):
            raise ValidationError(f"Expected a ThetaData, got {type(tdata).__name__}")
        if name in self.assays and not overwrite:
            raise KeyError(f"{name!r} already exists; pass overwrite=True to replace it")
        self.assays[name] = tdata
        self._register_reader_observations(tdata)
        self.provenance.record("core.add_tdata", tdata=name, shape=list(tdata.shape))
        return tdata

    def get_tdata(self, name: str) -> ThetaData:
        """Return the ThetaData called ``name``.

        Raises
        ------
        KeyError
            If it is not registered, listing what is.
        """
        if name not in self.assays:
            raise KeyError(f"No tdata {name!r}. Available assays: {sorted(self.assays)}")
        return self.assays[name]

    def remove_tdata(self, name: str) -> ThetaData:
        """Unregister and return the ThetaData called ``name``."""
        if name not in self.assays:
            raise KeyError(f"No tdata {name!r}. Available assays: {sorted(self.assays)}")
        return self.assays.pop(name)

    def __getitem__(self, index: Any) -> ThetaData | MuThetaData:
        """Access a modality or slice a project across samples and modalities.

        A string keeps the long-standing ``mtdata["taxonomy"]`` modality
        lookup. Two-axis indexing is also supported:
        ``mtdata[obs, mod]`` returns a new project, where ``obs`` accepts
        labels, integer positions, boolean masks and slices and ``mod``
        accepts modality names, positions, boolean masks and slices.  A
        non-string single selector is shorthand for ``mtdata[obs, :]``.
        """
        if isinstance(index, str):
            return self.get_tdata(index)
        if isinstance(index, tuple):
            if len(index) != 2:
                raise ValidationError("Index must be mtdata[obs] or mtdata[obs, mod]")
            obs_idx, mod_idx = index
            return self.subset(samples=obs_idx, assays=mod_idx)
        return self.subset(samples=index)

    def __contains__(self, name: object) -> bool:
        return name in self.assays

    def __iter__(self) -> Iterator[str]:
        return iter(self.assays)

    def __len__(self) -> int:
        return len(self.assays)

    # -- samples --------------------------------------------------------------

    @property
    def sample_metadata(self) -> pd.DataFrame:
        """Study-level sample table, indexed by sample name."""
        return self._sample_metadata

    @sample_metadata.setter
    def sample_metadata(self, value: pd.DataFrame) -> None:
        if not isinstance(value, pd.DataFrame):
            raise ValidationError(
                f"sample_metadata must be a DataFrame, got {type(value).__name__}"
            )
        frame = value.copy()
        frame.index = frame.index.astype(str)
        if frame.index.has_duplicates:
            raise ValidationError("Duplicate sample names in sample_metadata")
        self._sample_metadata = frame

    @property
    def obs(self) -> pd.DataFrame:
        """Compatibility alias for :attr:`sample_metadata`.

        ``sample_metadata`` remains the canonical name in the metagenomics
        API because it makes the table's scope explicit. The ``obs`` alias
        lets code shared with table-interchange APIs use the familiar spelling
        without creating a second copy or a second source of truth.
        """
        return self._sample_metadata

    @obs.setter
    def obs(self, value: pd.DataFrame) -> None:
        self.sample_metadata = value

    @property
    def obs_names(self) -> pd.Index:
        """Project-level sample names in deterministic first-seen order."""
        return pd.Index(self.samples, name="sample")

    @property
    def n_obs(self) -> int:
        """Number of unique samples across assays and project metadata."""
        return len(self.samples)

    @property
    def var_names(self) -> pd.Index:
        """Global modality-concatenated feature names.

        Features remain owned by their assay. The project-level axis is a
        deterministic concatenation in assay insertion order, so identical
        feature labels in two modalities are intentionally retained twice,
        matching the combined project-level feature axis rather than silently
        merging biology from different annotation spaces.
        """
        names: list[str] = []
        for tdata in self.assays.values():
            names.extend(str(feature) for feature in tdata.var_names)
        return pd.Index(names, name="feature")

    @property
    def var(self) -> pd.DataFrame:
        """Combined feature annotations across modalities.

        Each row remains owned by its assay and follows :attr:`var_names`.
        When modalities share feature labels, annotation columns are
        namespaced with ``"<modality>:"``; disjoint feature spaces keep their
        original column names. The returned frame is a detached aggregate, so
        edit ``assays[name].var`` to change a source annotation table.
        """
        if not self.assays:
            return pd.DataFrame(index=pd.Index([], name="feature"))

        feature_owners: dict[str, set[str]] = {}
        for name, tdata in self.assays.items():
            for feature in tdata.var_names:
                feature_owners.setdefault(str(feature), set()).add(name)
        shared_features = {feature for feature, owners in feature_owners.items() if len(owners) > 1}

        frames: list[pd.DataFrame] = []
        for name, tdata in self.assays.items():
            frame = tdata.var.copy()
            frame.index = pd.Index(frame.index.astype(str), name="feature")
            if shared_features and len(frame.columns):
                # MuData namespaces annotation columns when the feature axis
                # intersects; preserving names for disjoint assays keeps the
                # aggregate pleasant to consume.
                overlaps_shared_features = bool(set(frame.index.astype(str)) & shared_features)
                renamed = [
                    f"{name}:{column}" if overlaps_shared_features else str(column)
                    for column in frame.columns
                ]
                frame.columns = pd.Index(renamed)
            else:
                frame.columns = pd.Index([str(column) for column in frame.columns])
            frames.append(frame)
        return pd.concat(frames, axis=0, sort=False)

    @property
    def n_vars(self) -> int:
        """Total number of variables across all modalities."""
        return len(self.var_names)

    @property
    def shape(self) -> tuple[int, int]:
        """Combined ``(n_obs, n_vars)`` shape across the project axes."""
        return self.n_obs, self.n_vars

    @staticmethod
    def _validate_chunk_size(chunk_size: int) -> int:
        """Validate a project observation chunk size."""
        if isinstance(chunk_size, (bool, np.bool_)) or not isinstance(
            chunk_size, (int, np.integer)
        ):
            raise ValidationError("chunk_size must be a positive integer")
        value = int(chunk_size)
        if value <= 0:
            raise ValidationError("chunk_size must be a positive integer")
        return value

    def iter_obs_chunks(
        self,
        chunk_size: int = 10_000,
        *,
        missing: str = "ignore",
    ) -> Iterator[MuThetaData]:
        """Iterate over aligned project blocks across all modalities.

        Samples follow the deterministic project order returned by
        :attr:`samples`. Each yielded :class:`MuThetaData` carries the
        corresponding project metadata, assays and per-sample artifacts. With
        ``missing="ignore"`` (the default), assays that do not contain every
        project sample contribute the rows they do contain; ``"raise"`` makes
        heterogeneous sample spaces an error.
        """
        if missing not in {"ignore", "raise"}:
            raise ValidationError("missing must be 'ignore' or 'raise'")
        size = self._validate_chunk_size(chunk_size)
        samples = self.samples
        for start in range(0, len(samples), size):
            end = min(start + size, len(samples))
            yield self.subset(samples=samples[start:end], missing=missing)

    @property
    def samples(self) -> list[str]:
        """Union of every sample name across the assays and the sample table."""
        names: list[str] = []
        seen: set[str] = set()
        entity_samples = self.entities.table
        if "subset_context_only" in entity_samples:
            entity_samples = entity_samples.loc[~entity_samples.subset_context_only.eq(True)]
        for source in (
            *(
                tdata.obs_names
                for tdata in self.assays.values()
                if tdata.entity_type in {None, "Sample"}
            ),
            self._sample_metadata.index,
            entity_samples.loc[entity_samples.entity_type.eq("Sample"), "entity_id"],
        ):
            for sample in source:
                if sample not in seen:
                    seen.add(sample)
                    names.append(str(sample))
        return names

    def common_samples(self) -> list[str]:
        """Samples present in *every* registered tdata, in first-assay order."""
        assays = [a for a in self.assays.values() if a.entity_type in {None, "Sample"}]
        if not assays:
            return []
        shared = set(assays[0].obs_names)
        for tdata in assays[1:]:
            shared &= set(tdata.obs_names)
        return [s for s in assays[0].obs_names if s in shared]

    def sync_sample_metadata(self, *, columns: list[str] | None = None) -> MuThetaData:
        """Broadcast :attr:`sample_metadata` onto every tdata's ``obs``.

        Columns already present on a ThetaData's ``obs`` are overwritten, so the
        project table stays authoritative.

        Parameters
        ----------
        columns
            Restrict the broadcast to these columns. Defaults to all of them.
        """
        if self._sample_metadata.empty:
            return self
        selected = (
            self._sample_metadata if columns is None else self._sample_metadata[list(columns)]
        )
        for tdata in self.assays.values():
            if tdata.entity_type not in {None, "Sample"}:
                continue
            aligned = selected.reindex(tdata.obs_names)
            obs = tdata.obs.drop(columns=[c for c in aligned.columns if c in tdata.obs.columns])
            tdata.obs = pd.concat([obs, aligned], axis=1)
        self.provenance.record(
            "core.sync_sample_metadata",
            columns=list(selected.columns),
            n_assays=len(self.assays),
        )
        return self

    @staticmethod
    def _resolve_assays(selector: Any, names: list[str]) -> list[str]:
        """Resolve a modality selector against ``names`` with stable ordering."""
        if selector is Ellipsis:
            return list(names)
        if isinstance(selector, slice):
            return list(names[selector])
        if isinstance(selector, str):
            requested: list[Any] = [selector]
        elif isinstance(selector, (int, np.integer)):
            requested = [names[int(selector)]]
        elif isinstance(selector, (bool, np.bool_)):
            raise ValidationError(
                "Scalar boolean selector is not valid for assays; pass a boolean mask"
            )
        else:
            values = np.asarray(selector)
            if values.ndim != 1:
                raise ValidationError(
                    f"Selector for assays must be one-dimensional, got {values.ndim} dimensions"
                )
            if values.dtype == bool:
                if len(values) != len(names):
                    raise ValidationError(
                        f"Boolean mask for assays has length {len(values)}, expected {len(names)}"
                    )
                return [name for name, keep in zip(names, values, strict=True) if keep]
            if np.issubdtype(values.dtype, np.integer):
                try:
                    return [names[int(position)] for position in values.tolist()]
                except IndexError as exc:
                    raise IndexError("assay position is out of range") from exc
            requested = values.tolist()

        resolved = [str(value) for value in requested]
        missing = [name for name in resolved if name not in names]
        if missing:
            raise KeyError(f"assay names not found: {missing[:5]}; available: {names}")
        # MuData modalities are a mapping, so duplicate selectors should not
        # duplicate a modality in the result. Preserve first occurrence.
        return list(dict.fromkeys(resolved))

    def _resolve_samples(self, selector: Any) -> list[str]:
        """Resolve a sample selector while retaining unknown labels for ignore mode."""
        names = self.samples
        if selector is Ellipsis:
            return list(names)
        if isinstance(selector, slice):
            return list(names[selector])
        if isinstance(selector, str):
            return [selector]
        if isinstance(selector, (int, np.integer)):
            try:
                return [names[int(selector)]]
            except IndexError as exc:
                raise IndexError("sample position is out of range") from exc
        if isinstance(selector, (bool, np.bool_)):
            raise ValidationError(
                "Scalar boolean selector is not valid for samples; pass a boolean mask"
            )
        values = np.asarray(selector)
        if values.ndim != 1:
            raise ValidationError(
                f"Selector for samples must be one-dimensional, got {values.ndim} dimensions"
            )
        if values.dtype == bool:
            if len(values) != len(names):
                raise ValidationError(
                    f"Boolean mask for samples has length {len(values)}, expected {len(names)}"
                )
            return [name for name, keep in zip(names, values, strict=True) if keep]
        if np.issubdtype(values.dtype, np.integer):
            try:
                return [names[int(position)] for position in values.tolist()]
            except IndexError as exc:
                raise IndexError("sample position is out of range") from exc
        return [str(value) for value in values.tolist()]

    def _subset_resolved(
        self,
        samples: list[str],
        assays: list[str],
        *,
        missing: str,
    ) -> MuThetaData:
        """Build a project subset without appending a subset provenance record."""
        selected_assays: dict[str, ThetaData] = {}
        for name in assays:
            tdata = self.assays[name]
            if tdata.entity_type not in {None, "Sample"}:
                selected_assays[name] = tdata.copy()
                continue
            present = [sample for sample in samples if sample in tdata.obs_names]
            if missing == "raise" and len(present) != len(samples):
                absent = [sample for sample in samples if sample not in tdata.obs_names]
                raise KeyError(f"Assay {name!r} is missing sample(s): {absent[:5]}")
            selected_assays[name] = tdata.subset(obs=present)

        metadata = (
            self._sample_metadata.reindex(
                [sample for sample in samples if sample in self._sample_metadata.index]
            )
            if not self._sample_metadata.empty
            else self._sample_metadata
        )
        result = MuThetaData(
            assays=selected_assays,
            sample_metadata=metadata,
            artifacts={
                key: Artifact(
                    name=artifact.name,
                    path=artifact.path,
                    kind=artifact.kind,
                    sample=artifact.sample,
                    tool=artifact.tool,
                    metadata=_copy.deepcopy(artifact.metadata),
                    created=artifact.created,
                )
                for key, artifact in self.artifacts.items()
                if artifact.sample is None or artifact.sample in samples
            },
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
            relational=self.relational,
        )
        available = set(self.entities.ids("Sample"))
        if available:
            result = result.subset_entities({"Sample": [s for s in samples if s in available]})
        return result

    def subset(
        self,
        samples: Any = slice(None),
        assays: Any = slice(None),
        *,
        missing: str = "ignore",
    ) -> MuThetaData:
        """Return a project sliced across its sample and modality axes.

        This is the project-level counterpart of ``ThetaData.subset`` and
        supports the project-level two-axis idiom, e.g. ``mtdata[mask, ["arg"]]``.
        ``missing="ignore"`` keeps each assay's available sample subset;
        ``missing="raise"`` requires every selected assay to contain every
        requested sample.
        """
        if missing not in {"ignore", "raise"}:
            raise ValidationError("missing must be 'ignore' or 'raise'")
        resolved_samples = self._resolve_samples(samples)
        resolved_assays = self._resolve_assays(assays, self.mod_names)
        result = self._subset_resolved(resolved_samples, resolved_assays, missing=missing)
        result.provenance.record(
            "core.subset_project",
            n_samples=len(resolved_samples),
            n_assays=len(resolved_assays),
            missing=missing,
        )
        return result

    def copy(self) -> MuThetaData:
        """Return a deep, independent copy of the project.

        Assays, project metadata, artifacts, unstructured results and the
        provenance sequence are all detached from the source.  Artifact paths
        remain references to the same external files (copying a project must
        not duplicate multi-gigabyte reads or MAG directories), while each
        :class:`Artifact` record and its metadata mapping is copied.

        Returns
        -------
        MuThetaData
            An independent project with the same assay and artifact registry.
        """
        artifacts = {
            name: Artifact(
                name=artifact.name,
                path=artifact.path,
                kind=artifact.kind,
                sample=artifact.sample,
                tool=artifact.tool,
                metadata=_copy.deepcopy(artifact.metadata),
                created=artifact.created,
            )
            for name, artifact in self.artifacts.items()
        }
        return MuThetaData(
            assays={name: tdata.copy() for name, tdata in self.assays.items()},
            sample_metadata=self._sample_metadata.copy(),
            artifacts=artifacts,
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
            relational=self.relational,
        )

    def subset_entities(self, selectors) -> MuThetaData:
        """Subset typed entities and cascade relations/owned loci atomically.

        Opaque project tables are retained as archival inputs, not interpreted
        as current entity stores. Query the canonical stores after subsetting.
        """
        result = self.copy()
        result.relational = self.relational.subset(selectors)
        from .project_tables import filter_project_tables

        tables = filter_project_tables(self, result.relational)
        if self._table_registry():
            result.uns["tables"] = tables
        keys = result.entities.keys
        context = result.entities.table
        context_keys = set(
            zip(
                context.loc[
                    context.get("subset_context_only", pd.Series(False, index=context.index)).eq(
                        True
                    ),
                    "entity_type",
                ],
                context.loc[
                    context.get("subset_context_only", pd.Series(False, index=context.index)).eq(
                        True
                    ),
                    "entity_id",
                ],
            )
        )
        known_types = {kind for kind, _ in self.entities.keys}
        for name, assay in result.assays.items():
            obs = [
                key
                for key in assay.obs_names
                if (assay.entity_type not in known_types or (assay.entity_type, str(key)) in keys)
                and (assay.entity_type, str(key)) not in context_keys
            ]
            var = list(assay.var_names)
            if "entity_type" in assay.var:
                var = [
                    key
                    for key in var
                    if pd.isna(assay.var.loc[key, "entity_type"])
                    or (str(assay.var.loc[key, "entity_type"]), str(key)) in keys
                ]
            result.assays[name] = assay.subset(obs=obs, var=var)
        if "Sample" in selectors:
            result._sample_metadata = result._sample_metadata.loc[
                result._sample_metadata.index.isin(selectors["Sample"])
            ].copy()
        result.artifacts = {
            name: artifact
            for name, artifact in result.artifacts.items()
            if artifact.sample is None or artifact.sample in result.samples
        }
        result.validate_semantics(strict=False)
        result.provenance.record(
            "core.subset_entities", selectors={k: list(v) for k, v in selectors.items()}
        )
        return result

    def query_samples(
        self,
        expression: str,
        *,
        engine: str | None = None,
        parser: str | None = None,
        local_dict: Mapping[str, Any] | None = None,
        missing: str = "ignore",
    ) -> MuThetaData:
        """Return a project restricted by a pandas sample-metadata query.

        The expression follows :meth:`pandas.DataFrame.query`, for example
        ``"treatment == 'case' and day >= 7"``.  Selection is performed once
        against the project-level metadata and then applied to every assay and
        per-sample artifact, keeping the sample contract explicit.  ``@name``
        variables may be supplied through ``local_dict``.

        Parameters
        ----------
        expression
            Non-empty pandas query expression over
            :attr:`sample_metadata` columns.
        engine, parser
            Optional pandas query backend options.  They are passed through
            unchanged so callers can choose ``"python"`` for expressions that
            numexpr cannot evaluate.
        local_dict
            Optional values referenced by ``@name`` in ``expression``.
        missing
            Forwarded to :meth:`subset_samples`: ``"ignore"`` permits assays
            with a different sample subset, while ``"raise"`` requires every
            assay to contain every selected sample.

        Raises
        ------
        ValidationError
            If project metadata is absent, the expression is blank or pandas
            cannot evaluate it.
        """
        if not isinstance(expression, str) or not expression.strip():
            raise ValidationError("sample query expression must be a non-empty string")
        if self._sample_metadata.empty:
            raise ValidationError(
                "sample_metadata is empty; add project metadata before querying samples"
            )
        try:
            query_kwargs: dict[str, Any] = {"local_dict": dict(local_dict or {})}
            if engine is not None:
                query_kwargs["engine"] = engine
            if parser is not None:
                query_kwargs["parser"] = parser
            selected = self._sample_metadata.query(expression, **query_kwargs)
        except (
            KeyError,
            ValueError,
            TypeError,
            SyntaxError,
            pd.errors.UndefinedVariableError,
        ) as exc:
            raise ValidationError(f"could not evaluate sample query {expression!r}: {exc}") from exc

        result = self.subset_samples(selected.index.tolist(), missing=missing)
        result.provenance.record(
            "core.query_samples",
            expression=expression,
            n_selected=len(selected),
            missing=missing,
        )
        return result

    # -- project tables -------------------------------------------------------

    def _table_registry(self, *, create: bool = False) -> dict[str, pd.DataFrame]:
        """Return the project-level DataFrame registry in ``uns['tables']``.

        Pairwise comparisons, MAG quality reports and membership assignments
        do not have a sample × feature axis. Keeping them as ordinary project
        tables avoids inventing a dummy observation or silently changing the
        meaning of an assay. The registry lives in ``uns`` so existing
        persistence and AnnData/MuData bridges carry it along.
        """
        raw = self.uns.get("tables")
        if raw is None:
            if not create:
                return {}
            raw = {}
            self.uns["tables"] = raw
        if not isinstance(raw, dict):
            raise ValidationError(
                "uns['tables'] must be a mapping of table name to pandas DataFrame"
            )
        invalid = [name for name, value in raw.items() if not isinstance(value, pd.DataFrame)]
        if invalid:
            raise ValidationError(
                "uns['tables'] contains non-DataFrame value(s): "
                f"{[str(name) for name in invalid[:5]]}"
            )
        duplicate_columns = {
            str(name): value.columns[value.columns.duplicated()].unique().tolist()
            for name, value in raw.items()
            if value.columns.has_duplicates
        }
        if duplicate_columns:
            raise ValidationError(
                "uns['tables'] contains table(s) with duplicate columns: "
                f"{dict(list(duplicate_columns.items())[:5])}"
            )
        return raw

    @property
    def tables(self) -> dict[str, pd.DataFrame]:
        """Project-level tabular results keyed by their canonical names.

        Unlike :attr:`assays`, these frames intentionally have no sample or
        feature axis. Typical examples are MAG quality, pairwise ANI and MAG
        assignment tables discovered by :func:`thetaverse.io.read_mtdata`.
        """
        # Return the live mapping, matching ``mtdata.assays`` semantics. An
        # empty registry is created lazily so ``mtdata.tables[name] = frame``
        # is also a supported low-level operation.
        return self._table_registry(create=True)

    @property
    def table_names(self) -> list[str]:
        """Names of project-level tables in insertion order."""
        return list(self._table_registry())

    def add_table(
        self,
        name: str,
        table: pd.DataFrame,
        *,
        overwrite: bool = False,
        metadata: Mapping[str, Any] | None = None,
    ) -> pd.DataFrame:
        """Register a project-level DataFrame and return the stored table.

        ``add_table`` is the explicit escape hatch for real tabular outputs
        that are not assays. It copies the frame before registration, so a
        caller can safely reuse or mutate its input after adding it. Optional
        ``metadata`` is stored under ``attrs['thetaverse_table']`` and is
        carried through project serialization beside the table values.
        """
        name = self._registry_name(name, "table")
        if not isinstance(table, pd.DataFrame):
            raise ValidationError(f"Expected a pandas DataFrame, got {type(table).__name__}")
        if table.columns.has_duplicates:
            duplicates = table.columns[table.columns.duplicated()].unique().tolist()
            raise ValidationError(f"table {name!r} has duplicate column(s): {duplicates[:5]}")
        if metadata is not None and not isinstance(metadata, Mapping):
            raise ValidationError("table metadata must be a mapping or None")
        registry = self._table_registry(create=True)
        if name in registry and not overwrite:
            raise KeyError(f"{name!r} already exists; pass overwrite=True to replace it")
        stored = table.copy()
        if metadata is not None:
            stored.attrs["thetaverse_table"] = _copy.deepcopy(dict(metadata))
        registry[name] = stored
        self.provenance.record("core.add_table", table=name, shape=list(stored.shape))
        return stored

    def get_table(self, name: str) -> pd.DataFrame:
        """Return a project-level table by name."""
        registry = self._table_registry()
        if name not in registry:
            raise KeyError(f"No project table {name!r}. Available tables: {sorted(registry)}")
        return registry[name]

    def remove_table(self, name: str) -> pd.DataFrame:
        """Unregister and return a project-level table."""
        registry = self._table_registry()
        if name not in registry:
            raise KeyError(f"No project table {name!r}. Available tables: {sorted(registry)}")
        return registry.pop(name)

    def validate(
        self,
        *,
        allow_negative: bool = False,
        allow_nan: bool = False,
        require_common_samples: bool = False,
        require_metadata: bool = False,
        require_artifacts: bool = False,
        require_artifact_integrity: bool = False,
    ) -> MuThetaData:
        """Check every assay and optional project-wide sample contract.

        Each registered :class:`ThetaData` is validated with the same numeric
        and aligned-field rules as :meth:`ThetaData.validate`.  Projects may
        intentionally contain assays over different sample subsets, so exact
        sample-space equality is opt-in through ``require_common_samples``.
        Likewise, ``require_metadata`` makes missing project-level metadata a
        hard error instead of allowing an analysis to proceed with implicit
        missing values after :meth:`sync_sample_metadata`.

        Parameters
        ----------
        allow_negative, allow_nan
            Forwarded to each assay's :meth:`ThetaData.validate`.
        require_common_samples
            Require every assay to contain exactly the first assay's samples,
            in any order. Empty projects satisfy this condition.
        require_metadata
            Require a non-empty project sample table and metadata for every
            sample in every assay.
        require_artifacts
            Require every registered artifact path to exist.
        require_artifact_integrity
            Require every registered artifact to carry matching SHA-256
            evidence. This implies ``require_artifacts``.

        Returns
        -------
        MuThetaData
            ``self``, so the check composes naturally in a pipeline.

        Raises
        ------
        ValidationError
            If an assay, sample-space contract or metadata requirement fails.
        """
        for name, tdata in self.assays.items():
            try:
                tdata.validate(allow_negative=allow_negative, allow_nan=allow_nan)
            except ValidationError as exc:
                raise ValidationError(f"Assay {name!r} failed validation: {exc}") from exc

        # Project tables are intentionally axis-free, but they still have a
        # concrete contract: a mapping of named DataFrames. Direct low-level
        # edits through ``mtdata.tables`` are checked here before a pipeline
        # consumes or persists the project.
        self._table_registry()

        if require_artifacts or require_artifact_integrity:
            self.validate_artifacts(
                require_exists=require_artifacts or require_artifact_integrity,
                require_integrity=require_artifact_integrity,
            )

        if require_common_samples and self.assays:
            names = list(self.assays)
            reference = set(self.assays[names[0]].obs_names)
            for name in names[1:]:
                observed = set(self.assays[name].obs_names)
                if observed != reference:
                    missing = sorted(reference - observed)
                    extra = sorted(observed - reference)
                    raise ValidationError(
                        f"Assay {name!r} does not share the common sample space; "
                        f"missing={missing[:5]}, extra={extra[:5]}"
                    )

        if require_metadata:
            if self._sample_metadata.empty:
                raise ValidationError(
                    "sample_metadata is empty; populate it before requiring project metadata"
                )
            if self._sample_metadata.columns.has_duplicates:
                duplicates = self._sample_metadata.columns[
                    self._sample_metadata.columns.duplicated()
                ].unique()
                raise ValidationError(
                    f"Duplicate sample_metadata column(s): {duplicates.tolist()[:5]}"
                )
            available = set(self._sample_metadata.index)
            for name, tdata in self.assays.items():
                missing = [sample for sample in tdata.obs_names if sample not in available]
                if missing:
                    raise ValidationError(
                        f"Assay {name!r} has sample(s) without project metadata: {missing[:5]}"
                    )
        return self

    def subset_samples(self, samples: list[str], *, missing: str = "ignore") -> MuThetaData:
        """Return a new project restricted to ``samples``.

        Parameters
        ----------
        samples
            Sample names to keep.
        missing
            ``"ignore"`` drops requested samples that a ThetaData lacks;
            ``"raise"`` raises instead.
        """
        if missing not in {"ignore", "raise"}:
            raise ValidationError("missing must be 'ignore' or 'raise'")
        wanted = [str(s) for s in samples]
        mtdata = self._subset_resolved(wanted, self.mod_names, missing=missing)
        mtdata.provenance.record("core.subset_samples", n_samples=len(wanted))
        return mtdata

    # -- artifacts ------------------------------------------------------------

    def add_artifact(
        self,
        name: str,
        path: str | os.PathLike[str],
        *,
        kind: str = "tool_output",
        sample: str | None = None,
        tool: str | None = None,
        overwrite: bool = False,
        artifact_type: str | None = None,
        checksum: bool = False,
        **metadata: Any,
    ) -> Artifact:
        """Register a file or directory and return the :class:`Artifact`.

        The path is not required to exist; registering an expected output
        before a tool runs is a normal way to describe a pipeline. Supplying
        ``artifact_type`` validates its registered semantic ID and
        ``checksum=True`` records SHA-256 evidence immediately (and therefore
        requires an existing path).
        """
        name = self._registry_name(name, "artifact")
        if name in self.artifacts and not overwrite:
            raise KeyError(f"Artifact {name!r} already exists; pass overwrite=True to replace it")
        if artifact_type is not None:
            if not isinstance(artifact_type, str) or not artifact_type.strip():
                raise ValidationError("artifact_type must be a non-empty semantic type ID")
            metadata["artifact_type"] = artifact_type.strip()
        artifact = Artifact(
            name=name, path=Path(path), kind=kind, sample=sample, tool=tool, metadata=metadata
        )
        if artifact_type is not None:
            # Validate the declaration and suffix even when this is a planned
            # output whose path does not exist yet. ``checksum=True`` below is
            # the explicit opt-in for requiring content now.
            artifact.validate()
        if checksum:
            artifact.record_integrity()
        self.artifacts[name] = artifact
        self.provenance.record("core.add_artifact", artifact=name, kind=kind, path=str(path))
        return artifact

    def validate_artifacts(
        self,
        *,
        require_exists: bool = False,
        require_integrity: bool = False,
    ) -> MuThetaData:
        """Validate every registered artifact and return ``self``.

        Unregistered or untyped paths remain valid project references by
        default, preserving the ability to describe future tool outputs. A
        release/export boundary can call this method with both flags enabled
        to fail closed unless each artifact is typed and content-addressed.
        """
        for name, artifact in self.artifacts.items():
            try:
                artifact.validate(
                    require_exists=require_exists,
                    require_integrity=require_integrity,
                )
            except (ValidationError, TypeError) as exc:
                raise ValidationError(f"Artifact {name!r} failed validation: {exc}") from exc
        return self

    def get_artifact(self, name: str) -> Artifact:
        """Return the artifact called ``name``."""
        if name not in self.artifacts:
            raise KeyError(f"No artifact {name!r}. Available: {sorted(self.artifacts)}")
        return self.artifacts[name]

    def list_artifacts(
        self,
        *,
        kind: str | None = None,
        sample: str | None = None,
        tool: str | None = None,
        artifact_type: str | None = None,
    ) -> list[Artifact]:
        """Return artifacts matching every supplied filter."""
        results = list(self.artifacts.values())
        if kind is not None:
            results = [a for a in results if a.kind == kind]
        if sample is not None:
            results = [a for a in results if a.sample == sample]
        if tool is not None:
            results = [a for a in results if a.tool == tool]
        if artifact_type is not None:
            results = [a for a in results if a.artifact_type == artifact_type]
        return results

    def artifact_table(self) -> pd.DataFrame:
        """Return the artifact registry as a DataFrame, one row per artifact."""
        columns = ["kind", "sample", "tool", "path", "exists", "size_bytes"]
        typed = any(
            artifact.artifact_type is not None
            or "sha256" in artifact.metadata
            or "integrity_algorithm" in artifact.metadata
            for artifact in self.artifacts.values()
        )
        if typed:
            columns.extend(["artifact_type", "sha256", "integrity_verified"])
        if not self.artifacts:
            # Index the empty frame the same way as the populated one, so a
            # caller's .loc/.index code does not change behaviour purely
            # because the registry happens to be empty.
            empty = pd.DataFrame(columns=["name", *columns])
            return empty.set_index("name")
        rows = []
        for artifact in self.artifacts.values():
            rows.append(
                {
                    "name": artifact.name,
                    "kind": artifact.kind,
                    "sample": artifact.sample,
                    "tool": artifact.tool,
                    "path": str(artifact.path),
                    "exists": artifact.exists(),
                    "size_bytes": artifact.size_bytes(),
                    **(
                        {
                            "artifact_type": artifact.artifact_type,
                            "sha256": artifact.metadata.get("sha256"),
                            "integrity_verified": _artifact_integrity_status(artifact),
                        }
                        if typed
                        else {}
                    ),
                }
            )
        return pd.DataFrame(rows).set_index("name")

    # -- provenance -----------------------------------------------------------

    def record(self, operation: str, /, **parameters: Any) -> ProvenanceRecord | None:
        """Append a project-level provenance record."""
        return self.provenance.record(operation, **parameters)

    def full_provenance(self) -> pd.DataFrame:
        """Return every provenance record, project- and assay-level, as a table."""
        rows: list[dict[str, Any]] = []
        for record in self.provenance:
            rows.append({"scope": "project", **record.to_dict()})
        for tdata_name, tdata in self.assays.items():
            for record in tdata.provenance:
                rows.append({"scope": f"tdata:{tdata_name}", **record.to_dict()})
        if not rows:
            return pd.DataFrame(columns=["scope", "operation", "timestamp"])
        return pd.DataFrame(rows).sort_values("timestamp", kind="stable").reset_index(drop=True)

    # -- serialisation --------------------------------------------------------

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-friendly mapping of the whole mtdata."""
        # Match the native persistence encoder so project-level result tables
        # (including ``uns['tables']``) remain real pandas objects after a
        # JSON round trip instead of becoming repr strings.
        from ..io._serialize import _json_safe

        return {
            "thetaverse_object": "MuThetaData",
            "name": self.name,
            "assays": {k: v.to_dict() for k, v in self.assays.items()},
            "sample_metadata": {
                "index": [str(i) for i in self._sample_metadata.index],
                "columns": [str(c) for c in self._sample_metadata.columns],
                "data": self._sample_metadata.to_numpy().tolist(),
            },
            "artifacts": {k: v.to_dict() for k, v in self.artifacts.items()},
            "uns": _json_safe(self.uns),
            "provenance": self.provenance.to_list(),
            "relational": _json_safe(self.relational.to_payload()),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> MuThetaData:
        """Rebuild a :class:`MuThetaData` from :meth:`to_dict` output."""
        tag = data.get("thetaverse_object")
        if tag not in {None, "MuThetaData"}:
            raise ValidationError(f"Cannot rebuild MuThetaData from thetaverse_object={tag!r}")
        metadata_payload = data.get("sample_metadata") or {"index": [], "columns": [], "data": []}
        metadata = pd.DataFrame(
            metadata_payload["data"],
            index=metadata_payload["index"],
            columns=metadata_payload["columns"],
        )
        from ..io._serialize import _json_restore

        return cls(
            assays={k: ThetaData.from_dict(v) for k, v in (data.get("assays") or {}).items()},
            sample_metadata=metadata,
            artifacts={k: Artifact.from_dict(v) for k, v in (data.get("artifacts") or {}).items()},
            name=data.get("name"),
            uns=_json_restore(data.get("uns") or {}),
            provenance=ProvenanceLog.from_list(list(data.get("provenance") or [])),
            relational=RelationalState.from_payload(_json_restore(data.get("relational"))),
        )

    # -- display --------------------------------------------------------------

    def __repr__(self) -> str:
        label = f" {self.name!r}" if self.name else ""
        lines = [f"MuThetaData{label} with {len(self.assays)} tdata(s)"]
        for name, tdata in self.assays.items():
            lines.append(f"    {name}: [{tdata.assay_type}] {tdata.n_obs} x {tdata.n_vars}")
        if self.artifacts:
            kinds: dict[str, int] = {}
            for artifact in self.artifacts.values():
                kinds[artifact.kind] = kinds.get(artifact.kind, 0) + 1
            summary = ", ".join(f"{k}={v}" for k, v in sorted(kinds.items()))
            lines.append(f"    artifacts: {len(self.artifacts)} ({summary})")
        if not self._sample_metadata.empty:
            lines.append(
                f"    sample_metadata: {self._sample_metadata.shape[0]} sample(s), "
                f"{self._sample_metadata.shape[1]} field(s)"
            )
        return "\n".join(lines)
