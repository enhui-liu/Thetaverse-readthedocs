"""Persist and reload :class:`ThetaData` and :class:`MuThetaData` objects.

Objects are stored as a directory of plain text plus one JSON manifest, rather
than a pickle. That keeps results readable by other tools, diffable in version
control, and safe to load from an untrusted source.

Layout of a saved dense tdata::

    taxonomy.tvtdata/
        manifest.json        # assay_type, name, uns, provenance, layer index
        X.tsv                # samples x features
        obs.tsv, var.tsv     # annotations
        layers/<name>.tsv
        obsm/<name>.tsv
        varm/<name>.tsv
        obsp/<name>.tsv

``SparseThetaData`` saves use ``X.npz`` and ``<group>/<name>.npz`` for CSR
slots, with a ``storage`` manifest section; dense TSV saves remain unchanged.
When ``backed=True`` is requested, sparse slots use raw ``*.data.npy``,
``*.indices.npy``, ``*.indptr.npy`` and ``*.shape.npy`` sidecars while dense
slots use one ``*.npy`` payload, so ``load_tdata(..., backed=True)`` can map
both representations without copying. Backed ``obsm`` slots also receive a
small ``*.columns.json`` sidecar so named embedding coordinates survive the
round trip; older backed saves without that sidecar use ``dimension`` labels.

A saved project nests one such directory per tdata under ``assays/``.
"""

from __future__ import annotations

import json
import os
import shutil
import tempfile
import time
import uuid
from collections.abc import Callable, Iterable, Mapping
from contextlib import suppress
from hashlib import sha256
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.muthetadata import Artifact, MuThetaData
from ..core.provenance import ProvenanceLog
from ..core.thetadata import SparseThetaData, ThetaData, _SparseMatrixView

__all__ = [
    "save_tdata",
    "load_tdata",
    "save_mtdata",
    "load_mtdata",
    "migrate_tdata",
    "migrate_mtdata",
]

_logger = get_logger("io")

TDATA_SUFFIX = ".tvtdata"
MTDATA_SUFFIX = ".tvmtdata"
_FORMAT_VERSION = 1
_SLUG_LIMIT = 100
_INTEGRITY_ALGORITHM = "sha256"


def _write_frame(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t")


def _write_dense_backed(value: Any, path: Path) -> None:
    """Write a dense two-dimensional table as one mmap-compatible ``.npy``."""
    if not isinstance(value, pd.DataFrame):
        raise TypeError(f"value {type(value).__name__} is not a dense DataFrame")
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, value.to_numpy(dtype=float, copy=False))


def _sparse_matrix(value: Any) -> Any | None:
    """Return a CSR matrix for a native sparse value, or ``None``."""
    if not hasattr(value, "to_scipy"):
        return None
    try:
        matrix = value.to_scipy(copy=False)
    except (AttributeError, TypeError, ValueError):
        return None
    try:
        from scipy import sparse

        if sparse.issparse(matrix):
            return sparse.csr_matrix(matrix, copy=False)
    except ImportError:
        return None
    return None


def _write_sparse(value: Any, path: Path) -> None:
    """Write a native sparse matrix as a portable SciPy ``.npz`` payload."""
    matrix = _sparse_matrix(value)
    if matrix is None:
        raise TypeError(f"value {type(value).__name__} is not a sparse matrix")
    path.parent.mkdir(parents=True, exist_ok=True)
    from scipy import sparse

    sparse.save_npz(path, matrix, compressed=True)


def _backed_paths(base: Path) -> tuple[Path, Path, Path, Path]:
    """Return raw CSR sidecar paths for a logical matrix stem."""
    prefix = str(base)
    return (
        Path(f"{prefix}.data.npy"),
        Path(f"{prefix}.indices.npy"),
        Path(f"{prefix}.indptr.npy"),
        Path(f"{prefix}.shape.npy"),
    )


def _write_sparse_backed(value: Any, base: Path) -> None:
    """Write CSR arrays as mmap-compatible uncompressed ``.npy`` sidecars."""
    matrix = _sparse_matrix(value)
    if matrix is None:
        raise TypeError(f"value {type(value).__name__} is not a sparse matrix")
    data_path, indices_path, indptr_path, shape_path = _backed_paths(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    np.save(data_path, np.asarray(matrix.data))
    np.save(indices_path, np.asarray(matrix.indices))
    np.save(indptr_path, np.asarray(matrix.indptr))
    np.save(shape_path, np.asarray(matrix.shape, dtype=np.int64))


def _read_frame(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t", index_col=0)
    frame.index = frame.index.astype(str)
    return frame


def _read_dense_backed(path: Path, *, source: Path, field: str) -> tuple[np.ndarray, Any]:
    """Map one dense numeric ``.npy`` sidecar and return its mmap handle."""
    if not path.is_file():
        raise ParserError(str(source), f"manifest requires missing {field} file: {path.name}")
    try:
        array = np.load(path, mmap_mode="r", allow_pickle=False)
        if array.ndim != 2:
            raise ValueError("dense backed payload must be two-dimensional")
        if not np.issubdtype(array.dtype, np.number):
            raise ValueError("dense backed payload must be numeric")
    except (OSError, ValueError, TypeError) as exc:
        raise ParserError(str(path), f"could not map {field}: {exc}") from exc
    return array, array


def _dense_view(array: np.ndarray, *, index: pd.Index, columns: pd.Index) -> pd.DataFrame:
    """Create a labelled DataFrame without copying a mapped dense array."""
    if array.shape != (len(index), len(columns)):
        raise ValidationError(
            f"dense backed matrix shape {array.shape} does not match labels "
            f"({len(index)}, {len(columns)})"
        )
    return pd.DataFrame(array, index=index, columns=columns, copy=False)


def _write_obsm_columns(value: Any, path: Path) -> None:
    """Persist named ``obsm`` coordinates beside a backed matrix payload."""
    columns = getattr(value, "columns", None)
    if columns is None:
        raise TypeError(f"value {type(value).__name__} has no coordinate columns")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            {
                "values": _json_safe(list(columns)),
                "name": _json_safe(columns.name),
            },
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )


def _read_obsm_columns(
    path: Path,
    *,
    source: Path,
    width: int,
) -> pd.Index:
    """Read backed ``obsm`` coordinate labels, with legacy fallback."""
    if not path.is_file():
        return pd.Index(range(width), name="dimension")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ParserError(str(path), f"could not read obsm columns: {exc}") from exc
    if isinstance(payload, dict):
        values = payload.get("values")
        name = _json_restore(payload.get("name"))
    else:  # Compatibility with the first backed-obsm implementation.
        values = payload
        name = None
    if not isinstance(values, list) or len(values) != width:
        raise ParserError(
            str(source),
            f"obsm columns must be a list with {width} entries: {path.name}",
        )
    return pd.Index([_json_restore(column) for column in values], name=name)


def _write_varm_columns(value: Any, path: Path) -> None:
    """Persist named ``varm`` coordinates beside a backed matrix payload."""
    _write_obsm_columns(value, path)


def _read_varm_columns(
    path: Path,
    *,
    source: Path,
    width: int,
) -> pd.Index:
    """Read backed ``varm`` coordinate labels with the legacy fallback."""
    return _read_obsm_columns(path, source=source, width=width)


def _read_sparse(path: Path, *, source: Path, field: str) -> Any:
    """Read and validate a CSR ``.npz`` payload."""
    if not path.is_file():
        raise ParserError(str(source), f"manifest requires missing {field} file: {path.name}")
    try:
        from scipy import sparse

        matrix = sparse.load_npz(path)
    except (OSError, ValueError, TypeError, ImportError) as exc:
        raise ParserError(str(path), f"could not read {field}: {exc}") from exc
    if not sparse.issparse(matrix) or matrix.ndim != 2:
        raise ParserError(str(path), f"{field} sparse payload must be a 2-D matrix")
    return sparse.csr_matrix(matrix, copy=False)


def _read_sparse_backed(base: Path, *, source: Path, field: str) -> tuple[Any, tuple[Any, ...]]:
    """Map raw CSR sidecars and return ``(matrix, mmap_handles)``."""
    paths = _backed_paths(base)
    labels = ("data", "indices", "indptr", "shape")
    for path, label in zip(paths, labels, strict=True):
        if not path.is_file():
            raise ParserError(
                str(source),
                f"manifest requires missing {field} {label} file: {path.name}",
            )
    try:
        arrays = tuple(np.load(path, mmap_mode="r", allow_pickle=False) for path in paths)
        data, indices, indptr, shape = arrays
        if shape.ndim != 1 or shape.size != 2:
            raise ValueError("shape sidecar must contain exactly two dimensions")
        if any(array.ndim != 1 for array in (data, indices, indptr)):
            raise ValueError("CSR data, indices and indptr sidecars must be one-dimensional")
        if not np.issubdtype(data.dtype, np.number):
            raise ValueError("CSR data sidecar must be numeric")
        if not np.issubdtype(indices.dtype, np.integer) or not np.issubdtype(
            indptr.dtype, np.integer
        ):
            raise ValueError("CSR index sidecars must contain integers")
        rows, columns = (int(value) for value in shape.tolist())
        if rows < 0 or columns < 0 or len(indptr) != rows + 1:
            raise ValueError("CSR shape and indptr lengths are inconsistent")
        if int(indptr[0]) != 0 or int(indptr[-1]) != len(data) or len(indices) != len(data):
            raise ValueError("CSR index pointers are inconsistent with data")
        if len(indices) and (int(indices.min()) < 0 or int(indices.max()) >= columns):
            raise ValueError("CSR column indices are outside the matrix shape")
        from scipy import sparse

        matrix = sparse.csr_matrix((data, indices, indptr), shape=(rows, columns), copy=False)
    except (OSError, ValueError, TypeError, ImportError) as exc:
        raise ParserError(str(base), f"could not map backed {field}: {exc}") from exc
    return matrix, arrays


def _close_mmaps(arrays: Iterable[Any]) -> None:
    """Best-effort close for temporary mmap arrays used by an in-memory load."""
    for array in arrays:
        mmap = getattr(array, "_mmap", None)
        if mmap is not None:
            with suppress(BufferError, OSError, ValueError):
                mmap.close()


def _remove_path(path: Path) -> None:
    """Remove one known file or directory without following directory symlinks."""
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.exists():
        shutil.rmtree(path)


def _atomic_directory_write(
    destination: Path,
    *,
    overwrite: bool,
    writer: Callable[[Path], None],
) -> None:
    """Build a directory beside its destination, then install it atomically.

    When overwriting, the previous directory is moved aside until the new save
    is complete. A failed write therefore leaves an existing valid save intact.
    """
    if destination.exists() and not overwrite:
        raise FileExistsError(f"{destination} already exists; pass overwrite=True to replace it")

    destination.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{destination.name}.tmp-", dir=destination.parent))
    backup: Path | None = None
    try:
        writer(staging)
        if destination.exists() or destination.is_symlink():
            if not overwrite:  # Protect against a destination created during the write.
                raise FileExistsError(
                    f"{destination} already exists; pass overwrite=True to replace it"
                )
            backup = destination.with_name(f".{destination.name}.backup-{uuid.uuid4().hex}")
            _replace_with_retry(destination, backup)
        _replace_with_retry(staging, destination)
    except BaseException:
        _remove_path(staging)
        if backup is not None and (backup.exists() or backup.is_symlink()):
            _remove_path(destination)
            _replace_with_retry(backup, destination)
        raise
    else:
        if backup is not None:
            _remove_path(backup)


def _replace_with_retry(source: Path, destination: Path) -> None:
    """Bound Windows access/sharing-lock retries; preserve permanent failures.

    Payload files are already closed. A temporary external directory lock must
    not turn a complete staging write into a failed save. Other OS errors are
    raised immediately; exhausting retries uses the existing rollback path.
    """
    for attempt in range(6):
        try:
            source.replace(destination)
            return
        except PermissionError as exc:
            if getattr(exc, "winerror", None) not in {5, 32} or attempt == 5:
                raise
            time.sleep(0.05 * (2**attempt))


def _write_manifest(manifest: Mapping[str, Any], destination: Path) -> None:
    destination.write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")


def _sha256_file(path: Path) -> tuple[int, str]:
    """Return ``(bytes, sha256)`` for one regular file.

    Reading in chunks keeps persistence usable for projects that grow beyond
    the small tutorial fixtures without loading every table into memory a
    second time.
    """
    digest = sha256()
    size = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            size += len(chunk)
            digest.update(chunk)
    return size, digest.hexdigest()


def _integrity_index(root: Path) -> dict[str, Any]:
    """Build a deterministic integrity index for a staged save.

    The manifest is intentionally excluded: hashing it would be circular,
    while all payload files (including nested assay manifests) are covered.
    Relative POSIX paths make the index portable across operating systems.
    """
    files: dict[str, dict[str, Any]] = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path == root / "manifest.json":
            continue
        size, digest = _sha256_file(path)
        files[path.relative_to(root).as_posix()] = {
            "bytes": size,
            "sha256": digest,
        }
    return {"algorithm": _INTEGRITY_ALGORITHM, "files": files}


def _integrity_relative_path(raw: Any, *, source: Path) -> Path:
    """Validate one relative path from an integrity index."""
    if not isinstance(raw, str) or not raw or raw.startswith(("/", "\\")):
        raise ParserError(str(source), f"invalid integrity path: {raw!r}")
    if "\\" in raw:
        raise ParserError(str(source), f"invalid integrity path: {raw!r}")
    parts = raw.split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise ParserError(str(source), f"unsafe integrity path: {raw!r}")
    for part in parts:
        _manifest_component(part, source=source, field="integrity")
    return Path(*parts)


def _verify_integrity(source: Path, manifest: Mapping[str, Any]) -> None:
    """Verify a save's optional payload checksums before parsing its tables.

    Saves produced before checksum indexes were introduced remain readable;
    a missing ``integrity`` field therefore means "legacy, unverified" rather
    than an error. New malformed or mismatching indexes fail closed with a
    :class:`ParserError`.
    """
    raw = manifest.get("integrity")
    if raw is None:
        return
    if not isinstance(raw, dict):
        raise ParserError(str(source), "manifest field 'integrity' must be an object")
    if raw.get("algorithm") != _INTEGRITY_ALGORITHM:
        raise ParserError(
            str(source),
            f"unsupported integrity algorithm {raw.get('algorithm')!r}; "
            f"expected {_INTEGRITY_ALGORITHM!r}",
        )
    files = raw.get("files")
    if not isinstance(files, dict):
        raise ParserError(str(source), "manifest integrity 'files' must be an object")
    for raw_path, expected in files.items():
        relative = _integrity_relative_path(raw_path, source=source)
        if not isinstance(expected, dict):
            raise ParserError(str(source), f"invalid integrity entry for {raw_path!r}")
        expected_bytes = expected.get("bytes")
        expected_sha = expected.get("sha256")
        if (
            isinstance(expected_bytes, bool)
            or not isinstance(expected_bytes, int)
            or expected_bytes < 0
            or not isinstance(expected_sha, str)
            or len(expected_sha) != 64
            or any(c not in "0123456789abcdef" for c in expected_sha)
        ):
            raise ParserError(str(source), f"invalid integrity entry for {raw_path!r}")
        path = _safe_child(source, *relative.parts)
        # ``load_mtdata`` has always accepted the historical bare-slug assay
        # layout (``assays/taxonomy``). A user may migrate a new save by
        # renaming the nested directory, so verify the same payload under that
        # documented alias before declaring it missing.
        if (
            not path.is_file()
            and len(relative.parts) >= 2
            and relative.parts[0] == "assays"
            and relative.parts[1].endswith(TDATA_SUFFIX)
        ):
            bare_slug = relative.parts[1][: -len(TDATA_SUFFIX)]
            path = _safe_child(source, "assays", bare_slug, *relative.parts[2:])
        if not path.is_file():
            raise ParserError(str(source), f"integrity file is missing: {raw_path}")
        try:
            observed_bytes, observed_sha = _sha256_file(path)
        except (OSError, UnicodeError) as exc:
            raise ParserError(str(path), f"could not hash integrity file: {exc}") from exc
        if observed_bytes != expected_bytes or observed_sha != expected_sha:
            raise ParserError(
                str(source),
                f"integrity mismatch for {raw_path}: expected {expected_sha} "
                f"({expected_bytes} bytes), observed {observed_sha} ({observed_bytes} bytes)",
            )


def _load_manifest(source: Path, expected_format: str) -> dict[str, Any]:
    manifest_path = _safe_child(source, "manifest.json")
    if not manifest_path.is_file():
        label = "project" if expected_format.endswith("mtdata") else "tdata"
        raise ParserError(str(source), f"no manifest.json; this is not a ThetaVerse {label}")
    try:
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ParserError(str(manifest_path), f"invalid JSON manifest: {exc}") from exc
    if not isinstance(payload, dict):
        raise ParserError(str(manifest_path), "manifest must contain a JSON object")
    if payload.get("format") != expected_format:
        raise ParserError(
            str(manifest_path),
            f"expected format {expected_format!r}, got {payload.get('format')!r}",
        )
    version = payload.get("format_version", 0)
    if isinstance(version, bool) or not isinstance(version, int) or version < 0:
        raise ParserError(str(manifest_path), f"invalid format_version {version!r}")
    if version > _FORMAT_VERSION:
        raise ParserError(
            str(source),
            f"written by format version {version}, but this ThetaVerse understands "
            f"up to {_FORMAT_VERSION}. Upgrade thetaverse to read it.",
        )
    return payload


def _safe_child(root: Path, *components: str) -> Path:
    """Resolve a manifest-derived child while keeping it beneath ``root``."""
    candidate = root.joinpath(*components)
    try:
        candidate.resolve(strict=False).relative_to(root.resolve())
    except (OSError, RuntimeError, ValueError) as exc:
        raise ParserError(
            str(root), f"unsafe path outside the saved directory: {candidate}"
        ) from exc
    return candidate


def _manifest_component(value: Any, *, source: Path, field: str) -> str:
    """Validate a manifest value that is used as one filesystem component."""
    if not isinstance(value, str) or not value or value in {".", ".."}:
        raise ParserError(str(source), f"invalid {field} path component: {value!r}")
    if "/" in value or "\\" in value or Path(value).name != value:
        raise ParserError(str(source), f"unsafe {field} path component: {value!r}")
    return value


def _read_required_frame(path: Path, *, source: Path, field: str) -> pd.DataFrame:
    if not path.is_file():
        raise ParserError(str(source), f"manifest requires missing {field} file: {path.name}")
    try:
        return _read_frame(path)
    except (OSError, UnicodeError, pd.errors.ParserError, ValueError) as exc:
        raise ParserError(str(path), f"could not read {field}: {exc}") from exc


def _manifest_index(manifest: Mapping[str, Any], group: str, source: Path) -> dict[str, str]:
    raw = manifest.get(group, {})
    if raw is None:  # Historical manifests sometimes used null for empty groups.
        raw = {}
    if not isinstance(raw, dict):
        raise ParserError(str(source), f"manifest field {group!r} must be an object")
    index: dict[str, str] = {}
    for raw_slug, raw_key in raw.items():
        slug = _manifest_component(raw_slug, source=source, field=group)
        if not isinstance(raw_key, str) or not raw_key:
            raise ParserError(str(source), f"manifest {group!r} contains an invalid key")
        if raw_key in index.values():
            raise ParserError(str(source), f"manifest {group!r} repeats key {raw_key!r}")
        index[slug] = raw_key
    return index


def _annotation_dtype_specs(frame: pd.DataFrame) -> dict[str, dict[str, Any]]:
    """Describe annotation columns whose dtype cannot survive a TSV round trip."""
    specs: dict[str, dict[str, Any]] = {}
    for column, dtype in frame.dtypes.items():
        if isinstance(dtype, pd.CategoricalDtype):
            categories = [str(value) for value in dtype.categories.tolist()]
            specs[str(column)] = {
                "dtype": "category",
                "categories": categories,
                "ordered": bool(dtype.ordered),
            }
        elif pd.api.types.is_bool_dtype(dtype):
            specs[str(column)] = {"dtype": "bool"}
    return specs


def _apply_annotation_dtypes(
    source: Path, manifest: Mapping[str, Any], *, obs: pd.DataFrame, var: pd.DataFrame
) -> None:
    """Restore categorical and boolean annotation dtypes recorded at save time."""
    raw = manifest.get("annotation_dtypes") or {}
    if not isinstance(raw, dict):
        raise ParserError(str(source), "manifest field 'annotation_dtypes' must be an object")
    for field, frame in (("obs", obs), ("var", var)):
        specs = raw.get(field) or {}
        if not isinstance(specs, dict):
            raise ParserError(str(source), "annotation_dtypes entries must be objects")
        for column, spec in specs.items():
            if column not in frame.columns:
                raise ParserError(str(source), f"annotation_dtypes names missing column {column!r}")
            if not isinstance(spec, dict):
                raise ParserError(str(source), f"annotation_dtypes spec for {column!r} is invalid")
            try:
                if spec.get("dtype") == "category":
                    categories = list(spec.get("categories") or [])
                    if not categories:
                        raise ValueError("empty categories")
                    frame[column] = (
                        frame[column]
                        .astype(str)
                        .astype(pd.CategoricalDtype(categories, ordered=bool(spec.get("ordered"))))
                    )
                elif spec.get("dtype") == "bool":
                    mapped = frame[column].map(
                        {"True": True, "False": False, True: True, False: False}
                    )
                    if mapped.isna().any():
                        raise ValueError("non-boolean values")
                    frame[column] = mapped.astype(bool)
                else:
                    raise ValueError(f"unsupported dtype {spec.get('dtype')!r}")
            except (KeyError, TypeError, ValueError) as exc:
                raise ParserError(
                    str(source), f"cannot restore dtype of column {column!r}: {exc}"
                ) from exc


def save_tdata(
    tdata: ThetaData,
    path: str | os.PathLike[str],
    *,
    overwrite: bool = False,
    backed: bool = False,
) -> Path:
    """Write a ThetaData to a ``.tvtdata`` directory.

    Parameters
    ----------
    tdata
        The tdata to save.
    path
        Destination directory. ``.tvtdata`` is appended if absent.
    overwrite
        Replace an existing directory. Without it, an existing path raises.
    backed
        Write mmap-compatible ``.npy`` payloads for the active matrix and
        aligned matrix slots. CSR values use four sidecars; dense numeric
        values use one sidecar. ``load_tdata(..., backed=True)`` maps these
        arrays read-only, while annotations and ``uns`` remain ordinary
        in-memory tables.

    Returns
    -------
    Path
        The directory written.

    Raises
    ------
    FileExistsError
        If the destination exists and ``overwrite`` is false.
    """
    destination = Path(path).expanduser()
    if destination.suffix != TDATA_SUFFIX:
        destination = destination.with_name(destination.name + TDATA_SUFFIX)

    def _write(staging: Path) -> None:
        storage: dict[str, Any] = {"layers": {}, "obsm": {}, "varm": {}, "obsp": {}}
        if _sparse_matrix(tdata.X) is not None:
            if backed:
                _write_sparse_backed(tdata.X, staging / "X")
                storage["X"] = "csr_backed"
            else:
                _write_sparse(tdata.X, staging / "X.npz")
                storage["X"] = "csr"
        else:
            if backed:
                _write_dense_backed(tdata.X, staging / "X.npy")
                storage["X"] = "dense_backed"
            else:
                _write_frame(tdata.X, staging / "X.tsv")
        _write_frame(tdata.obs, staging / "obs.tsv")
        _write_frame(tdata.var, staging / "var.tsv")
        # TSV annotations cannot carry dtypes; cluster labels and flags coming
        # back from external ecosystems would silently change type. Record the
        # lossy dtypes in the manifest so load can restore them exactly.
        annotation_dtypes = {
            field: _annotation_dtype_specs(getattr(tdata, field)) for field in ("obs", "var")
        }
        indexes = {
            "layers": _slug_index(tdata.layers),
            "obsm": _slug_index(tdata.obsm),
            "varm": _slug_index(tdata.varm),
            "obsp": _slug_index(tdata.obsp),
        }
        mappings = {
            "layers": tdata.layers,
            "obsm": tdata.obsm,
            "varm": tdata.varm,
            "obsp": tdata.obsp,
        }
        for group, index in indexes.items():
            for slug, key in index.items():
                value = mappings[group][key]
                if _sparse_matrix(value) is not None:
                    if backed:
                        _write_sparse_backed(value, staging / group / slug)
                        storage[group][slug] = "csr_backed"
                    else:
                        _write_sparse(value, staging / group / f"{slug}.npz")
                        storage[group][slug] = "csr"
                else:
                    if backed:
                        _write_dense_backed(value, staging / group / f"{slug}.npy")
                        storage[group][slug] = "dense_backed"
                    else:
                        _write_frame(value, staging / group / f"{slug}.tsv")
                if group == "varm" or (group == "obsm" and backed):
                    column_writer = _write_obsm_columns if group == "obsm" else _write_varm_columns
                    column_writer(value, staging / group / f"{slug}.columns.json")

        manifest: dict[str, Any] = {
            "format": "thetaverse-tdata",
            "format_version": _FORMAT_VERSION,
            "assay_type": tdata.assay_type,
            "name": tdata.name,
            "shape": list(tdata.shape),
            **indexes,
            "uns": _json_safe(tdata.uns),
            "provenance": tdata.provenance.to_list(),
            "integrity": _integrity_index(staging),
        }
        if "X" in storage or any(storage[group] for group in ("layers", "obsm", "varm", "obsp")):
            manifest["storage"] = storage
        if any(annotation_dtypes.values()):
            manifest["annotation_dtypes"] = annotation_dtypes
        _write_manifest(manifest, staging / "manifest.json")

    _atomic_directory_write(destination, overwrite=overwrite, writer=_write)
    _logger.info("saved tdata to %s", destination)
    return destination


def load_tdata(path: str | os.PathLike[str], *, backed: bool = False) -> ThetaData:
    """Read a ThetaData written by :func:`save_tdata`.

    Parameters
    ----------
    backed
        Open a save produced with ``save_tdata(..., backed=True)`` without
        copying the active matrix arrays into memory. The returned
        ``ThetaData`` (or ``SparseThetaData`` for CSR storage) is read-only at
        the array level and owns memory maps until :meth:`close` (or a context
        manager exit). Legacy TSV/NPZ saves remain available through the
        default ``backed=False`` path.

    Raises
    ------
    ParserError
        If the directory is missing its manifest or was written by a newer
        format version.
    """
    source = Path(path).expanduser()
    if not source.is_dir():
        raise FileNotFoundError(f"Not a saved tdata directory: {source}")
    manifest = _load_manifest(source, "thetaverse-tdata")
    _verify_integrity(source, manifest)
    backing_handles: list[Any] = []
    try:
        obs = _read_required_frame(_safe_child(source, "obs.tsv"), source=source, field="obs")
        var = _read_required_frame(_safe_child(source, "var.tsv"), source=source, field="var")
        _apply_annotation_dtypes(source, manifest, obs=obs, var=var)
        storage = manifest.get("storage") or {}
        if not isinstance(storage, dict):
            raise ParserError(str(source), "manifest field 'storage' must be an object")
        x_storage = storage.get("X")
        sparse_x = x_storage in {"csr", "csr_backed"}
        if backed and x_storage not in {"csr_backed", "dense_backed"}:
            raise ParserError(
                str(source),
                "backed=True requires a save written with save_tdata(..., backed=True)",
            )
        if x_storage == "csr_backed":
            x, x_handles = _read_sparse_backed(_safe_child(source, "X"), source=source, field="X")
            if backed:
                backing_handles.extend(x_handles)
            else:
                x = x.copy()
                _close_mmaps(x_handles)
        elif sparse_x:
            x = _read_sparse(_safe_child(source, "X.npz"), source=source, field="X")
        elif x_storage == "dense_backed":
            x, handle = _read_dense_backed(_safe_child(source, "X.npy"), source=source, field="X")
            if backed:
                backing_handles.append(handle)
            else:
                x = np.array(x, copy=True)
                _close_mmaps((handle,))
        else:
            x = _read_required_frame(_safe_child(source, "X.tsv"), source=source, field="X")

        uns = _json_restore(manifest.get("uns") or {})
        provenance = ProvenanceLog.from_list(manifest.get("provenance") or [])
        if x_storage == "csr_backed" and backed:
            tdata: ThetaData = SparseThetaData._from_backed(
                _SparseMatrixView._from_csr(x, index=obs.index, columns=var.index, readonly=True),
                obs=obs,
                var=var,
                assay_type=manifest.get("assay_type", "feature"),
                name=manifest.get("name"),
                uns=uns,
                provenance=provenance,
                backing_handles=(),
            )
        elif x_storage == "dense_backed" and backed:
            tdata = ThetaData._from_backed(
                _dense_view(x, index=obs.index, columns=var.index),
                obs=obs,
                var=var,
                assay_type=manifest.get("assay_type", "feature"),
                name=manifest.get("name"),
                uns=uns,
                provenance=provenance,
                backing_handles=(),
            )
        elif sparse_x:
            tdata = SparseThetaData(
                x,
                obs=obs,
                var=var,
                obs_names=obs.index,
                var_names=var.index,
                assay_type=manifest.get("assay_type", "feature"),
                name=manifest.get("name"),
                uns=uns,
                provenance=provenance,
            )
        else:
            tdata = ThetaData(
                x,
                obs=obs,
                var=var,
                assay_type=manifest.get("assay_type", "feature"),
                name=manifest.get("name"),
                uns=uns,
                provenance=provenance,
            )
        expected_shape = manifest.get("shape")
        if expected_shape is not None and expected_shape != list(tdata.shape):
            raise ParserError(
                str(source),
                f"manifest shape {expected_shape!r} does not match X shape {list(tdata.shape)!r}",
            )
        for group, mapping in (
            ("layers", tdata.layers),
            ("obsm", tdata.obsm),
            ("varm", tdata.varm),
            ("obsp", tdata.obsp),
        ):
            for slug, key in _manifest_index(manifest, group, source).items():
                group_storage = storage.get(group, {})
                if group_storage is not None and not isinstance(group_storage, dict):
                    raise ParserError(str(source), f"manifest storage {group!r} must be an object")
                expected_rows = tdata.var_names if group == "varm" else tdata.obs_names
                expected_columns = (
                    tdata.var_names
                    if group == "layers"
                    else (
                        tdata.obs_names if group == "obsp" else pd.Index(range(0), name="dimension")
                    )
                )
                column_reader = _read_obsm_columns if group == "obsm" else _read_varm_columns
                if isinstance(group_storage, dict) and group_storage.get(slug) == "dense_backed":
                    dense_matrix, handle = _read_dense_backed(
                        _safe_child(source, group, f"{slug}.npy"),
                        source=source,
                        field=f"{group}[{key!r}]",
                    )
                    if group in {"obsm", "varm"}:
                        expected_columns = column_reader(
                            _safe_child(source, group, f"{slug}.columns.json"),
                            source=source,
                            width=dense_matrix.shape[1],
                        )
                    if backed:
                        backing_handles.append(handle)
                        mapping[key] = _dense_view(
                            dense_matrix,
                            index=expected_rows,
                            columns=expected_columns,
                        )
                    else:
                        mapping[key] = _dense_view(
                            dense_matrix,
                            index=expected_rows,
                            columns=expected_columns,
                        ).copy()
                        _close_mmaps((handle,))
                elif isinstance(group_storage, dict) and group_storage.get(slug) == "csr_backed":
                    if not backed:
                        # The default in-memory reader may consume backed saves
                        # too; constructing a regular CSR here keeps that API
                        # backwards-compatible while avoiding mmap lifetime
                        # surprises for callers who did not opt in.
                        backed_matrix, handles = _read_sparse_backed(
                            _safe_child(source, group, slug),
                            source=source,
                            field=f"{group}[{key!r}]",
                        )
                        backed_columns = (
                            column_reader(
                                _safe_child(source, group, f"{slug}.columns.json"),
                                source=source,
                                width=backed_matrix.shape[1],
                            )
                            if group in {"obsm", "varm"}
                            else (tdata.var_names if group == "layers" else expected_rows)
                        )
                        mapping[key] = _SparseMatrixView._from_csr(
                            backed_matrix,
                            index=expected_rows,
                            columns=backed_columns,
                        ).copy()
                        # ``copy`` above deliberately severs mmap references
                        # for the non-backed API; release the temporary handles.
                        _close_mmaps(handles)
                    else:
                        backed_matrix, handles = _read_sparse_backed(
                            _safe_child(source, group, slug),
                            source=source,
                            field=f"{group}[{key!r}]",
                        )
                        backing_handles.extend(handles)
                        backed_columns = (
                            column_reader(
                                _safe_child(source, group, f"{slug}.columns.json"),
                                source=source,
                                width=backed_matrix.shape[1],
                            )
                            if group in {"obsm", "varm"}
                            else (tdata.var_names if group == "layers" else expected_rows)
                        )
                        mapping[key] = _SparseMatrixView._from_csr(
                            backed_matrix,
                            index=expected_rows,
                            columns=backed_columns,
                            readonly=True,
                        )
                elif isinstance(group_storage, dict) and group_storage.get(slug) == "csr":
                    matrix = _read_sparse(
                        _safe_child(source, group, f"{slug}.npz"),
                        source=source,
                        field=f"{group}[{key!r}]",
                    )
                    if group in {"obsm", "varm"}:
                        mapping[key] = _SparseMatrixView._from_csr(
                            matrix,
                            index=expected_rows,
                            columns=column_reader(
                                _safe_child(source, group, f"{slug}.columns.json"),
                                source=source,
                                width=matrix.shape[1],
                            ),
                        )
                    else:
                        mapping[key] = matrix
                else:
                    frame_path = _safe_child(source, group, f"{slug}.tsv")
                    frame = _read_required_frame(
                        frame_path, source=source, field=f"{group}[{key!r}]"
                    )
                    if (
                        group in {"obsm", "varm"}
                        and _safe_child(source, group, f"{slug}.columns.json").is_file()
                    ):
                        frame.columns = column_reader(
                            _safe_child(source, group, f"{slug}.columns.json"),
                            source=source,
                            width=frame.shape[1],
                        )
                    mapping[key] = frame
        if backed and x_storage in {"csr_backed", "dense_backed"}:
            # Layers are loaded after the object is constructed, so attach the
            # complete mmap handle set only once every slot has been mapped.
            tdata._backing_handles = tuple(backing_handles)
    except ParserError:
        _close_mmaps(backing_handles)
        raise
    except Exception as exc:
        _close_mmaps(backing_handles)
        raise ParserError(str(source), f"invalid tdata contents: {exc}") from exc
    return tdata


def _migration_destination(
    source: Path,
    destination: str | os.PathLike[str] | None,
    suffix: str,
) -> Path:
    """Resolve a migration destination while preserving the save suffix."""
    if destination is None:
        target = source
        # ``load_*`` accepts historical bare directories; write the migrated
        # copy under the current explicit suffix rather than replacing a
        # directory whose name may be referenced by another project.
        if target.suffix != suffix:
            target = target.with_name(target.name + suffix)
        return target
    return Path(destination).expanduser()


def migrate_tdata(
    source: str | os.PathLike[str],
    destination: str | os.PathLike[str] | None = None,
    *,
    overwrite: bool = False,
) -> Path:
    """Rewrite a legacy or unverified tdata save with current guarantees.

    The source is loaded through the normal parser (including any existing
    integrity checks), then written through :func:`save_tdata`. Values, labels,
    aligned fields, ``uns`` and provenance are preserved; the resulting copy
    uses the current suffix and receives an integrity index. When ``destination``
    is omitted, a historical bare directory is migrated beside itself as
    ``<name>.tvtdata``; an already suffixed save is replaced atomically only
    when ``overwrite=True``.
    """
    source_path = Path(source).expanduser()
    tdata = load_tdata(source_path)
    target = _migration_destination(source_path, destination, TDATA_SUFFIX)
    if target.resolve() == source_path.resolve() and not overwrite:
        # Keep the same safety rule as save_tdata while giving a migration
        # caller an actionable message for in-place upgrades.
        raise FileExistsError(f"{target} already exists; pass overwrite=True to migrate in place")
    return save_tdata(
        tdata, target, overwrite=overwrite or target.resolve() == source_path.resolve()
    )


def save_mtdata(
    mtdata: MuThetaData,
    path: str | os.PathLike[str],
    *,
    overwrite: bool = False,
    backed: bool = False,
) -> Path:
    """Write a MuThetaData to a ``.tvmtdata`` directory.

    Each tdata is saved as a nested ``.tvtdata`` directory; artifacts are
    recorded by path in the manifest and are **not** copied, so saving a
    project never duplicates a multi-gigabyte tool output. ``backed=True``
    uses mmap-compatible raw payloads for both dense and sparse assays;
    heterogeneous projects preserve each assay's storage type.
    """
    mtdata.validate_semantics(strict=False)
    destination = Path(path).expanduser()
    if destination.suffix != MTDATA_SUFFIX:
        destination = destination.with_name(destination.name + MTDATA_SUFFIX)

    def _write(staging: Path) -> None:
        assay_dir = staging / "assays"
        assay_dir.mkdir()
        assay_slugs = _slug_index(mtdata.assays)
        for slug, name in assay_slugs.items():
            assay = mtdata.assays[name]
            save_tdata(assay, assay_dir / slug, backed=backed)

        if not mtdata.sample_metadata.empty:
            _write_frame(mtdata.sample_metadata, staging / "sample_metadata.tsv")

        manifest = {
            "format": "thetaverse-mtdata",
            "format_version": _FORMAT_VERSION,
            "name": mtdata.name,
            "assays": assay_slugs,
            "artifacts": {k: v.to_dict() for k, v in mtdata.artifacts.items()},
            "uns": _json_safe(mtdata.uns),
            "provenance": mtdata.provenance.to_list(),
            "relational": _json_safe(mtdata.relational.to_payload()),
            "integrity": _integrity_index(staging),
        }
        _write_manifest(manifest, staging / "manifest.json")

    _atomic_directory_write(destination, overwrite=overwrite, writer=_write)
    _logger.info("saved project to %s (%d tdata(s))", destination, len(mtdata.assays))
    return destination


def load_mtdata(path: str | os.PathLike[str], *, backed: bool = False) -> MuThetaData:
    """Read a project written by :func:`save_mtdata`.

    Artifact paths are restored as recorded; they are not checked for
    existence, so a project saved on one machine loads on another and reports
    missing artifacts via :meth:`Artifact.exists`. Pass ``backed=True`` to
    retain mmap-backed dense or CSR assays; close the returned project (or use
    it as a context manager) when finished.
    """
    source = Path(path).expanduser()
    if not source.is_dir():
        raise FileNotFoundError(f"Not a saved project directory: {source}")
    manifest = _load_manifest(source, "thetaverse-mtdata")
    _verify_integrity(source, manifest)
    try:
        assays = {}
        for slug, name in _manifest_index(manifest, "assays", source).items():
            # Accept the historical bare "<slug>" layout as well as the
            # current "<slug>.tvtdata" directory.
            nested = _safe_child(source, "assays", f"{slug}{TDATA_SUFFIX}")
            if not nested.is_dir():
                nested = _safe_child(source, "assays", slug)
            if not nested.is_dir():
                raise ParserError(
                    str(source), f"manifest requires missing assay directory for {name!r}"
                )
            nested_manifest = _load_manifest(nested, "thetaverse-tdata")
            nested_storage = nested_manifest.get("storage") or {}
            nested_backed = (
                backed
                and isinstance(nested_storage, dict)
                and nested_storage.get("X") in {"csr_backed", "dense_backed"}
            )
            assays[name] = load_tdata(nested, backed=nested_backed)

        metadata_path = _safe_child(source, "sample_metadata.tsv")
        metadata = (
            _read_required_frame(metadata_path, source=source, field="sample_metadata")
            if metadata_path.is_file()
            else None
        )
        raw_artifacts = manifest.get("artifacts", {})
        if raw_artifacts is None:  # Preserve compatibility with early manifests.
            raw_artifacts = {}
        if not isinstance(raw_artifacts, dict):
            raise ParserError(str(source), "manifest field 'artifacts' must be an object")
        from ..core.relations import RelationalState

        return MuThetaData(
            assays=assays,
            sample_metadata=metadata,
            artifacts={k: Artifact.from_dict(v) for k, v in raw_artifacts.items()},
            name=manifest.get("name"),
            uns=_json_restore(manifest.get("uns") or {}),
            provenance=ProvenanceLog.from_list(manifest.get("provenance") or []),
            relational=RelationalState.from_payload(_json_restore(manifest.get("relational"))),
        )
    except ParserError:
        raise
    except Exception as exc:
        raise ParserError(str(source), f"invalid project contents: {exc}") from exc


def migrate_mtdata(
    source: str | os.PathLike[str],
    destination: str | os.PathLike[str] | None = None,
    *,
    overwrite: bool = False,
) -> Path:
    """Rewrite a legacy or unverified project save with current guarantees.

    The complete project is loaded and re-saved, including every nested assay,
    so both the project and nested tdata manifests receive current integrity
    indexes. Artifact payloads remain references and are never copied.
    """
    source_path = Path(source).expanduser()
    mtdata = load_mtdata(source_path)
    target = _migration_destination(source_path, destination, MTDATA_SUFFIX)
    if target.resolve() == source_path.resolve() and not overwrite:
        raise FileExistsError(f"{target} already exists; pass overwrite=True to migrate in place")
    return save_mtdata(
        mtdata, target, overwrite=overwrite or target.resolve() == source_path.resolve()
    )


def _coerce_numeric(column: pd.Series) -> pd.Series:
    """Return ``column`` as a numeric Series if every value converts, else unchanged."""
    try:
        return pd.to_numeric(column)
    except (TypeError, ValueError):
        return column


def _slug(name: str) -> str:
    """Make a filesystem-safe stem from an arbitrary key."""
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in str(name))
    safe = safe.strip(".") or "unnamed"
    if len(safe) > _SLUG_LIMIT:
        digest = sha256(str(name).encode("utf-8")).hexdigest()[:12]
        safe = f"{safe[: _SLUG_LIMIT - len(digest) - 1]}-{digest}"
    return safe


def _slug_index(keys: Iterable[str]) -> dict[str, str]:
    """Build a collision-free mapping of filesystem stems to original keys."""
    index: dict[str, str] = {}
    for raw_key in keys:
        key = str(raw_key)
        base = _slug(key)
        candidate = base
        attempt = 0
        while candidate in index:
            attempt += 1
            digest = sha256(key.encode("utf-8")).hexdigest()[:12]
            suffix = f"-{digest}" if attempt == 1 else f"-{digest}-{attempt}"
            candidate = f"{base[: _SLUG_LIMIT - len(suffix)]}{suffix}"
        index[candidate] = key
    return index


def _json_safe(value: Any) -> Any:
    """Recursively convert a value into something ``json.dumps`` accepts.

    DataFrames and Series are tagged with a marker key so that
    :func:`_json_restore` can turn them back into pandas objects, letting
    ``uns`` entries such as a differential-abundance table survive the round
    trip as tables rather than as nested dicts.
    """

    def _axis_values(axis: pd.Index) -> tuple[list[Any], str, Any]:
        if isinstance(axis, pd.MultiIndex):
            values = [[_json_safe(item) for item in row] for row in axis.tolist()]
            return values, "MultiIndex", [_json_safe(name) for name in axis.names]
        return [str(item) for item in axis], type(axis).__name__, _json_safe(axis.name)

    if isinstance(value, pd.DataFrame):
        index, index_type, index_names = _axis_values(value.index)
        columns, columns_type, columns_names = _axis_values(value.columns)
        return {
            "__thetaverse_frame__": True,
            "preserve_scalar_types": True,
            "index": index,
            "columns": columns,
            "index_dtype": str(value.index.dtype),
            "columns_dtype": str(value.columns.dtype),
            "index_type": index_type,
            "columns_type": columns_type,
            "index_names": index_names,
            "columns_names": columns_names,
            "attrs": _json_safe(value.attrs),
            "data": _json_safe(
                value.astype(object).where(pd.notna(value), None).to_numpy().tolist()
            ),
        }
    if isinstance(value, pd.Series):
        series_index, series_index_type, series_index_names = _axis_values(value.index)

        def _series_value(item: Any) -> Any:
            # ``pd.isna`` returns an array for list/ndarray-valued cells.  A
            # result Series may legitimately contain a JSON-friendly list
            # (for example the covariate names in a partial PERMANOVA), so
            # only scalar missingness should become ``None``.
            missing = pd.isna(item)
            if isinstance(missing, (bool, np.bool_)) and bool(missing):
                return None
            return _json_safe(item)

        return {
            "__thetaverse_series__": True,
            "index": series_index,
            "index_dtype": str(value.index.dtype),
            "index_type": series_index_type,
            "index_names": series_index_names,
            "data": [_series_value(v) for v in value.tolist()],
            "name": _json_safe(value.name),
        }
    if isinstance(value, pd.Index):
        index_values, index_type, index_names = _axis_values(value)
        return {
            "__thetaverse_index__": True,
            "values": index_values,
            "index_type": index_type,
            "names": index_names,
        }
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, np.ndarray):
        return {
            "__thetaverse_ndarray__": True,
            "dtype": str(value.dtype),
            "shape": list(value.shape),
            "data": _json_safe(value.tolist()),
        }
    if isinstance(value, (np.integer, np.floating, np.bool_)):
        return value.item()
    if isinstance(value, (np.datetime64, pd.Timestamp)):
        return {"__thetaverse_datetime__": str(value)}
    if isinstance(value, Path):
        return str(value)
    return value


def _json_restore(value: Any) -> Any:
    """Invert :func:`_json_safe`, rebuilding tagged pandas objects.

    Columns are re-inferred with :func:`pandas.to_numeric` where possible,
    because JSON round-tripping turns a column of mixed numbers and nulls into
    Python objects.
    """

    def restore_axis(
        raw: Any,
        *,
        dtype: Any = None,
        axis_type: Any = None,
        names: Any = None,
    ) -> pd.Index:
        """Restore common pandas axis dtypes/classes without rejecting old payloads."""
        values = list(raw or [])
        if axis_type == "MultiIndex":
            tuples = [tuple(_json_restore(item) for item in row) for row in values]
            restored_names = names if isinstance(names, list) else None
            return pd.MultiIndex.from_tuples(tuples, names=restored_names)
        if axis_type == "RangeIndex":
            try:
                numeric = [int(item) for item in values]
                if not numeric:
                    restored = pd.RangeIndex(0)
                    if names is not None:
                        restored.name = names
                    return restored
                step = numeric[1] - numeric[0] if len(numeric) > 1 else 1
                if step != 0 and numeric == list(range(numeric[0], numeric[-1] + step, step)):
                    restored = pd.RangeIndex(numeric[0], numeric[-1] + step, step)
                    if names is not None:
                        restored.name = names
                    return restored
            except (TypeError, ValueError):
                pass
        try:
            restored = pd.Index(values, dtype=dtype)
        except (TypeError, ValueError):
            restored = pd.Index(values)
        if names is not None:
            restored.name = names
        return restored

    if isinstance(value, dict):
        if value.get("__thetaverse_frame__"):
            index = restore_axis(
                value.get("index", []),
                dtype=value.get("index_dtype"),
                axis_type=value.get("index_type"),
                names=value.get("index_names"),
            )
            columns = restore_axis(
                value.get("columns", []),
                dtype=value.get("columns_dtype"),
                axis_type=value.get("columns_type"),
                names=value.get("columns_names"),
            )
            frame = pd.DataFrame(_json_restore(value["data"]), index=index, columns=columns)
            frame.attrs = _json_restore(value.get("attrs", {}))
            # New payloads preserve numeric-looking identifiers and native scores
            # as strings. Retain the old coercion only for legacy payloads.
            if value.get("preserve_scalar_types"):
                return frame
            return frame.apply(_coerce_numeric)
        if value.get("__thetaverse_series__"):
            return pd.Series(
                [_json_restore(item) for item in value["data"]],
                index=restore_axis(
                    value.get("index", []),
                    dtype=value.get("index_dtype"),
                    axis_type=value.get("index_type"),
                    names=value.get("index_names"),
                ),
                name=_json_restore(value.get("name")),
            )
        if value.get("__thetaverse_index__"):
            if value.get("index_type") == "MultiIndex":
                tuples = [tuple(_json_restore(item) for item in row) for row in value["values"]]
                names = value.get("names")
                return pd.MultiIndex.from_tuples(
                    tuples, names=names if isinstance(names, list) else None
                )
            return pd.Index(
                [_json_restore(item) for item in value["values"]],
                name=_json_restore(value.get("names", value.get("name"))),
            )
        if value.get("__thetaverse_ndarray__"):
            array = np.asarray(_json_restore(value["data"]), dtype=value.get("dtype"))
            shape = value.get("shape")
            if isinstance(shape, list):
                array = array.reshape(tuple(int(dim) for dim in shape))
            return array
        if value.get("__thetaverse_datetime__"):
            return value.get("__thetaverse_datetime__")
        return {k: _json_restore(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_json_restore(v) for v in value]
    return value
