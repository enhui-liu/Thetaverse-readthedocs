"""Open Parquet/Zarr project bundles with explicit schemas and verified payloads."""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path, PurePosixPath, PureWindowsPath

import numpy as np
import pandas as pd

from ..core import (
    Artifact,
    MuThetaData,
    ProvenanceGraph,
    RelationalState,
    SparseThetaData,
    ThetaData,
)
from ..core.exceptions import ParserError, ValidationError
from ..core.migration import KNOWN_PREDECESSORS
from ..core.provenance import ProvenanceLog
from ..core.spec import THETASPEC_VERSION, LossReport
from ..core.thetadata import _SparseMatrixView
from ._open_codec import dtype_spec, pack, restore_series, unpack
from ._serialize import _atomic_directory_write, _integrity_index, _safe_child, _verify_integrity

BUNDLE_FORMAT = "thetaverse.open-project/v1"
PORTABLE_PATH_POLICY = "thetaverse.portable-paths/v1"


def _is_absolute_path(value):
    """Recognize both host dialects even when exporting on the other platform."""
    normalized = value.replace("\\", "/")
    return (
        PureWindowsPath(value).is_absolute()
        or PurePosixPath(value).is_absolute()
        or PurePosixPath(normalized).is_absolute()
    )


def _portable_metadata(value, loss, local_paths, location):
    """Remove machine-specific paths from already-encoded bundle metadata.

    Absolute path strings (including tagged Path values and mapping keys) become
    basenames. Every replacement is recorded in the portable loss report and,
    when requested, in an external local-only sidecar. This deliberately keeps
    the v1 codec/layout unchanged: legacy absolute-path bundles remain readable.
    """
    if isinstance(value, str):
        if _is_absolute_path(value):
            local_paths.append({"field": location, "value": value})
            loss.add(
                location,
                "absolute local path omitted from portable metadata; basename retained",
                disposition="local-only",
                value_type="absolute_path",
            )
            return value.replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]
        return value
    if isinstance(value, list):
        return [
            _portable_metadata(item, loss, local_paths, f"{location}/{index}")
            for index, item in enumerate(value)
        ]
    if isinstance(value, dict):
        return {
            _portable_metadata(key, loss, local_paths, f"{location}/key"): _portable_metadata(
                item, loss, local_paths, f"{location}/{key}"
            )
            for key, item in value.items()
        }
    return value


def _dependencies():
    from ..core.lazy import require

    return require(
        "zarr", purpose="to read/write open project bundles with the bundle extra"
    ), require("pyarrow", purpose="to read/write open project bundle Parquet tables")


def _json_write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2), encoding="utf-8"
    )


def _write_table(frame, root, relative, encode):
    """Keep primitive columns native; describe structured cells and axes explicitly."""
    encoded = pd.DataFrame(index=pd.RangeIndex(len(frame)))
    specs = []
    for index in range(frame.shape[1]):
        column = frame.iloc[:, index]
        physical = str(frame.columns[index])
        if physical in encoded or not isinstance(frame.columns[index], str):
            physical = f"__column_{index}"
            while physical in encoded:
                physical += "_"
        specification = {"physical": physical, "dtype": dtype_spec(column)}
        if pd.api.types.is_object_dtype(column.dtype):
            values = column.tolist()
            scalar_strings = all(
                isinstance(v, str)
                or v is None
                or v is pd.NA
                or (isinstance(v, float) and np.isnan(v))
                for v in values
            )
            if scalar_strings:
                encoded[physical] = pd.Series(
                    [v if isinstance(v, str) else None for v in values], dtype=object
                )
                specification["missing"] = {
                    str(i): encode(v, relative + f"/column/{index}/row/{i}")
                    for i, v in enumerate(values)
                    if not isinstance(v, str)
                }
            else:
                encoded[physical] = [
                    json.dumps(
                        encode(v, relative + f"/column/{index}/row/{i}"),
                        allow_nan=False,
                        ensure_ascii=False,
                    )
                    for i, v in enumerate(values)
                ]
                specification["encoding"] = "theta-tagged-json/v1"
        else:
            encoded[physical] = column.reset_index(drop=True)
        specs.append(specification)
    encoded.attrs = {}
    target = root / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    encoded.to_parquet(target, index=False, engine="pyarrow")
    return {
        "path": relative,
        "columns": encode(frame.columns, relative + "/columns"),
        "index": encode(frame.index, relative + "/index"),
        "attrs": encode(frame.attrs, relative + "/attrs"),
        "series": specs,
    }


def _child(root, relative):
    if not isinstance(relative, str) or "\\" in relative or relative.startswith("/"):
        raise ParserError(str(root), "unsafe bundle path")
    parts = relative.split("/")
    if any(part in {"", ".", ".."} or ":" in part for part in parts):
        raise ParserError(str(root), "unsafe bundle path")
    return _safe_child(root, *parts)


def _read_table(root, descriptor):
    frame = pd.read_parquet(_child(root, descriptor["path"]), engine="pyarrow")
    result = []
    for item in descriptor["series"]:
        values = frame[item["physical"]].tolist()
        if item.get("encoding") == "theta-tagged-json/v1":
            values = [unpack(json.loads(value)) for value in values]
        elif "encoding" in item:
            raise ValidationError("unknown bundle table cell encoding")
        for position, value in item.get("missing", {}).items():
            values[int(position)] = unpack(value)
        result.append(restore_series(values, item["dtype"]))
    out = (
        pd.concat(result, axis=1)
        if result
        else pd.DataFrame(index=range(len(unpack(descriptor["index"]))))
    )
    out.index, out.columns, out.attrs = (
        unpack(descriptor["index"]),
        unpack(descriptor["columns"]),
        unpack(descriptor["attrs"]),
    )
    return out


def _array(group, name, data):
    if hasattr(group, "create_array"):
        group.create_array(name, data=data, overwrite=True)
    else:
        group.create_dataset(name, data=data, overwrite=True)


def _write_matrix(group, value):
    if hasattr(value, "to_scipy"):
        matrix = value.to_scipy().tocsr()
        group.attrs.update({"encoding": "csr", "shape": list(matrix.shape)})
        for name in ("data", "indices", "indptr"):
            _array(group, name, getattr(matrix, name))
    else:
        matrix = value.to_numpy() if isinstance(value, pd.DataFrame) else np.asarray(value)
        group.attrs["encoding"] = "dense"
        _array(group, "values", matrix)


def _read_matrix(group):
    if group.attrs["encoding"] == "csr":
        from scipy.sparse import csr_matrix

        result = csr_matrix(
            (np.asarray(group["data"]), np.asarray(group["indices"]), np.asarray(group["indptr"])),
            shape=tuple(group.attrs["shape"]),
        )
        result.check_format(full_check=True)
        return result
    if group.attrs["encoding"] != "dense":
        raise ValidationError("unknown bundle matrix encoding")
    return np.asarray(group["values"])


def write_project_bundle(
    project,
    path,
    *,
    overwrite=False,
    include_artifacts=False,
    bundle_mode=None,
    on_loss="raise",
    local_provenance_path=None,
):
    """Export a portable result object as Parquet tables, Zarr arrays and JSON.

    ``bundle_mode="metadata-only"`` keeps artifact metadata but does not copy
    payloads; artifact paths are redacted labels and are not portable references.
    ``bundle_mode="self-contained"`` copies payloads under ``artifacts/`` and
    verifies their content integrity. The legacy ``include_artifacts`` flag is
    still accepted and determines the mode when ``bundle_mode`` is omitted.
    Absolute paths in artifact metadata, UNS and provenance are reduced to
    basenames in the portable output; each change is recorded in loss_report.
    Set local_provenance_path to write original values to a local-only JSON
    sidecar outside the bundle. Unknown custom Python values fail by default.
    on_loss='report' records each omitted field and makes the loss visible in the
    exported project. Core structural validation always remains mandatory. No
    pickle is written.
    """
    zarr, _arrow = _dependencies()
    project.validate_semantics(strict=False)
    if on_loss not in {"raise", "report"}:
        raise ValidationError("on_loss must be raise or report")
    if bundle_mode not in {None, "metadata-only", "self-contained"}:
        raise ValidationError("bundle_mode must be 'metadata-only' or 'self-contained'")
    if bundle_mode is None:
        bundle_mode = "self-contained" if include_artifacts else "metadata-only"
    elif bundle_mode == "self-contained":
        include_artifacts = True
    elif include_artifacts:
        raise ValidationError("include_artifacts=True conflicts with bundle_mode='metadata-only'")
    destination = Path(path).expanduser()
    if destination.suffix != ".thetaverse":
        destination = destination.with_name(destination.name + ".thetaverse")
    if destination.is_symlink() or destination.parent.is_symlink():
        raise ValidationError("bundle destination cannot be a symlink")

    bundle_root = destination.resolve()
    local_paths = []
    sidecar = (
        Path(local_provenance_path).expanduser() if local_provenance_path is not None else None
    )
    if sidecar is not None:
        sidecar = sidecar.resolve()
        if sidecar.is_relative_to(bundle_root):
            raise ValidationError("local provenance sidecar must be outside the portable bundle")

    def write(root):
        loss = LossReport.from_dict(project.relational.validate(strict=False).to_dict())

        def encode(value, location):
            return _portable_metadata(
                pack(value, report=loss, allow_loss=on_loss == "report", path=location),
                loss,
                local_paths,
                location,
            )

        manifest = {
            "format": BUNDLE_FORMAT,
            "schema_version": THETASPEC_VERSION,
            "name": project.name,
            "table_codec": "theta-parquet/v1",
            "value_codec": "theta-tagged-json/v1",
            "path_policy": PORTABLE_PATH_POLICY,
            "bundle_mode": bundle_mode,
            "ro_crate": "provenance/ro-crate-metadata.json",
            "matrices": {},
            "tables": {},
            "artifact_payloads": {},
            "artifact_payload_integrity": {},
        }
        state = project.relational
        for name, frame, relative in [
            ("entities", state.entities.table, "entities/entities.parquet"),
            ("relations", state.relations.table, "relations/relations.parquet"),
            ("evidence", state.evidence.table, "evidence/evidence.parquet"),
            ("conflicts", state.conflicts, "reports/conflicts.parquet"),
            ("sample_metadata", project.sample_metadata, "entities/sample_metadata.parquet"),
        ]:
            manifest[name] = _write_table(frame, root, relative, encode)
        for index, (name, frame) in enumerate(project._table_registry().items()):
            manifest["tables"][name] = _write_table(
                frame, root, f"tables/table-{index}.parquet", encode
            )
        for index, (name, assay) in enumerate(project.assays.items()):
            relative = f"data/assay-{index}.zarr"
            group = zarr.open_group(str(root / relative), mode="w")
            _write_matrix(group.require_group("X"), assay.X)
            item = {
                "path": relative,
                "sparse": isinstance(assay, SparseThetaData),
                "assay_type": assay.assay_type,
                "name": assay.name,
                "uns": encode(assay.uns, f"assay/{name}/uns"),
                "provenance": encode(assay.provenance.to_list(), f"assay/{name}/provenance"),
                "obs": _write_table(assay.obs, root, f"data/assay-{index}-obs.parquet", encode),
                "var": _write_table(assay.var, root, f"data/assay-{index}-var.parquet", encode),
            }
            for slot in ("layers", "obsm", "varm", "obsp"):
                item[slot] = {}
                for number, (key, value) in enumerate(getattr(assay, slot).items()):
                    expected_index = assay.var_names if slot == "varm" else assay.obs_names
                    if hasattr(value, "index") and not value.index.equals(expected_index):
                        raise ValidationError(
                            f"assay {name!r} slot {slot}[{key!r}] index does not match its observation/feature axis"
                        )
                    if slot in {"layers", "obsp"}:
                        expected_columns = assay.var_names if slot == "layers" else assay.obs_names
                        if hasattr(value, "columns") and not value.columns.equals(expected_columns):
                            raise ValidationError(
                                f"assay {name!r} slot {slot}[{key!r}] columns do not match its observation/feature axis"
                            )
                    token = f"{slot}_{number}"
                    _write_matrix(group.require_group(token), value)
                    item[slot][key] = {
                        "token": token,
                        "columns": encode(value.columns, f"assay/{name}/{slot}/{key}/columns"),
                        "index": encode(value.index, f"assay/{name}/{slot}/{key}/index"),
                    }
            manifest["matrices"][name] = item
        artifacts = {name: artifact.to_dict() for name, artifact in project.artifacts.items()}
        if bundle_mode == "self-contained":
            for index, (name, artifact) in enumerate(project.artifacts.items()):
                artifact.verify_integrity()
                _portable_metadata(
                    artifacts[name]["path"],
                    loss,
                    local_paths,
                    f"artifacts/{name}/path",
                )
                source = Path(artifact.path)
                if not source.exists() or source.is_symlink():
                    raise ValidationError(f"artifact payload unavailable or unsafe: {name}")
                if source.is_dir() and any(p.is_symlink() for p in source.rglob("*")):
                    raise ValidationError(f"artifact directory contains symlinks: {name}")
                if not source.is_dir() and not source.is_file():
                    raise ValidationError(f"unsupported artifact payload type: {name}")
                relative = f"artifacts/item-{index}"
                target = root / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copytree(source, target) if source.is_dir() else shutil.copy2(source, target)
                payload = Artifact(name, target, metadata=dict(artifact.metadata))
                payload.verify_integrity()
                manifest["artifact_payloads"][name] = relative
                manifest["artifact_payload_integrity"][name] = payload.compute_integrity()
                artifacts[name]["path"] = relative
        manifest["artifacts"] = encode(artifacts, "artifacts")
        manifest["uns"] = encode(
            {k: v for k, v in project.uns.items() if k != "tables"}, "project/uns"
        )
        manifest["provenance"] = encode(project.provenance.to_list(), "project/provenance")
        manifest["provenance_graph"] = encode(
            project.provenance_graph.to_dict(), "project/provenance_graph"
        )
        # Encoding itself can add explicit omissions. Write losses last.
        manifest["loss_report"] = encode(loss.to_dict(), "loss_report")
        _json_write(root / "reports/loss_report.json", loss.to_dict())
        encoded_graph = dict(manifest["provenance_graph"]["items"])
        encoded_nodes = dict(encoded_graph["nodes"]["items"])
        display_graph = ProvenanceGraph(
            {
                key: {
                    "kind": value["kind"],
                    "value_codec": "theta-tagged-json/v1",
                    "metadata": encoded_nodes[key],
                }
                for key, value in project.provenance_graph.nodes.items()
            },
            project.provenance_graph.edges,
        )
        crate = display_graph.to_ro_crate(name=project.name or "ThetaVerse open result bundle")
        root_dataset = next(node for node in crate["@graph"] if node.get("@id") == "./")
        if bundle_mode == "self-contained":
            root_dataset["description"] = (
                "Contextual lineage with self-contained artifact payloads; not a certified Workflow Run RO-Crate."
            )
            root_dataset["hasPart"] = [
                {"@id": "./" + relative} for relative in manifest["artifact_payloads"].values()
            ]
            for name, relative in manifest["artifact_payloads"].items():
                descriptor = manifest["artifact_payload_integrity"][name]
                crate["@graph"].append(
                    {
                        "@id": "./" + relative,
                        "@type": "File" if descriptor["integrity_scope"] == "file" else "Dataset",
                        "name": name,
                        "contentSize": descriptor["size_bytes"],
                        "sha256": descriptor["sha256"],
                    }
                )
        else:
            root_dataset["description"] = (
                "Contextual lineage only; artifact payloads are not included and artifact paths are labels."
            )
        _json_write(root / "provenance/ro-crate-metadata.json", crate)
        manifest["integrity"] = _integrity_index(root)
        _json_write(root / "manifest.json", manifest)

    _atomic_directory_write(destination, overwrite=overwrite, writer=write)
    if sidecar is not None and local_paths:
        manifest_sha256 = hashlib.sha256((destination / "manifest.json").read_bytes()).hexdigest()
        _json_write(
            sidecar,
            {
                "schema": "thetaverse.local-provenance/v1",
                "bundle_mode": bundle_mode,
                "manifest_sha256": manifest_sha256,
                "paths": local_paths,
            },
        )
    return destination


def read_project_bundle(path, *, expected_manifest_sha256=None):
    """Verify all payloads before parsing; no remote files or code are executed."""
    zarr, _arrow = _dependencies()
    root = Path(path).expanduser()
    if root.is_symlink() or not root.is_dir() or any(p.is_symlink() for p in root.rglob("*")):
        raise ParserError(str(root), "bundle must be a directory without symlink payloads")
    manifest_path = root / "manifest.json"
    if expected_manifest_sha256 is not None:
        with manifest_path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != expected_manifest_sha256:
                raise ParserError(str(root), "manifest checksum mismatch")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if manifest.get("format") != BUNDLE_FORMAT or manifest.get("schema_version") not in {
            THETASPEC_VERSION,
            *KNOWN_PREDECESSORS,
        }:
            raise ValidationError("unsupported bundle format or semantic schema")
        if (
            manifest.get("table_codec") != "theta-parquet/v1"
            or manifest.get("value_codec") != "theta-tagged-json/v1"
        ):
            raise ValidationError("unsupported bundle table/value codec")
        if manifest.get("path_policy") not in {None, PORTABLE_PATH_POLICY}:
            raise ValidationError("unsupported bundle path policy")
        payloads = manifest.get("artifact_payloads")
        if not isinstance(payloads, dict):
            raise ValidationError("artifact_payloads must be a mapping")
        bundle_mode = manifest.get("bundle_mode")
        if bundle_mode is None:
            bundle_mode = "self-contained" if payloads else "metadata-only"
        if bundle_mode not in {"metadata-only", "self-contained"}:
            raise ValidationError("unsupported bundle mode")
        if bundle_mode == "metadata-only" and payloads:
            raise ValidationError("metadata-only bundle must not contain artifact payloads")
        if bundle_mode == "self-contained":
            encoded_artifacts = manifest.get("artifacts")
            if not isinstance(encoded_artifacts, dict):
                raise ValidationError("artifacts must be a mapping")
            if set(payloads) != set(unpack(encoded_artifacts)):
                raise ValidationError("self-contained artifact and payload sets do not match")
            if len(set(payloads.values())) != len(payloads):
                raise ValidationError("artifact payload paths must be unique")
            for relative in payloads.values():
                if not isinstance(relative, str) or not relative.startswith("artifacts/"):
                    raise ValidationError("artifact payload path must be under artifacts/")
                _child(root, relative)
        integrity = manifest.get("integrity")
        if not isinstance(integrity, dict) or not isinstance(integrity.get("files"), dict):
            raise ValidationError("open bundles require complete checksum indexes")
        actual = {
            p.relative_to(root).as_posix()
            for p in root.rglob("*")
            if p.is_file() and p != manifest_path
        }
        if actual != set(integrity["files"]):
            raise ValidationError("bundle file inventory does not match its manifest")
        _verify_integrity(root, manifest)
        if unpack(manifest["loss_report"]) != json.loads(
            (root / "reports" / "loss_report.json").read_text(encoding="utf-8")
        ):
            raise ValidationError("bundle loss report copies do not match")
        assays = {}
        for name, item in manifest["matrices"].items():
            group = zarr.open_group(str(_child(root, item["path"])), mode="r")
            obs, var = _read_table(root, item["obs"]), _read_table(root, item["var"])
            slots = {}
            for slot in ("layers", "obsm", "varm", "obsp"):
                slots[slot] = {}
                for key, description in item[slot].items():
                    token = description["token"]
                    if not token.replace("_", "").isalnum():
                        raise ValidationError("unsafe matrix slot token")
                    value = _read_matrix(group[token])
                    columns = (
                        unpack(description["columns"])
                        if description.get("columns") is not None
                        else var.index
                        if slot == "layers"
                        else obs.index
                    )
                    index = (
                        unpack(description["index"])
                        if description.get("index") is not None
                        else var.index
                        if slot == "varm"
                        else obs.index
                    )
                    value = (
                        _SparseMatrixView(value, index=index, columns=columns)
                        if hasattr(value, "tocsr")
                        else pd.DataFrame(value, index=index, columns=columns)
                    )
                    slots[slot][key] = value
            cls = SparseThetaData if item["sparse"] else ThetaData
            matrix = _read_matrix(group["X"])
            labels = {"obs_names": obs.index, "var_names": var.index} if item["sparse"] else {}
            if not item["sparse"]:
                matrix = pd.DataFrame(matrix, index=obs.index, columns=var.index)
            assays[name] = cls(
                matrix,
                obs=obs,
                var=var,
                **labels,
                assay_type=item["assay_type"],
                name=item["name"],
                uns=unpack(item["uns"]),
                provenance=ProvenanceLog.from_list(unpack(item["provenance"])),
                **slots,
            )
        state = RelationalState(
            entities=_read_table(root, manifest["entities"]),
            relations=_read_table(root, manifest["relations"]),
            evidence=_read_table(root, manifest["evidence"]),
            conflicts=_read_table(root, manifest["conflicts"]),
            provenance_graph=ProvenanceGraph.from_dict(unpack(manifest["provenance_graph"])),
            schema_version=manifest["schema_version"],
            loss_report=unpack(manifest["loss_report"]),
        )
        uns = unpack(manifest["uns"])
        uns["tables"] = {
            name: _read_table(root, description) for name, description in manifest["tables"].items()
        }
        artifacts = {
            name: Artifact.from_dict(value) for name, value in unpack(manifest["artifacts"]).items()
        }
        if bundle_mode == "self-contained":
            payload_integrity = manifest.get("artifact_payload_integrity", {})
            if not isinstance(payload_integrity, dict):
                raise ValidationError("artifact_payload_integrity must be a mapping")
            for name, relative in payloads.items():
                artifact = artifacts[name]
                if Path(artifact.path).as_posix() != relative:
                    raise ValidationError(f"artifact path does not match payload path: {name}")
                target = _child(root, relative)
                if not target.exists() or target.is_symlink():
                    raise ValidationError(f"artifact payload missing or unsafe: {name}")
                observed = Artifact(name, target).compute_integrity()
                expected = payload_integrity.get(name)
                if expected is not None and observed != expected:
                    raise ValidationError(f"artifact payload integrity mismatch: {name}")
                artifact.path = target
                artifact.verify_integrity()
        project = MuThetaData(
            assays,
            sample_metadata=_read_table(root, manifest["sample_metadata"]),
            name=manifest["name"],
            uns=uns,
            artifacts=artifacts,
            relational=state,
            provenance=ProvenanceLog.from_list(unpack(manifest["provenance"])),
        )
        project.validate_semantics(strict=False)
        return project
    except (OSError, KeyError, TypeError, ValueError, ValidationError) as exc:
        raise ParserError(str(root), f"invalid open project bundle: {exc}") from exc
