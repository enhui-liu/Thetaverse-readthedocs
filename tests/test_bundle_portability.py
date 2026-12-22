"""Portable open bundles must not retain machine-local filesystem paths."""

import json
import re
import shutil
from pathlib import Path, PureWindowsPath

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError
from thetaverse.io._bundle import PORTABLE_PATH_POLICY
from thetaverse.io._open_codec import unpack


def _strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for key, item in value.items():
            yield from _strings(key)
            yield from _strings(item)
    elif isinstance(value, list):
        for item in value:
            yield from _strings(item)


def _assert_portable(manifest):
    text = json.dumps(manifest)
    assert not re.search(r"[A-Za-z]:[\\/]", text)
    assert "\\\\" not in text
    assert not any(value.startswith("/") for value in _strings(manifest))


def _project(tmp_path):
    windows_source = PureWindowsPath(r"C:\machine\inputs\counts.tsv")
    posix_source = Path("/srv/archive/annotation.tsv")
    assay = tv.ThetaData(
        pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["s1", "s2"], columns=["f1", "f2"]),
        entity_type="Sample",
        measurement_type="abundance",
        unit="TPM",
        uns={"reader_contract": {"sources": [{"path": str(windows_source)}, posix_source]}},
    )
    assay.provenance.record("fixture.read", path=windows_source, output_file=posix_source)
    artifact = tmp_path / "source.txt"
    artifact.write_text("portable artifact", encoding="utf-8")
    project = tv.MuThetaData(
        {"assay": assay},
        sample_metadata=pd.DataFrame(index=["s1", "s2"]),
        artifacts={"source": tv.Artifact("source", artifact)},
        uns={"local_input": posix_source},
        name="portable-fixture",
    )
    project.provenance.record("fixture.export", path=windows_source)
    return project, windows_source, posix_source, artifact


@pytest.fixture
def bundle_deps():
    pytest.importorskip("zarr")
    pytest.importorskip("pyarrow")


def test_bundle_artifact_payload_path_is_relative_and_round_trips(tmp_path, bundle_deps):
    project, _, _, artifact = _project(tmp_path)
    saved = tv.io.write_project_bundle(project, tmp_path / "open", include_artifacts=True)
    manifest = json.loads((saved / "manifest.json").read_text(encoding="utf-8"))
    relative = manifest["artifact_payloads"]["source"]
    assert relative == "artifacts/item-0"
    assert not Path(relative).is_absolute()
    assert unpack(manifest["artifacts"])["source"]["path"] == relative
    assert manifest["path_policy"] == PORTABLE_PATH_POLICY
    _assert_portable(manifest)

    loaded = tv.io.read_project_bundle(saved)
    assert loaded.artifacts["source"].path == saved / relative
    assert loaded.artifacts["source"].path.read_text(encoding="utf-8") == artifact.read_text(
        encoding="utf-8"
    )


def test_bundle_modes_are_explicit_and_legacy_readable(tmp_path, bundle_deps):
    project, _, _, _ = _project(tmp_path)
    metadata_only = tv.io.write_project_bundle(
        project, tmp_path / "metadata", bundle_mode="metadata-only"
    )
    manifest = json.loads((metadata_only / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["bundle_mode"] == "metadata-only"
    assert manifest["artifact_payloads"] == {}
    assert tv.io.read_project_bundle(metadata_only).artifacts["source"].path.name == "source.txt"

    self_contained = tv.io.write_project_bundle(
        project, tmp_path / "contained", bundle_mode="self-contained"
    )
    manifest = json.loads((self_contained / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["bundle_mode"] == "self-contained"
    assert set(manifest["artifact_payloads"]) == {"source"}
    assert "artifact_payload_integrity" in manifest

    manifest.pop("bundle_mode")
    (self_contained / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    # Legacy inference still works when the additive mode field is absent.
    # Restore the integrity index after editing the manifest is not required,
    # because the manifest itself is excluded from the payload inventory.
    assert tv.io.read_project_bundle(self_contained).artifacts["source"].path.exists()


def test_self_contained_bundle_records_original_path_and_moves(tmp_path, bundle_deps):
    project, _, _, artifact = _project(tmp_path)
    project.artifacts["source"].record_integrity()
    sidecar = tmp_path / "local-provenance.json"
    saved = tv.io.write_project_bundle(
        project,
        tmp_path / "contained",
        bundle_mode="self-contained",
        local_provenance_path=sidecar,
    )
    sidecar_payload = json.loads(sidecar.read_text(encoding="utf-8"))
    assert sidecar_payload["bundle_mode"] == "self-contained"
    assert sidecar_payload["manifest_sha256"]
    assert str(artifact) in {item["value"] for item in sidecar_payload["paths"]}

    moved = tmp_path / "moved.thetaverse"
    shutil.move(saved, moved)
    loaded = tv.io.read_project_bundle(moved)
    assert loaded.artifacts["source"].path.is_relative_to(moved)
    assert loaded.artifacts["source"].verify_integrity(require_record=True)

    crate = json.loads((moved / "provenance/ro-crate-metadata.json").read_text(encoding="utf-8"))
    root = next(node for node in crate["@graph"] if node.get("@id") == "./")
    assert root["hasPart"] == [{"@id": "./artifacts/item-0"}]


def test_self_contained_writer_rejects_changed_artifact(tmp_path, bundle_deps):
    project, _, _, artifact = _project(tmp_path)
    project.artifacts["source"].record_integrity()
    artifact.write_text("changed after checksum", encoding="utf-8")
    with pytest.raises(ValidationError, match="integrity mismatch"):
        tv.io.write_project_bundle(project, tmp_path / "open", bundle_mode="self-contained")


def test_bundle_mode_conflict_is_rejected(tmp_path, bundle_deps):
    project, _, _, _ = _project(tmp_path)
    with pytest.raises(ValidationError, match="conflicts"):
        tv.io.write_project_bundle(
            project,
            tmp_path / "open",
            include_artifacts=True,
            bundle_mode="metadata-only",
        )


def test_bundle_assay_and_provenance_round_trip_without_local_paths(tmp_path, bundle_deps):
    project, windows_source, posix_source, _ = _project(tmp_path)
    sidecar = tmp_path / "local-provenance.json"
    saved = tv.io.write_project_bundle(project, tmp_path / "open", local_provenance_path=sidecar)
    manifest = json.loads((saved / "manifest.json").read_text(encoding="utf-8"))
    _assert_portable(manifest)
    assert not sidecar.is_relative_to(saved)
    originals = {item["value"] for item in json.loads(sidecar.read_text(encoding="utf-8"))["paths"]}
    assert originals == {
        str(windows_source),
        str(posix_source),
        str(project.artifacts["source"].path),
    }

    loaded = tv.io.read_project_bundle(saved)
    pd.testing.assert_frame_equal(loaded["assay"].X, project["assay"].X)
    pd.testing.assert_frame_equal(loaded["assay"].obs, project["assay"].obs)
    pd.testing.assert_frame_equal(loaded["assay"].var, project["assay"].var)
    np.testing.assert_array_equal(loaded["assay"].X.to_numpy(), project["assay"].X.to_numpy())
    assert loaded["assay"].uns["reader_contract"]["sources"] == [
        {"path": "counts.tsv"},
        Path("annotation.tsv"),
    ]
    assert loaded["assay"].provenance.to_list()[0]["parameters"] == {
        "path": "counts.tsv",
        "output_file": "annotation.tsv",
    }
    assert loaded.provenance.to_list()[0]["parameters"] == {"path": "counts.tsv"}
    assert loaded.loss_report.to_dict()["issues"]
    fields = {issue["field"] for issue in loaded.loss_report.issues}
    assert any(field.startswith("project/uns") for field in fields)
    assert any(field.startswith("project/provenance") for field in fields)
    assert any(field.startswith("artifacts") for field in fields)


def test_bundle_preserves_project_table_metadata(tmp_path, bundle_deps):
    """Statistical contracts remain queryable after a portable round trip."""
    project, _, _, _ = _project(tmp_path)
    contract = {
        "experimental_unit": "sample",
        "permutation_scheme": "sample label shuffle across all samples",
        "permutations": 999,
        "seed": 7,
    }
    project.add_table(
        "mag_group_tests",
        pd.DataFrame({"test": ["permanova", "permdisp"], "pvalue": [0.027, 0.173]}),
        metadata={"analysis": "synthetic MAG composition", "contract": contract},
    )

    saved = tv.io.write_project_bundle(project, tmp_path / "open")
    loaded = tv.io.read_project_bundle(saved)

    restored = loaded.get_table("mag_group_tests")
    assert restored.attrs["thetaverse_table"] == {
        "analysis": "synthetic MAG composition",
        "contract": contract,
    }
    pd.testing.assert_frame_equal(restored, project.get_table("mag_group_tests"))


def test_bundle_writer_rejects_misaligned_slot_axes(tmp_path, bundle_deps):
    """A writer must not emit a bundle that its own reader cannot reconstruct."""
    project, _, _, _ = _project(tmp_path)
    project["assay"].obsp._data["bad_distance"] = pd.DataFrame(
        [[0.0, 1.0], [1.0, 0.0]],
        index=["wrong1", "wrong2"],
        columns=["wrong1", "wrong2"],
    )
    with pytest.raises(ValidationError, match="slot obsp"):
        tv.io.write_project_bundle(project, tmp_path / "open")


def test_bundle_path_redaction_is_reported_without_sidecar(tmp_path, bundle_deps):
    project, _, _, _ = _project(tmp_path)
    saved = tv.io.write_project_bundle(project, tmp_path / "open")
    manifest = json.loads((saved / "manifest.json").read_text(encoding="utf-8"))
    _assert_portable(manifest)
    issues = unpack(manifest["loss_report"])["issues"]
    local_only = [issue for issue in issues if issue["disposition"] == "local-only"]
    assert local_only
    assert all(issue["value_type"] == "absolute_path" for issue in local_only)
    assert not (tmp_path / "local-provenance.json").exists()
    with pytest.raises(ValidationError, match="outside the portable bundle"):
        tv.io.write_project_bundle(
            project,
            tmp_path / "other",
            local_provenance_path=tmp_path / "other.thetaverse" / "paths.json",
        )
