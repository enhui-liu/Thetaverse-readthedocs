"""QZA feature-table import, archive integrity and sparse interoperability."""

from __future__ import annotations

import hashlib
import stat
import zipfile

import numpy as np
import pytest

from thetaverse.core import SparseThetaData
from thetaverse.core.exceptions import MissingDependencyError, ParserError
from thetaverse.io import read_qza

biom = pytest.importorskip("biom")
pytest.importorskip("yaml")
ROOT = "12345678-1234-4234-9234-123456789abc"


def _artifact(tmp_path, version="7.1", binary=False, semantic_type="FeatureTable[Frequency]"):
    table = biom.Table(
        np.array([[1, 0], [2, 3], [0, 4]]),
        ["f1", "f2", "f3"],
        ["s1", "s2"],
        observation_metadata=[{"label": "a"}, {"label": "b"}, {"label": "c"}],
        sample_metadata=[{"group": "x"}, {"group": "y"}],
    )
    format_name = "BIOMV210DirFmt" if binary else "BIOMV100DirFmt"
    if binary:
        payload_path = tmp_path / "input.biom"
        with biom.util.biom_open(str(payload_path), "w") as handle:
            table.to_hdf5(handle, "ThetaVerse test")
        payload = payload_path.read_bytes()
    else:
        payload = table.to_json("ThetaVerse test").encode()
    files = {
        "VERSION": f"ThetaVerse test archive\narchive: {version}\nframework: 2026.7.0\n".encode(),
        "metadata.yaml": f"uuid: {ROOT}\ntype: {semantic_type}\nformat: {format_name}\n".encode(),
        "data/feature-table.biom": payload,
        "provenance/action/action.yaml": b"action: {}\n",
    }
    major = int(version.split(".")[0])
    if major >= 5:
        algorithm = "sha512" if major >= 7 else "md5"
        files[f"checksums.{algorithm}"] = "".join(
            f"{hashlib.new(algorithm, value).hexdigest()}  {name}\n"
            for name, value in files.items()
        ).encode()
    path = tmp_path / "table.qza"
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, value in files.items():
            archive.writestr(f"{ROOT}/{name}", value)
    return path


def _rewrite(path, modify):
    with zipfile.ZipFile(path) as archive:
        files = {name: archive.read(name) for name in archive.namelist()}
    modify(files)
    with zipfile.ZipFile(path, "w") as archive:
        for name, value in files.items():
            archive.writestr(name, value)


def test_qza_tpm_refinement_preserves_fractional_measurement_semantics(tmp_path):
    semantic = "FeatureTable[Frequency % Properties('tpm')]"
    data = read_qza(_artifact(tmp_path, semantic_type=semantic))
    assert data.unit == "TPM"
    assert data.measurement_type == "normalized_abundance"
    assert data.uns["qza"]["semantic_type"] == semantic


def test_unrecognized_qza_properties_are_not_silently_discarded(tmp_path):
    with pytest.raises(ParserError):
        read_qza(
            _artifact(tmp_path, semantic_type="FeatureTable[Frequency % Properties('unresolved')]")
        )


@pytest.mark.parametrize("version", ["0", "1", "4", "5", "6", "7.0", "7.1"])
@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("sparse", [False, True])
def test_qza_preserves_values_axes_metadata_and_import_evidence(tmp_path, version, binary, sparse):
    path = _artifact(tmp_path, version, binary)
    result = read_qza(path, name="imported", sparse=sparse)
    assert isinstance(result, SparseThetaData) is sparse
    assert result.name == "imported"
    assert list(result.obs_names) == ["s1", "s2"]
    assert list(result.var_names) == ["f1", "f2", "f3"]
    np.testing.assert_array_equal(result.get_matrix().to_numpy(), [[1, 2, 0], [0, 3, 4]])
    assert result.obs["group"].tolist() == ["x", "y"]
    assert result.var["label"].tolist() == ["a", "b", "c"]
    info = result.uns["qza"]
    assert info["uuid"] == ROOT and info["archive_version"] == version
    assert info["payload_checksum_verified"] is (int(version.split(".")[0]) >= 5)
    assert result.provenance[-1].operation == "io.read_qza"
    assert result.provenance[-1].parameters["source"] == str(path)
    assert "thetaverse-qza-" not in str(result.provenance.to_list())


def test_qza_default_never_densifies_or_extracts_archive(tmp_path, monkeypatch):
    from scipy.sparse import csr_matrix

    path = _artifact(tmp_path, binary=True)
    monkeypatch.setattr(csr_matrix, "toarray", lambda *a, **k: pytest.fail("densified"))
    monkeypatch.setattr(zipfile.ZipFile, "extractall", lambda *a, **k: pytest.fail("extracted"))
    result = read_qza(path)
    assert isinstance(result, SparseThetaData) and result.shape == (2, 3)


@pytest.mark.parametrize("version", ["5", "6", "7.1"])
@pytest.mark.parametrize("member", ["VERSION", "metadata.yaml", "data/feature-table.biom"])
def test_qza_rejects_tampering_with_imported_members(tmp_path, version, member):
    path = _artifact(tmp_path, version)

    def change(files):
        name = f"{ROOT}/{member}"
        if member == "VERSION":
            files[name] = files[name].replace(b"2026.7.0", b"2026.7.1")
        elif member == "metadata.yaml":
            files[name] = files[name].replace(b"Frequency]", b"PresenceAbsence]")
        else:
            files[name] += b" "

    _rewrite(path, change)
    with pytest.raises(ParserError, match="checksum"):
        read_qza(path)


@pytest.mark.parametrize("issue", ["missing", "malformed", "duplicate", "payload_entry_missing"])
def test_qza_requires_unambiguous_checksum_manifest(tmp_path, issue):
    path = _artifact(tmp_path)

    def change(files):
        name = f"{ROOT}/checksums.sha512"
        if issue == "missing":
            del files[name]
        elif issue == "malformed":
            files[name] = b"invalid\n"
        elif issue == "duplicate":
            files[name] += files[name].splitlines()[0] + b"\n"
        else:
            files[name] = (
                b"\n".join(
                    line
                    for line in files[name].splitlines()
                    if b"data/feature-table.biom" not in line
                )
                + b"\n"
            )

    _rewrite(path, change)
    with pytest.raises(ParserError, match="checksum"):
        read_qza(path)


@pytest.mark.parametrize(
    "member", ["../outside", "/absolute", f"{ROOT}/../outside", f"{ROOT}/bad\\name", "other/file"]
)
def test_qza_rejects_unsafe_or_multiple_archive_roots(tmp_path, member):
    path = _artifact(tmp_path)
    with zipfile.ZipFile(path, "a") as archive:
        # Windows ZipInfo normalizes backslashes before writing. Mutate the
        # names in both ZIP headers to exercise an actually unsafe archive.
        archive.writestr(member.replace("\\", "/"), b"unused")
    if "\\" in member:
        path.write_bytes(
            path.read_bytes().replace(member.replace("\\", "/").encode(), member.encode())
        )
    with pytest.raises(ParserError):
        read_qza(path)
    assert not (tmp_path / "outside").exists()


def test_qza_rejects_zip_symlinks_and_duplicates(tmp_path):
    path = _artifact(tmp_path)
    with zipfile.ZipFile(path, "a") as archive:
        info = zipfile.ZipInfo(f"{ROOT}/provenance/link")
        info.create_system = 3
        info.external_attr = (stat.S_IFLNK | 0o777) << 16
        archive.writestr(info, "../../outside")
    with pytest.raises(ParserError, match="symlinks"):
        read_qza(path)
    path = _artifact(tmp_path)
    with pytest.warns(UserWarning, match="Duplicate"), zipfile.ZipFile(path, "a") as archive:
        archive.writestr(f"{ROOT}/VERSION", "duplicate")
    with pytest.raises(ParserError, match="duplicate"):
        read_qza(path)


@pytest.mark.parametrize(
    "semantic_type", ["FeatureData[Taxonomy]", "Visualization", "FeatureTable[Unknown]"]
)
def test_qza_explicitly_rejects_unsupported_artifact_types(tmp_path, semantic_type):
    with pytest.raises(ParserError, match="only BIOM-backed"):
        read_qza(_artifact(tmp_path, semantic_type=semantic_type))


@pytest.mark.parametrize(
    "issue",
    ["future_version", "uuid", "duplicate_metadata", "yaml_tag", "extra_data", "missing_data"],
)
def test_qza_rejects_invalid_structure_and_metadata(tmp_path, issue):
    path = _artifact(tmp_path)

    def change(files):
        name = f"{ROOT}/metadata.yaml"
        if issue == "future_version":
            files[f"{ROOT}/VERSION"] = (
                b"ThetaVerse test archive\narchive: 8.0\nframework: 2026.7.0\n"
            )
        elif issue == "uuid":
            files[name] = files[name].replace(ROOT.encode(), b"another-uuid")
        elif issue == "duplicate_metadata":
            files[name] += b"type: FeatureTable[Frequency]\n"
        elif issue == "yaml_tag":
            files[name] = b"!!python/object/apply:builtins.print ['must not execute']\n"
        elif issue == "extra_data":
            files[f"{ROOT}/data/other.biom"] = b"unused"
        else:
            del files[f"{ROOT}/data/feature-table.biom"]

    _rewrite(path, change)
    with pytest.raises(ParserError):
        read_qza(path)


def test_qza_size_limits_missing_files_and_dependency_hint(tmp_path, monkeypatch):
    from thetaverse.io import _qza

    path = _artifact(tmp_path)
    with pytest.raises(ParserError, match="max_bytes"):
        read_qza(path, max_bytes=1)
    with pytest.raises(ValueError, match="positive integer"):
        read_qza(path, max_bytes=True)
    with pytest.raises(FileNotFoundError):
        read_qza(tmp_path / "missing.qza")

    def unavailable(*args, **kwargs):
        raise MissingDependencyError("yaml", extra="qza")

    monkeypatch.setattr(_qza, "require", unavailable)
    with pytest.raises(MissingDependencyError, match="qza"):
        read_qza(path)
