"""Toy datasets, installable MAG tutorial data and top-level re-exports."""

from __future__ import annotations

import hashlib
import json
import tomllib
from dataclasses import FrozenInstanceError, fields
from importlib.resources import files
from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import MuThetaData, ThetaData
from thetaverse.datasets import MagTutorialData, mag_tutorial, toy_mtdata, toy_taxonomy

_ROOT = Path(__file__).resolve().parents[1]


def test_requirements_mirror_matches_core_dependencies() -> None:
    """The root requirements.txt is a convenience mirror of the pyproject core
    dependencies; the two must stay in lockstep so a mirror reader cannot
    install a stack the package itself no longer declares."""
    with (_ROOT / "pyproject.toml").open("rb") as handle:
        declared = tomllib.load(handle)["project"]["dependencies"]
    mirror_lines = [
        line.strip()
        for line in (_ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    assert sorted(mirror_lines) == sorted(declared), (
        "requirements.txt has drifted from pyproject core dependencies; "
        "update the mirror or fold it into pyproject"
    )


def test_toy_taxonomy_shape_and_signal() -> None:
    tdata = toy_taxonomy(n_samples=12, n_features=18, seed=1)
    assert isinstance(tdata, ThetaData)
    assert tdata.shape == (12, 18)
    assert tdata.assay_type == "taxonomy"
    assert "group" in tdata.obs.columns
    assert tdata.obs["group"].nunique() == 2
    # Planted enrichment: group_0 should carry higher mean on early features.
    g0 = tdata.obs.index[tdata.obs["group"] == "group_0"]
    g1 = tdata.obs.index[tdata.obs["group"] == "group_1"]
    assert tdata.X.loc[g0].iloc[:, :3].mean().mean() > tdata.X.loc[g1].iloc[:, :3].mean().mean()


def test_toy_mtdata_shared_samples() -> None:
    mtdata = toy_mtdata(n_samples=10, seed=2)
    assert isinstance(mtdata, MuThetaData)
    assert set(mtdata.assays) >= {"taxonomy", "arg"}
    tax = mtdata.assays["taxonomy"]
    arg = mtdata.assays["arg"]
    assert list(tax.obs_names) == list(arg.obs_names)
    assert list(mtdata.sample_metadata.index) == list(tax.obs_names)


def test_datasets_namespace_on_package() -> None:
    tdata = tv.datasets.toy_taxonomy(n_samples=6, n_features=8)
    assert tdata.n_obs == 6


def test_top_level_data_model_reexports() -> None:
    assert tv.ThetaData is ThetaData
    assert tv.MuThetaData is MuThetaData
    tdata = tv.ThetaData(
        toy_taxonomy(n_samples=4, n_features=5).X,
        assay_type="taxonomy",
    )
    assert tdata.shape == (4, 5)


def test_package_identity() -> None:
    assert tv.__ecosystem__ == "thetaverse-native"
    assert "metagenomic" in tv.__description__.lower()
    assert "bridge-do-not-replace" in tv.__design_principles__
    assert "metagenomics-first" in tv.__design_principles__
    assert "shared-objects" in tv.__design_principles__
    assert "composable-grammar" in tv.__design_principles__
    assert "not-a-distribution" in tv.__design_principles__


def test_mag_tutorial_contract_and_fixture_universe() -> None:
    data = mag_tutorial()
    expected_fields = [
        "samples",
        "assemblies",
        "assembly_samples",
        "mag_quality",
        "coverm_wide",
        "taxonomy",
        "ani",
        "contigs",
        "genes",
        "membership",
        "bakta",
        "dbcan",
        "manifest",
    ]
    assert isinstance(data, MagTutorialData)
    assert [field.name for field in fields(MagTutorialData)] == expected_fields
    for name in expected_fields[:-2]:
        assert isinstance(getattr(data, name), pd.DataFrame), name
    assert isinstance(data.dbcan, dict)
    assert all(isinstance(frame, pd.DataFrame) for frame in data.dbcan.values())
    assert isinstance(data.manifest, dict)

    assert data.samples.shape == (8, 4)
    assert data.assemblies["assembly_id"].tolist() == ["assembly01"]
    assert data.assembly_samples.shape == (8, 2)
    assert data.mag_quality["Name"].tolist() == [f"MAG{i:02d}" for i in range(1, 7)]
    assert data.coverm_wide.shape == (6, 9)
    assert data.taxonomy["user_genome"].tolist() == [f"MAG{i:02d}" for i in range(1, 7)]
    assert data.ani.shape == (6, 5)
    assert data.contigs.shape == (12, 3)
    assert data.genes.shape == (36, 7)
    assert data.membership.shape == (12, 3)
    assert data.bakta.shape == (48, 11)
    assert set(data.dbcan) == {f"MAG{i:02d}" for i in range(1, 7)}
    assert all(frame.shape == (2, 2) for frame in data.dbcan.values())
    assert data.manifest["status"] == "synthetic_teaching_data"
    assert "No record was produced" in data.manifest["warning"]

    with pytest.raises(FrozenInstanceError):
        data.samples = pd.DataFrame()


def test_mag_tutorial_uses_package_resources_from_any_cwd(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.chdir(tmp_path)
    data = mag_tutorial()
    assert data.samples["sample_id"].tolist() == [f"S{i:02d}" for i in range(1, 9)]
    assert data.manifest["schema"] == "thetaverse.mag-tutorial-fixture/v2"


def test_mag_package_data_matches_manifest_and_packaging_rules() -> None:
    root = files("thetaverse.datasets").joinpath("data", "mag")
    manifest = json.loads(root.joinpath("manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "synthetic_teaching_data"
    for relative, record in {**manifest["files"], **manifest["dbcan"]}.items():
        payload = root.joinpath(*relative.split("/")).read_bytes()
        assert hashlib.sha256(payload).hexdigest() == record["sha256"], relative

    with (_ROOT / "pyproject.toml").open("rb") as handle:
        package_data = tomllib.load(handle)["tool"]["setuptools"]["package-data"]
    patterns = set(package_data["thetaverse.datasets"])
    assert {"data/mag/*.json", "data/mag/*.tsv", "data/mag/dbcan/*.tsv"} <= patterns
    assert "data/*.png" in package_data["thetaverse"]
    for name in ("thetaverse-reference-lockup.png", "thetaverse-reference-mark.png"):
        assert (_ROOT / "src" / "thetaverse" / "data" / name).is_file()
    assert "recursive-include src/thetaverse/datasets/data/mag *.json *.tsv" in (
        _ROOT / "MANIFEST.in"
    ).read_text(encoding="utf-8")


def test_mag_tutorial_rejects_checksum_mismatch(monkeypatch: pytest.MonkeyPatch) -> None:
    import thetaverse.datasets._mag as mag_loader

    original = mag_loader._read_bytes

    def corrupt_samples(root, relative: str) -> bytes:
        payload = original(root, relative)
        return payload + b"\n" if relative == "samples.tsv" else payload

    monkeypatch.setattr(mag_loader, "_read_bytes", corrupt_samples)
    with pytest.raises(ValueError, match=r"checksum mismatch for samples\.tsv"):
        mag_tutorial()
