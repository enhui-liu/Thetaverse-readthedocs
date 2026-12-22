"""Feature-axis multidimensional annotations (scverse ``varm`` parity)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.io import load_tdata, save_tdata


def _varm() -> pd.DataFrame:
    return pd.DataFrame(
        [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]],
        index=pd.Index(["f1", "f2", "f3"], name="feature"),
        columns=pd.Index(["PC1", "PC2"], name="component"),
    )


def _dense() -> ThetaData:
    matrix = pd.DataFrame(
        [[1, 0, 2], [0, 3, 1]],
        index=pd.Index(["s1", "s2"], name="sample"),
        columns=pd.Index(["f1", "f2", "f3"], name="feature"),
    )
    return ThetaData(matrix, varm={"pca": _varm()}, assay_type="taxonomy")


def test_varm_is_feature_aligned_and_survives_subset_copy_and_json() -> None:
    tdata = _dense()
    assert tdata.varm["pca"].index.equals(tdata.var_names)
    assert tdata.varm["pca"].columns.tolist() == ["PC1", "PC2"]
    assert "pca" in tdata.varm

    subset = tdata[:, ["f3", "f1"]]
    pd.testing.assert_frame_equal(subset.varm["pca"], _varm().loc[["f3", "f1"]])

    copied = tdata.copy()
    copied.varm["pca"].iloc[0, 0] = 99.0
    assert tdata.varm["pca"].iloc[0, 0] == 0.1

    restored = ThetaData.from_dict(tdata.to_dict())
    pd.testing.assert_frame_equal(restored.varm["pca"], tdata.varm["pca"])

    with pytest.raises(ValidationError, match=r"varm\['bad'\].*rows"):
        tdata.varm["bad"] = pd.DataFrame([[1.0, 2.0]], index=["wrong"])


def test_varm_is_preserved_by_native_dense_and_backed_storage(tmp_path) -> None:
    tdata = _dense()
    path = save_tdata(tdata, tmp_path / "dense")
    loaded = load_tdata(path)
    pd.testing.assert_frame_equal(loaded.varm["pca"], tdata.varm["pca"])

    backed_path = save_tdata(tdata, tmp_path / "backed", backed=True)
    assert (backed_path / "varm").is_dir()
    assert list((backed_path / "varm").glob("*.columns.json"))
    backed = load_tdata(backed_path, backed=True)
    try:
        pd.testing.assert_frame_equal(backed.varm["pca"], tdata.varm["pca"])
    finally:
        backed.close()

    # The manifest remains JSON-safe and labels are part of the integrity set.
    manifest = json.loads((backed_path / "manifest.json").read_text())
    assert manifest["varm"] == {"pca": "pca"}


def test_varm_is_preserved_by_native_sparse_storage(tmp_path) -> None:
    tdata = SparseThetaData(
        np.asarray([[1, 0, 2], [0, 3, 1]], dtype=float),
        obs_names=["s1", "s2"],
        var_names=["f1", "f2", "f3"],
        varm={"pca": _varm()},
    )
    subset = tdata[:, ["f2", "f1"]]
    pd.testing.assert_frame_equal(subset.varm["pca"], _varm().loc[["f2", "f1"]])

    path = save_tdata(tdata, tmp_path / "sparse")
    loaded = load_tdata(path)
    assert isinstance(loaded, SparseThetaData)
    pd.testing.assert_frame_equal(loaded.varm["pca"], tdata.varm["pca"])


def test_varm_is_feature_aligned_in_sparse_constructor() -> None:
    with pytest.raises(ValidationError, match=r"varm\['bad'\]"):
        SparseThetaData(
            np.eye(2),
            var_names=["f1", "f2"],
            varm={"bad": pd.DataFrame([[1.0]], index=["f1"])},
        )


def test_varm_round_trips_through_anndata_when_scverse_is_available() -> None:
    pytest.importorskip("anndata")
    from thetaverse.io import from_anndata, to_anndata

    original = _dense()
    adata = to_anndata(original)
    assert "pca" in adata.varm
    np.testing.assert_allclose(adata.varm["pca"], original.varm["pca"].to_numpy())

    restored = from_anndata(adata)
    pd.testing.assert_frame_equal(restored.varm["pca"], original.varm["pca"], check_names=False)
