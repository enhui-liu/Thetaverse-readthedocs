"""AnnData / MuData bridge: round-trips, persistence, optional dependency."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import MissingDependencyError, MuThetaData, ThetaData, ValidationError
from thetaverse.core.lazy import is_available
from thetaverse.io import (
    THETAVERSE_UNS_KEY,
    from_anndata,
    from_mudata,
    open_h5ad,
    open_h5mu,
    open_zarr,
    read_h5ad,
    read_h5mu,
    read_zarr,
    read_zarr_mu,
    to_anndata,
    to_mudata,
    write_h5ad,
    write_h5mu,
    write_zarr,
    write_zarr_mu,
)

pytestmark = pytest.mark.skipif(
    not is_available("anndata"),
    reason="anndata not installed (thetaverse[scverse])",
)


def _demo_tdata(n_obs: int = 6, n_vars: int = 8, seed: int = 0) -> ThetaData:
    rng = np.random.default_rng(seed)
    X = pd.DataFrame(
        rng.poisson(4, size=(n_obs, n_vars)).astype(float),
        index=[f"s{i}" for i in range(n_obs)],
        columns=[f"f{i}" for i in range(n_vars)],
    )
    obs = pd.DataFrame({"group": ["a", "b"] * (n_obs // 2)}, index=X.index)
    var = pd.DataFrame({"family": [f"fam{i % 3}" for i in range(n_vars)]}, index=X.columns)
    tdata = ThetaData(X, obs=obs, var=var, assay_type="taxonomy", name="demo")
    tdata.layers["counts"] = X.copy()
    tdata.obsm["pcoa"] = pd.DataFrame(
        rng.normal(size=(n_obs, 2)), index=X.index, columns=["PCo1", "PCo2"]
    )
    distances = np.abs(rng.normal(size=(n_obs, n_obs)))
    np.fill_diagonal(distances, 0.0)
    tdata.obsp["braycurtis"] = pd.DataFrame(distances, index=X.index, columns=X.index)
    tdata.uns["note"] = "hello"
    tdata.record("test.setup", n_obs=n_obs)
    return tdata


def test_anndata_roundtrip_preserves_matrix_and_metadata() -> None:
    tdata = _demo_tdata()
    adata = to_anndata(tdata)
    back = from_anndata(adata)

    assert back.shape == tdata.shape
    assert back.assay_type == "taxonomy"
    assert back.name == "demo"
    assert np.allclose(back.X.values, tdata.X.values)
    assert list(back.obs.columns) == list(tdata.obs.columns)
    assert list(back.var.columns) == list(tdata.var.columns)
    assert set(back.layers) == set(tdata.layers)
    assert "counts" in back.layers
    assert "pcoa" in back.obsm
    assert "braycurtis" in back.obsp
    assert back.uns["note"] == "hello"
    assert "test.setup" in back.provenance.operations()
    assert THETAVERSE_UNS_KEY in adata.uns
    assert adata.uns[THETAVERSE_UNS_KEY]["assay_type"] == "taxonomy"


def test_to_anndata_can_export_matrix_slots_as_csr() -> None:
    """The scverse hand-off can use CSR while the core remains pandas-based."""
    from scipy import sparse

    adata = to_anndata(_demo_tdata(), sparse=True)

    assert sparse.isspmatrix_csr(adata.X)
    assert sparse.isspmatrix_csr(adata.layers["counts"])
    assert sparse.isspmatrix_csr(adata.obsp["braycurtis"])
    assert not sparse.issparse(adata.obsm["pcoa"])


def test_to_anndata_rejects_non_boolean_sparse_flag() -> None:
    with pytest.raises(ValidationError, match="sparse must be a bool"):
        to_anndata(_demo_tdata(), sparse=1)  # type: ignore[arg-type]


def test_write_and_read_h5ad(tmp_path: Path) -> None:
    tdata = _demo_tdata()
    # Result tables in uns are pandas objects; they must survive HDF5.
    tdata.uns["pcoa_variance"] = pd.Series([0.4, 0.2], index=["PCo1", "PCo2"])
    tdata.uns["diff"] = pd.DataFrame(
        {"feature": ["taxon-a", "taxon-b"], "qvalue": [0.01, 0.2]},
        index=["f0", "f1"],
    )
    path = write_h5ad(tdata, tmp_path / "demo.h5ad")
    loaded = read_h5ad(path)
    assert loaded.shape == tdata.shape
    assert np.allclose(loaded.X.values, tdata.X.values)
    assert loaded.assay_type == "taxonomy"
    assert "test.setup" in loaded.provenance.operations()
    assert isinstance(loaded.uns["pcoa_variance"], pd.Series)
    assert np.allclose(loaded.uns["pcoa_variance"].to_numpy(), [0.4, 0.2])
    assert isinstance(loaded.uns["diff"], pd.DataFrame)
    assert loaded.uns["diff"].columns.tolist() == ["feature", "qvalue"]
    assert loaded.uns["diff"].loc["f1", "feature"] == "taxon-b"
    assert float(loaded.uns["diff"].loc["f0", "qvalue"]) == 0.01

    sparse_path = write_h5ad(tdata, tmp_path / "demo-sparse.h5ad", sparse=True)
    sparse_loaded = read_h5ad(sparse_path)
    assert np.allclose(sparse_loaded.X.values, tdata.X.values)
    assert sparse_loaded.layers["counts"].equals(tdata.layers["counts"])


def _backed_element_access_works() -> bool:
    """Whether installed anndata can index backed sparse matrices.

    anndata reads backed matrices through the scipy private hook
    ``_validate_indices``, which recent scipy releases removed. When the
    installed pair is incompatible, element access fails inside anndata no
    matter what our code does; the round-trip behaviour itself is still
    checked, only the element-level spot check is skipped.
    """
    import scipy.sparse

    return hasattr(scipy.sparse.csr_matrix, "_validate_indices")


def test_open_h5ad_keeps_matrix_backed_for_scverse(tmp_path: Path) -> None:
    """The explicit backed escape hatch does not create a dense ThetaData."""
    path = write_h5ad(_demo_tdata(), tmp_path / "backed.h5ad", sparse=True)
    adata = open_h5ad(path)
    try:
        assert adata.isbacked
        assert adata.shape == (6, 8)
        if _backed_element_access_works():
            assert adata.X[0, 0] == _demo_tdata().X.iloc[0, 0]
    finally:
        adata.file.close()

    with pytest.raises(ValidationError, match=r"mode must be 'r' or 'r\+'"):
        open_h5ad(path, mode="w")


def test_zarr_roundtrip_preserves_sparse_slots_and_overwrite_policy(tmp_path: Path) -> None:
    tdata = _demo_tdata()
    path = write_zarr(tdata, tmp_path / "demo.zarr", chunks=(3, 8), sparse=True)
    loaded = read_zarr(path, sparse=True)
    assert loaded.shape == tdata.shape
    assert np.allclose(loaded.X.to_numpy(), tdata.X.to_numpy())
    assert loaded.layers["counts"].shape == tdata.layers["counts"].shape

    with pytest.raises(FileExistsError, match="overwrite=True"):
        write_zarr(tdata, path)
    write_zarr(tdata, path, overwrite=True)

    with pytest.raises(ValidationError, match="positive integers"):
        write_zarr(tdata, tmp_path / "bad.zarr", chunks=(0, 8))


def test_open_zarr_uses_native_lazy_anndata_boundary(tmp_path: Path) -> None:
    pytest.importorskip("dask.array")
    path = write_zarr(_demo_tdata(), tmp_path / "lazy.zarr", chunks=(3, 8))
    adata = open_zarr(path)
    assert adata.shape == (6, 8)
    assert adata.X.shape == (6, 8)


def test_open_zarr_reports_unsupported_anndata_before_reading(tmp_path, monkeypatch) -> None:
    from thetaverse.io import _anndata

    monkeypatch.setattr(_anndata, "_package_version", lambda name: "0.12.6")
    with pytest.raises(ValidationError, match=r"anndata>=0\.13\.4.*thetaverse\[lazy\]"):
        open_zarr(tmp_path / "table.zarr")


@pytest.mark.skipif(not is_available("mudata"), reason="mudata not installed")
def test_mudata_roundtrip_and_h5mu(tmp_path: Path) -> None:
    taxa = _demo_tdata(seed=1)
    arg_src = _demo_tdata(seed=2)
    # Distinct feature names so MuData does not warn on intersecting var_names.
    arg_x = arg_src.X.copy()
    arg_x.columns = [f"arg_{c}" for c in arg_x.columns]
    arg_var = arg_src.var.copy()
    arg_var.index = arg_x.columns
    arg = ThetaData(arg_x, obs=arg_src.obs, var=arg_var, assay_type="arg", name="arg")
    mtdata = MuThetaData(
        assays={"taxonomy": taxa, "arg": arg},
        sample_metadata=pd.DataFrame({"site": ["x"] * 6}, index=taxa.obs_names),
        name="study",
    )
    mtdata.add_table(
        "ani",
        pd.DataFrame(
            {
                "query": ["MAG1"],
                "reference": ["MAG2"],
                "ani": [99.2],
                "matches": [100],
                "fragments": [110],
            }
        ),
    )
    mtdata.add_artifact("bins", tmp_path / "bins", kind="mag", tool="metabat2")
    mtdata.provenance.record("test.project")

    mdata = to_mudata(mtdata)
    assert set(mdata.mod) == {"taxonomy", "arg"}
    assert list(mdata.obs.columns) == ["site"]

    from scipy import sparse

    sparse_mdata = to_mudata(mtdata, sparse=True)
    assert all(sparse.isspmatrix_csr(mod.X) for mod in sparse_mdata.mod.values())

    back = from_mudata(mdata)
    assert set(back.assays) == {"taxonomy", "arg"}
    assert back.name == "study"
    assert "bins" in back.artifacts
    assert back.table_names == ["ani"]
    assert back.get_table("ani").iloc[0]["ani"] == pytest.approx(99.2)
    assert "test.project" in back.provenance.operations()

    path = write_h5mu(mtdata, tmp_path / "demo.h5mu")
    reloaded = read_h5mu(path)
    assert set(reloaded.assays) == {"taxonomy", "arg"}
    assert reloaded.artifacts["bins"].kind == "mag"
    assert reloaded.table_names == ["ani"]

    sparse_path = write_h5mu(mtdata, tmp_path / "demo-sparse.h5mu", sparse=True)
    sparse_reloaded = read_h5mu(sparse_path)
    assert np.allclose(sparse_reloaded["taxonomy"].X.values, taxa.X.values)

    zarr_path = write_zarr_mu(mtdata, tmp_path / "demo.zarr", chunks=(3, 8), sparse=True)
    zarr_reloaded = read_zarr_mu(zarr_path, sparse=True)
    assert set(zarr_reloaded.assays) == {"taxonomy", "arg"}
    assert np.allclose(zarr_reloaded["taxonomy"].X.to_numpy(), taxa.X.to_numpy())

    backed = open_h5mu(sparse_path)
    try:
        assert backed.isbacked
        assert all(mod.isbacked for mod in backed.mod.values())
        if _backed_element_access_works():
            assert backed.mod["taxonomy"].X[0, 0] == taxa.X.iloc[0, 0]
    finally:
        backed.file.close()

    with pytest.raises(ValidationError, match=r"mode must be 'r' or 'r\+'"):
        open_h5mu(sparse_path, mode="w")


def test_missing_anndata_raises_helpful_error(monkeypatch: pytest.MonkeyPatch) -> None:
    import thetaverse.io._anndata as bridge

    def fake_require(module: str, purpose: str | None = None):
        raise MissingDependencyError("anndata", extra="scverse", purpose=purpose)

    monkeypatch.setattr(bridge, "require", fake_require)
    with pytest.raises(MissingDependencyError, match="scverse"):
        bridge.to_anndata(_demo_tdata())
