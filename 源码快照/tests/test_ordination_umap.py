"""UMAP distance-boundary tests."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import MissingDependencyError, ValidationError
from thetaverse.core.lazy import is_available
from thetaverse.ordination import umap


def _distances(n: int = 8) -> pd.DataFrame:
    labels = pd.Index([f"s{i}" for i in range(n)], name="sample")
    values = np.abs(np.arange(n, dtype=float)[:, None] - np.arange(n, dtype=float)[None, :])
    return pd.DataFrame(values, index=labels, columns=labels)


@pytest.mark.skipif(not is_available("umap"), reason="umap-learn is optional")
def test_umap_real_precomputed_backend_is_reproducible_and_auditable() -> None:
    data = ThetaData(np.ones((8, 2)), obs_names=[f"s{i}" for i in range(8)])
    data.obsp["d"] = _distances()

    first = umap(data, distance_key="d", n_neighbors=4, seed=17, n_epochs=20)
    second = umap(data, distance_key="d", n_neighbors=4, seed=17, n_epochs=20, inplace=False)

    np.testing.assert_allclose(first.to_numpy(), second.to_numpy())
    assert first.shape == (8, 2)
    assert list(first.columns) == ["UMAP1", "UMAP2"]
    assert data.obsp["umap_connectivities"].shape == (8, 8)
    assert data.uns["umap"]["backend"] == "umap-learn"
    assert data.uns["umap"]["n_neighbors"] == 4
    assert data.provenance.operations()[-1] == "tl.umap"


@pytest.mark.skipif(not is_available("umap"), reason="umap-learn is optional")
def test_umap_sparse_assay_keeps_fuzzy_graph_sparse() -> None:
    data = SparseThetaData(
        sparse.csr_matrix(np.ones((8, 2))),
        obs_names=[f"s{i}" for i in range(8)],
        var_names=["a", "b"],
        obsp={"d": sparse.csr_matrix(_distances().to_numpy())},
    )
    result = umap(data, distance_key="d", n_neighbors=3, seed=3, n_epochs=10)
    assert result.shape == (8, 2)
    assert sparse.isspmatrix_csr(data.obsp["umap_connectivities"].to_scipy())


def test_umap_validates_parameters_before_optional_import() -> None:
    data = ThetaData(np.ones((5, 2)), obs_names=[f"s{i}" for i in range(5)])
    data.obsp["d"] = _distances(5)
    with pytest.raises(ValidationError, match="at least 2"):
        umap(data, distance_key="d", n_neighbors=1)
    with pytest.raises(ValidationError, match="not exceed"):
        umap(data, distance_key="d", min_dist=2.0, spread=1.0)
    with pytest.raises(ValidationError, match="positive integer"):
        umap(data, distance_key="d", n_epochs=0)


def test_umap_explicit_gpu_fails_closed_without_cuml() -> None:
    if is_available("cuml"):
        pytest.skip("cuML is installed in this environment")
    data = ThetaData(np.ones((8, 2)), obs_names=[f"s{i}" for i in range(8)])
    data.obsp["d"] = _distances()
    with pytest.raises(MissingDependencyError, match="cuml"):
        umap(data, distance_key="d", accelerator="gpu")


def test_umap_missing_dependency_is_reported(monkeypatch) -> None:
    import importlib

    module = importlib.import_module("thetaverse.ordination._umap")

    def fail(module_name: str, purpose: str | None = None):
        del purpose
        raise MissingDependencyError(module_name)

    monkeypatch.setattr(module, "require", fail)
    data = ThetaData(np.ones((5, 2)), obs_names=[f"s{i}" for i in range(5)])
    data.obsp["d"] = _distances(5)
    with pytest.raises(MissingDependencyError, match="umap"):
        umap(data, distance_key="d", n_epochs=2)
