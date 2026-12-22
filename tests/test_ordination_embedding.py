"""Spectral graph embedding tests."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.ordination import neighbors, spectral_embedding


def _graph() -> pd.DataFrame:
    labels = pd.Index(["s0", "s1", "s2", "s3"], name="sample")
    return pd.DataFrame(
        [
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
        index=labels,
        columns=labels,
    )


def test_spectral_embedding_is_deterministic_and_stores_evidence() -> None:
    data = ThetaData(np.ones((4, 2)), obs_names=["s0", "s1", "s2", "s3"])
    data.obsp["neighbors_connectivities"] = _graph()

    first = spectral_embedding(data, n_components=2)
    second = spectral_embedding(data, n_components=2, inplace=False)

    pd.testing.assert_frame_equal(first, second)
    assert first.shape == (4, 2)
    assert list(first.columns) == ["SP1", "SP2"]
    assert data.uns["spectral"]["connectivity_key"] == "neighbors_connectivities"
    assert data.uns["spectral_eigenvalues"].shape == (2,)
    assert data.provenance.operations()[-1] == "tl.spectral_embedding"


def test_spectral_embedding_preserves_sparse_graph_path(monkeypatch) -> None:
    data = SparseThetaData(
        sparse.csr_matrix([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 0.0]]),
        obs_names=["s0", "s1", "s2", "s3"],
        var_names=["a", "b"],
        obsp={"neighbors_connectivities": sparse.csr_matrix(_graph().to_numpy())},
    )

    def fail(*args, **kwargs):
        raise AssertionError("spectral embedding unexpectedly requested feature X")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail)
    result = spectral_embedding(data, n_components=2)

    assert isinstance(result, pd.DataFrame)
    assert data.obsm["spectral"].shape == (4, 2)
    assert sparse.isspmatrix_csr(data.obsp["neighbors_connectivities"].to_scipy())


def test_spectral_embedding_handles_empty_graph_explicitly() -> None:
    data = ThetaData(np.ones((3, 1)), obs_names=["a", "b", "c"])
    data.obsp["g"] = pd.DataFrame(np.zeros((3, 3)), index=data.obs_names, columns=data.obs_names)

    result = spectral_embedding(data, connectivity_key="g", n_components=2)

    assert np.allclose(result.to_numpy(), 0.0)
    assert data.uns["spectral"]["n_isolated"] == 3


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"n_components": 0}, "at least 1"),
        ({"normalized": "yes"}, "normalized must be a boolean"),
    ],
)
def test_spectral_embedding_rejects_invalid_parameters(
    kwargs: dict[str, object], message: str
) -> None:
    data = ThetaData(np.ones((3, 1)), obs_names=["a", "b", "c"])
    data.obsp["g"] = pd.DataFrame(np.eye(3), index=data.obs_names, columns=data.obs_names)
    with pytest.raises((ValidationError, TypeError), match=message):
        spectral_embedding(data, connectivity_key="g", **kwargs)


def test_neighbors_to_spectral_embedding_is_a_composable_path() -> None:
    data = ThetaData(
        pd.DataFrame(
            [[10, 0, 0], [9, 1, 0], [0, 0, 10], [0, 1, 9]],
            index=["a", "b", "c", "d"],
            columns=["f1", "f2", "f3"],
        )
    )
    from thetaverse.diversity import beta_diversity

    beta_diversity(data, metric="braycurtis")
    neighbors(data, n_neighbors=2)
    coordinates = spectral_embedding(data, n_components=2)

    assert coordinates.index.equals(data.obs_names)
    assert np.isfinite(coordinates.to_numpy()).all()
