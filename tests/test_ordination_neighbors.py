"""Neighbour-graph construction and sparse storage tests."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.diversity import beta_diversity
from thetaverse.ordination import neighbors


def _distances() -> pd.DataFrame:
    labels = pd.Index(["s0", "s1", "s2", "s3"], name="sample")
    values = np.array(
        [
            [0.0, 1.0, 4.0, 7.0],
            [1.0, 0.0, 3.0, 8.0],
            [4.0, 3.0, 0.0, 2.0],
            [7.0, 8.0, 2.0, 0.0],
        ]
    )
    return pd.DataFrame(values, index=labels, columns=labels)


def test_neighbors_builds_symmetric_binary_graph_and_metadata() -> None:
    data = ThetaData(np.ones((4, 2)), obs_names=["s0", "s1", "s2", "s3"])
    data.obsp["braycurtis"] = _distances()

    result = neighbors(data, n_neighbors=1, method="binary")

    assert isinstance(result, pd.DataFrame)
    assert result.index.tolist() == ["s0", "s1", "s2", "s3"]
    assert np.array_equal(result.to_numpy(), result.to_numpy().T)
    # The close pairs (s0,s1) and (s2,s3) are retained after symmetrisation.
    assert result.loc["s0", "s1"] == 1.0
    assert result.loc["s2", "s3"] == 1.0
    assert result.to_numpy().sum() == pytest.approx(4.0)
    assert data.uns["neighbors"]["n_neighbors"] == 1
    assert data.uns["neighbors"]["connectivities_key"] == "neighbors_connectivities"
    assert data.provenance.operations()[-1] == "tl.neighbors"


def test_neighbors_clips_default_and_uses_local_gaussian_weights() -> None:
    data = ThetaData(np.ones((4, 2)), obs_names=["s0", "s1", "s2", "s3"])
    data.obsp["d"] = _distances()

    neighbors(data, distance_key="d", n_neighbors=99, method="gaussian")

    assert data.uns["neighbors"]["n_neighbors"] == 3
    graph = data.obsp["neighbors_connectivities"]
    assert np.allclose(graph.to_numpy(), graph.to_numpy().T)
    assert np.allclose(np.diag(graph.to_numpy()), 0.0)
    # Symmetrisation keeps the larger endpoint-specific Gaussian weight; s1's
    # furthest selected distance is 8.0.
    assert graph.loc["s0", "s1"] == pytest.approx(np.exp(-0.5 * (1.0 / 8.0) ** 2))


def test_sparse_neighbors_preserves_csr_and_does_not_touch_feature_matrix(monkeypatch) -> None:
    data = SparseThetaData(
        sparse.csr_matrix([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]),
        obs_names=["s0", "s1", "s2"],
        var_names=["a", "b"],
        obsp={"d": sparse.csr_matrix([[0.0, 1.0, 3.0], [1.0, 0.0, 2.0], [3.0, 2.0, 0.0]])},
    )

    def fail(*args, **kwargs):
        raise AssertionError("neighbors unexpectedly requested a dense feature matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail)
    result = neighbors(data, distance_key="d", n_neighbors=1, method="inverse")

    assert sparse.isspmatrix_csr(result)
    assert sparse.isspmatrix_csr(data.obsp["neighbors_connectivities"].to_scipy())
    assert sparse.isspmatrix_csr(data.obsp["neighbors_distances"].to_scipy())
    assert data.obsp["neighbors_connectivities"].shape == (3, 3)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"n_neighbors": 0}, "at least 1"),
        ({"method": "cosine"}, "Unknown neighbor weighting"),
    ],
)
def test_neighbors_rejects_invalid_graph_parameters(
    kwargs: dict[str, object], message: str
) -> None:
    data = ThetaData(np.ones((3, 2)), obs_names=["s0", "s1", "s2"])
    data.obsp["d"] = _distances().iloc[:3, :3]
    with pytest.raises((ValidationError, TypeError), match=message):
        neighbors(data, distance_key="d", **kwargs)


def test_neighbors_rejects_missing_or_asymmetric_distances() -> None:
    data = ThetaData(np.ones((3, 2)), obs_names=["s0", "s1", "s2"])
    with pytest.raises(KeyError, match="No distance matrix"):
        neighbors(data)
    data.obsp["d"] = pd.DataFrame(
        [[0.0, 1.0, 2.0], [3.0, 0.0, 1.0], [2.0, 1.0, 0.0]],
        index=data.obs_names,
        columns=data.obs_names,
    )
    with pytest.raises(ValidationError, match="symmetric"):
        neighbors(data, distance_key="d")


def test_neighbors_can_start_from_real_beta_diversity() -> None:
    data = ThetaData(
        pd.DataFrame(
            [[10, 0, 0], [9, 1, 0], [0, 0, 10]],
            index=["a", "b", "c"],
            columns=["f1", "f2", "f3"],
        )
    )
    beta_diversity(data, metric="braycurtis")
    neighbors(data, n_neighbors=1, method="binary")
    assert data.obsp["neighbors_distances"].loc["a", "b"] > 0
