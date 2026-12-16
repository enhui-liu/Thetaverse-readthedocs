"""Graph clustering tests for component and optional Louvain backends."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import MissingDependencyError, ValidationError
from thetaverse.core.lazy import is_available
from thetaverse.ordination import cluster


def _two_component_graph() -> pd.DataFrame:
    labels = pd.Index(["s0", "s1", "s2", "s3"], name="sample")
    return pd.DataFrame(
        [[0.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 2.0], [0.0, 0.0, 2.0, 0.0]],
        index=labels,
        columns=labels,
    )


def test_connected_components_are_stable_ordered_categorical_labels() -> None:
    data = ThetaData(np.ones((4, 2)), obs_names=["s0", "s1", "s2", "s3"])
    data.obsp["neighbors_connectivities"] = _two_component_graph()

    labels = cluster(data)

    assert str(labels.dtype) == "category"
    assert labels.tolist() == ["0", "0", "1", "1"]
    assert data.obs["cluster"].tolist() == labels.tolist()
    assert data.uns["cluster"]["n_clusters"] == 2
    assert data.uns["cluster"]["cluster_sizes"] == {"0": 2, "1": 2}
    assert data.provenance.operations()[-1] == "tl.cluster"


def test_sparse_components_do_not_request_feature_matrix(monkeypatch) -> None:
    data = SparseThetaData(
        sparse.csr_matrix([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 0.0]]),
        obs_names=["s0", "s1", "s2", "s3"],
        var_names=["a", "b"],
        obsp={"g": sparse.csr_matrix(_two_component_graph().to_numpy())},
    )

    def fail(*args, **kwargs):
        raise AssertionError("cluster unexpectedly requested feature X")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail)
    labels = cluster(data, connectivity_key="g", inplace=False)
    assert labels.tolist() == ["0", "0", "1", "1"]
    assert sparse.isspmatrix_csr(data.obsp["g"].to_scipy())


@pytest.mark.skipif(not is_available("networkx"), reason="networkx is optional")
def test_louvain_backend_is_real_and_reproducible() -> None:
    data = ThetaData(np.ones((6, 2)), obs_names=[f"s{i}" for i in range(6)])
    graph = np.zeros((6, 6), dtype=float)
    graph[0, 1] = graph[1, 0] = 4.0
    graph[1, 2] = graph[2, 1] = 4.0
    graph[3, 4] = graph[4, 3] = 4.0
    graph[4, 5] = graph[5, 4] = 4.0
    data.obsp["g"] = pd.DataFrame(graph, index=data.obs_names, columns=data.obs_names)

    first = cluster(data, connectivity_key="g", method="louvain", seed=13, inplace=False)
    second = cluster(data, connectivity_key="g", method="louvain", seed=13, inplace=False)

    assert first.tolist() == second.tolist()
    assert len(first.cat.categories) == 2


@pytest.mark.skipif(
    not (is_available("igraph") and is_available("leidenalg")),
    reason="igraph and leidenalg are optional",
)
def test_leiden_backend_is_real_and_reproducible() -> None:
    data = ThetaData(np.ones((6, 2)), obs_names=[f"s{i}" for i in range(6)])
    graph = np.zeros((6, 6), dtype=float)
    graph[0, 1] = graph[1, 0] = 4.0
    graph[1, 2] = graph[2, 1] = 4.0
    graph[3, 4] = graph[4, 3] = 4.0
    graph[4, 5] = graph[5, 4] = 4.0
    data.obsp["g"] = pd.DataFrame(graph, index=data.obs_names, columns=data.obs_names)

    first = cluster(
        data,
        connectivity_key="g",
        method="leiden",
        seed=13,
        n_iterations=2,
        inplace=False,
    )
    second = cluster(
        data,
        connectivity_key="g",
        method="leiden",
        seed=13,
        n_iterations=2,
        inplace=False,
    )

    assert first.tolist() == second.tolist()
    assert len(first.cat.categories) == 2


def test_invalid_method_resolution_and_graph_are_rejected() -> None:
    data = ThetaData(np.ones((3, 1)), obs_names=["a", "b", "c"])
    data.obsp["g"] = pd.DataFrame(np.eye(3), index=data.obs_names, columns=data.obs_names)
    with pytest.raises(ValidationError, match="Unknown clustering method"):
        cluster(data, method="unknown")
    with pytest.raises(ValidationError, match="positive finite"):
        cluster(data, resolution=0)
    with pytest.raises(ValidationError, match="positive or -1"):
        cluster(data, n_iterations=0)
    data.obsp["bad"] = pd.DataFrame(
        [[0, 1, 0], [2, 0, 0], [0, 0, 0]], index=data.obs_names, columns=data.obs_names
    )
    with pytest.raises(ValidationError, match="symmetric"):
        cluster(data, connectivity_key="bad")


def test_louvain_missing_dependency_is_reported(monkeypatch) -> None:
    """The optional backend reports a declared dependency failure clearly."""
    import importlib

    module = importlib.import_module("thetaverse.ordination._cluster")

    def fail(module_name: str, purpose: str | None = None):
        del purpose
        raise MissingDependencyError(module_name)

    monkeypatch.setattr(module, "require", fail)
    data = ThetaData(np.ones((2, 1)), obs_names=["a", "b"])
    data.obsp["g"] = pd.DataFrame(
        [[0.0, 1.0], [1.0, 0.0]], index=data.obs_names, columns=data.obs_names
    )
    with pytest.raises(MissingDependencyError, match="networkx"):
        cluster(data, connectivity_key="g", method="louvain")


def test_leiden_missing_dependency_is_reported(monkeypatch) -> None:
    """Leiden's optional imports fail through the same explicit boundary."""
    import importlib

    module = importlib.import_module("thetaverse.ordination._cluster")

    def fail(module_name: str, purpose: str | None = None):
        del purpose
        raise MissingDependencyError(module_name)

    monkeypatch.setattr(module, "require", fail)
    data = ThetaData(np.ones((2, 1)), obs_names=["a", "b"])
    data.obsp["g"] = pd.DataFrame(
        [[0.0, 1.0], [1.0, 0.0]], index=data.obs_names, columns=data.obs_names
    )
    with pytest.raises(MissingDependencyError, match="igraph"):
        cluster(data, connectivity_key="g", method="leiden")
