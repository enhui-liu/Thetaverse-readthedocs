"""Optional CuPy / cuML acceleration: CPU default, fail-closed GPU, kernel parity."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse import _accel
from thetaverse._accel import _gpu_metrics as gpu_metrics
from thetaverse._accel import _metrics_py as py
from thetaverse.core.exceptions import MissingDependencyError, ValidationError
from thetaverse.core.lazy import is_available
from thetaverse.core.thetadata import ThetaData
from thetaverse.diversity._diversity import BETA_METRICS, _pairwise


@pytest.fixture
def counts() -> np.ndarray:
    rng = np.random.default_rng(0)
    mat = rng.poisson(3.0, size=(24, 80)).astype(np.float64)
    mat[0, :] = 0.0
    return mat


@pytest.fixture(autouse=True)
def restore_cpu_accelerator() -> None:
    yield
    tv.settings.cpu_init()


def test_cpu_is_the_default_accelerator() -> None:
    assert tv.settings.accelerator == "cpu"
    info = tv.settings.gpu_info()
    assert info["accelerator"] == "cpu"
    assert "cupy" in info
    assert "cuml" in info


def test_gpu_init_fails_closed_without_cupy() -> None:
    if is_available("cupy"):
        pytest.skip("CuPy is installed in this environment")
    with pytest.raises(MissingDependencyError, match="cupy"):
        tv.settings.gpu_init()
    assert tv.settings.accelerator == "cpu"


def test_accelerator_rejects_unknown_names() -> None:
    with pytest.raises(ValueError, match="cpu"):
        tv.settings.accelerator = "tpu"


def test_numpy_gpu_kernels_match_reference(counts: np.ndarray) -> None:
    xp = np
    np.testing.assert_allclose(
        gpu_metrics.shannon_rows(counts, xp=xp),
        py.shannon_rows(counts),
        rtol=1e-12,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        gpu_metrics.shannon_rows(counts, base=2, xp=xp),
        py.shannon_rows(counts, base=2),
        rtol=1e-12,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        gpu_metrics.simpson_rows(counts, xp=xp),
        py.simpson_rows(counts),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        gpu_metrics.observed_rows(counts, xp=xp),
        py.observed_rows(counts),
    )
    positive = counts + 1.0
    np.testing.assert_allclose(
        gpu_metrics.clr_rows(positive, pseudocount=0.0, xp=xp),
        py.clr_rows(positive, pseudocount=0.0),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        gpu_metrics.braycurtis_pairwise(counts, xp=xp),
        py.braycurtis_pairwise(counts),
        rtol=1e-12,
        atol=1e-12,
    )
    from scipy.spatial.distance import pdist, squareform

    for metric in BETA_METRICS:
        got = gpu_metrics.pairwise_distance(counts, metric=metric, xp=xp)
        expected = _pairwise(counts, metric)
        np.testing.assert_allclose(got, expected, rtol=1e-10, atol=1e-12, equal_nan=True)
        np.testing.assert_allclose(got, got.T, rtol=1e-12, atol=1e-12, equal_nan=True)
        np.testing.assert_allclose(np.diag(got), 0.0, atol=1e-12)
    cosine_ref = squareform(pdist(counts, metric="cosine"))
    np.testing.assert_allclose(
        gpu_metrics.pairwise_distance(counts, metric="cosine", xp=xp),
        cosine_ref,
        rtol=1e-10,
        atol=1e-12,
        equal_nan=True,
    )


def test_numpy_gpu_pca_matches_oriented_svd() -> None:
    rng = np.random.default_rng(1)
    values = rng.normal(size=(12, 7))
    coordinates, singular, vt, total = gpu_metrics.dense_pca(
        values, n_components=3, center=True, xp=np
    )
    centred = values - values.mean(axis=0)
    u, s, host_vt = np.linalg.svd(centred, full_matrices=False)
    u = u[:, :3]
    s = s[:3]
    host_vt = host_vt[:3]
    for component in range(3):
        pivot = int(np.argmax(np.abs(host_vt[component])))
        if host_vt[component, pivot] < 0.0:
            u[:, component] *= -1.0
            host_vt[component] *= -1.0
    np.testing.assert_allclose(coordinates, u * s, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(singular, s, rtol=1e-12)
    np.testing.assert_allclose(vt, host_vt, rtol=1e-10, atol=1e-12)
    assert total > 0.0


def test_pca_gpu_flag_fails_closed_without_cupy() -> None:
    if is_available("cupy"):
        pytest.skip("CuPy is installed in this environment")
    table = pd.DataFrame(
        [[1.0, 2.0, 3.0], [2.0, 1.0, 0.0], [4.0, 0.0, 1.0], [0.0, 3.0, 2.0]],
        index=["s1", "s2", "s3", "s4"],
        columns=["f1", "f2", "f3"],
    )
    tdata = ThetaData(table, assay_type="taxonomy")
    with pytest.raises(MissingDependencyError, match="cupy"):
        tv.ordination.pca(tdata, n_components=2, accelerator="gpu")
    cpu = tv.ordination.pca(tdata, n_components=2, accelerator="cpu")
    assert list(cpu.columns) == ["PC1", "PC2"]


def test_pca_rejects_gpu_with_chunk_size() -> None:
    table = pd.DataFrame(
        np.arange(20, dtype=float).reshape(4, 5),
        index=["s1", "s2", "s3", "s4"],
        columns=list("abcde"),
    )
    tdata = ThetaData(table, assay_type="taxonomy")
    with pytest.raises(ValidationError, match="chunk_size"):
        tv.ordination.pca(tdata, n_components=2, chunk_size=2, accelerator="gpu")
    with pytest.raises(ValidationError, match="chunk_size"):
        tv.ordination.pca(tdata, n_components=2, chunk_size=2, accelerator="cuml")


def test_pca_cuml_fails_closed_without_cuml() -> None:
    if is_available("cuml"):
        pytest.skip("cuML is installed in this environment")
    table = pd.DataFrame(
        [[1.0, 2.0, 3.0], [2.0, 1.0, 0.0], [4.0, 0.0, 1.0], [0.0, 3.0, 2.0]],
        index=["s1", "s2", "s3", "s4"],
        columns=["f1", "f2", "f3"],
    )
    tdata = ThetaData(table, assay_type="taxonomy")
    with pytest.raises(MissingDependencyError, match="cuml"):
        tv.ordination.pca(tdata, n_components=2, accelerator="cuml")


def test_pairwise_unknown_metric_fails_closed() -> None:
    with pytest.raises((ValidationError, ValueError), match="Unknown"):
        gpu_metrics.pairwise_distance(np.ones((3, 2)), metric="unifrac", xp=np)


def test_beta_gpu_mode_fails_closed_without_cupy(counts: np.ndarray) -> None:
    if is_available("cupy"):
        pytest.skip("CuPy is installed in this environment")
    tv.settings._accelerator = "gpu"
    try:
        with pytest.raises(MissingDependencyError, match="cupy"):
            _pairwise(counts, "euclidean")
    finally:
        tv.settings.cpu_init()


@pytest.mark.skipif(not is_available("cupy"), reason="CuPy is not installed")
def test_cupy_kernels_match_numpy_when_present(counts: np.ndarray) -> None:
    import cupy as cp

    np.testing.assert_allclose(
        gpu_metrics.shannon_rows(counts, xp=cp),
        py.shannon_rows(counts),
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        gpu_metrics.braycurtis_pairwise(counts, xp=cp),
        py.braycurtis_pairwise(counts),
        rtol=1e-10,
        atol=1e-12,
    )
    info = tv.settings.gpu_init()
    assert info["accelerator"] == "gpu"
    try:
        np.testing.assert_allclose(
            _accel.shannon_rows(counts),
            py.shannon_rows(counts),
            rtol=1e-10,
            atol=1e-12,
        )
    finally:
        tv.settings.cpu_init()
