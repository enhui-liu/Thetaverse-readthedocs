"""Optional Cython acceleration vs pure-Python reference kernels."""

from __future__ import annotations

import numpy as np
import pytest

from thetaverse import _accel
from thetaverse._accel import _metrics_py as py
from thetaverse.diversity import chao1, observed_features, shannon, simpson


@pytest.fixture
def counts() -> np.ndarray:
    rng = np.random.default_rng(0)
    mat = rng.poisson(3.0, size=(24, 80)).astype(np.float64)
    mat[0, :] = 0.0  # all-zero row edge case
    return mat


def test_backend_is_documented() -> None:
    assert _accel.backend() in {"cython", "python"}
    assert isinstance(_accel.is_accelerated(), bool)


def test_shannon_matches_public_api(counts: np.ndarray) -> None:
    np.testing.assert_allclose(shannon(counts), py.shannon_rows(counts), rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(
        shannon(counts, base=2),
        py.shannon_rows(counts, base=2),
        rtol=1e-12,
        atol=1e-12,
    )


def test_simpson_matches_public_api(counts: np.ndarray) -> None:
    np.testing.assert_allclose(simpson(counts), py.simpson_rows(counts), rtol=1e-12)
    np.testing.assert_allclose(
        simpson(counts, inverse=True),
        py.simpson_rows(counts, inverse=True),
        rtol=1e-12,
    )


def test_observed_and_chao1(counts: np.ndarray) -> None:
    np.testing.assert_allclose(observed_features(counts), py.observed_rows(counts), rtol=0, atol=0)
    np.testing.assert_allclose(chao1(counts), py.chao1_rows(counts), rtol=1e-12)


def test_clr_and_multiplicative_replacement(counts: np.ndarray) -> None:
    positive = counts + 1.0
    np.testing.assert_allclose(
        _accel.clr_rows(positive, pseudocount=0.0),
        py.clr_rows(positive, pseudocount=0.0),
        rtol=1e-12,
    )
    # Skip the intentional all-zero edge row used by other tests.
    body = counts[1:]
    np.testing.assert_allclose(
        _accel.multiplicative_replacement_rows(body, delta=None),
        py.multiplicative_replacement_rows(body, delta=None),
        rtol=1e-10,
        atol=1e-12,
    )


def test_braycurtis_matches_scipy(counts: np.ndarray) -> None:
    from scipy.spatial.distance import pdist, squareform

    expected = squareform(pdist(counts, metric="braycurtis"))
    got = _accel.braycurtis_pairwise(counts)
    np.testing.assert_allclose(got, expected, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(got, py.braycurtis_pairwise(counts), rtol=1e-12)


@pytest.mark.skipif(
    not _accel.is_accelerated(),
    reason="Cython extension not built (install with Cython + C compiler)",
)
def test_cython_backend_is_active_when_built() -> None:
    assert _accel.backend() == "cython"
    assert _accel.is_accelerated() is True


def test_cython_and_python_kernels_agree_when_both_present(counts: np.ndarray) -> None:
    """If the extension is built, its outputs match the pure-Python reference."""
    if not _accel.is_accelerated():
        pytest.skip("Cython extension not built")
    from thetaverse._accel import _metrics as cy  # type: ignore[attr-defined]

    np.testing.assert_allclose(cy.shannon_rows(counts), py.shannon_rows(counts), rtol=1e-12)
    np.testing.assert_allclose(cy.simpson_rows(counts), py.simpson_rows(counts), rtol=1e-12)
    np.testing.assert_allclose(cy.observed_rows(counts), py.observed_rows(counts))
    np.testing.assert_allclose(cy.chao1_rows(counts), py.chao1_rows(counts), rtol=1e-12)
    np.testing.assert_allclose(
        cy.braycurtis_pairwise(counts),
        py.braycurtis_pairwise(counts),
        rtol=1e-12,
    )
