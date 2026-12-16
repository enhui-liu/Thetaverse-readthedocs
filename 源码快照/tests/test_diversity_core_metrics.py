"""Regression tests for the composite diversity workflow."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse import diversity
from thetaverse.core import SparseThetaData, ThetaData, ValidationError


def _counts() -> ThetaData:
    return ThetaData(
        pd.DataFrame(
            [[10, 5, 2, 0], [2, 10, 3, 0], [8, 3, 9, 1], [3, 1, 1, 8], [1, 1, 1, 1]],
            index=["s1", "s2", "s3", "s4", "shallow"],
            columns=["f1", "f2", "f3", "f4"],
        )
    )


def test_core_metrics_creates_manifest_and_all_requested_results() -> None:
    source = _counts()
    result = diversity.core_metrics(
        source,
        sampling_depth=10,
        alpha_metrics=["observed", "shannon"],
        beta_metrics=["braycurtis", "jaccard"],
        seed=11,
    )

    assert result is not source
    assert source.layers == {}
    assert "rarefied" in result.layers
    assert result.obs_names.tolist() == ["s1", "s2", "s3", "s4"]
    manifest = result.uns["core_metrics"]
    json.dumps(manifest)
    assert manifest["effective_sampling_depth"] == 10
    assert manifest["dropped_samples"] == ["shallow"]
    assert manifest["alpha_metrics"] == ["observed", "shannon"]
    assert manifest["beta_metrics"] == ["braycurtis", "jaccard"]
    assert manifest["sample_depths"] == {"s1": 10, "s2": 10, "s3": 10, "s4": 10}
    assert set(result.uns["core_metrics_alpha"]) == {"observed", "shannon"}
    for metric in ("braycurtis", "jaccard"):
        distance_key = manifest["distance_keys"][metric]
        ordination_key = manifest["ordination_keys"][metric]
        assert result.obsp[distance_key].shape == (4, 4)
        assert result.obsm[ordination_key].shape == (4, 2)


def test_core_metrics_is_reproducible_for_dense_and_sparse_inputs() -> None:
    dense = diversity.core_metrics(_counts(), sampling_depth=10, seed=19, beta_metrics="braycurtis")
    sparse = diversity.core_metrics(
        SparseThetaData(_counts().X),
        sampling_depth=10,
        seed=19,
        beta_metrics="braycurtis",
    )
    repeat = diversity.core_metrics(
        _counts(), sampling_depth=10, seed=19, beta_metrics="braycurtis"
    )

    np.testing.assert_array_equal(dense.X.to_numpy(), repeat.X.to_numpy())
    np.testing.assert_array_equal(sparse.to_scipy("rarefied").toarray(), dense.X.to_numpy())
    np.testing.assert_allclose(
        sparse.obsp["core_metrics_braycurtis"].to_numpy(),
        dense.obsp["core_metrics_braycurtis"].to_numpy(),
    )


def test_core_metrics_chunked_composes_observation_and_feature_windows() -> None:
    """The composite forwards both chunk axes without changing its manifest."""
    whole = diversity.core_metrics(
        _counts(),
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        beta_metrics=("braycurtis", "jaccard"),
        seed=19,
    )
    chunked = diversity.core_metrics(
        _counts(),
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        beta_metrics=("braycurtis", "jaccard"),
        seed=19,
        chunk_size=2,
        feature_chunk_size=2,
    )
    np.testing.assert_array_equal(chunked.X.to_numpy(), whole.X.to_numpy())
    pd.testing.assert_frame_equal(
        chunked.uns["core_metrics_alpha"], whole.uns["core_metrics_alpha"]
    )
    for metric in ("braycurtis", "jaccard"):
        np.testing.assert_allclose(
            chunked.obsp[f"core_metrics_{metric}"].to_numpy(),
            whole.obsp[f"core_metrics_{metric}"].to_numpy(),
        )
    assert chunked.uns["core_metrics"]["chunk_size"] == 2
    assert chunked.uns["core_metrics"]["feature_chunk_size"] == 2


def test_core_metrics_chunked_sparse_does_not_cross_dense_boundary(monkeypatch) -> None:
    """A CSR composite uses chunked alpha/beta paths without dense get_matrix."""
    source = SparseThetaData(_counts().X)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked core_metrics unexpectedly requested dense X")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = diversity.core_metrics(
        source,
        sampling_depth=10,
        alpha_metrics="observed",
        beta_metrics="braycurtis",
        seed=19,
        chunk_size=2,
        feature_chunk_size=2,
    )
    assert isinstance(result, SparseThetaData)
    assert result.uns["core_metrics"]["chunk_size"] == 2


def test_core_metrics_chunked_dense_backed_roundtrip(tmp_path) -> None:
    """The composite accepts a dense mmap-backed source with both chunk axes."""
    from thetaverse.io import load_tdata, save_tdata

    source = _counts()
    backed = load_tdata(save_tdata(source, tmp_path / "core-backed", backed=True), backed=True)
    try:
        result = diversity.core_metrics(
            backed,
            sampling_depth=10,
            alpha_metrics="observed",
            beta_metrics="braycurtis",
            seed=19,
            chunk_size=2,
            feature_chunk_size=2,
        )
        assert result.obs_names.tolist() == ["s1", "s2", "s3", "s4"]
        assert result.uns["core_metrics"]["feature_chunk_size"] == 2
    finally:
        backed.close()


def test_core_metrics_with_replacement_is_reproducible_and_manifested() -> None:
    """The QIIME-style replacement option reaches the composite manifest."""
    first = diversity.core_metrics(
        _counts(),
        sampling_depth=10,
        with_replacement=True,
        seed=19,
        alpha_metrics="shannon",
        beta_metrics="braycurtis",
    )
    second = diversity.core_metrics(
        _counts(),
        sampling_depth=10,
        with_replacement=True,
        seed=19,
        alpha_metrics="shannon",
        beta_metrics="braycurtis",
    )
    np.testing.assert_array_equal(first.X.to_numpy(), second.X.to_numpy())
    assert first.X.sum(axis=1).tolist() == [10.0] * first.n_obs
    assert first.uns["core_metrics"]["with_replacement"] is True


def test_core_metrics_keeps_degenerate_presence_distance_auditable() -> None:
    # A high sequencing depth can make every feature present in every sample;
    # Jaccard is then a valid all-zero distance, not a missing result.
    result = diversity.core_metrics(
        tv.datasets.toy_taxonomy(n_samples=6, n_features=5, seed=19),
        beta_metrics="jaccard",
        seed=7,
    )
    manifest = result.uns["core_metrics"]
    assert manifest["ordination_status"]["jaccard"] == "degenerate_zero_distance"
    np.testing.assert_array_equal(result.obsm["core_metrics_jaccard_pcoa"].to_numpy(), 0.0)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"sampling_depth": 0}, "sampling_depth"),
        ({"alpha_metrics": []}, "alpha_metrics"),
        ({"beta_metrics": ["not-a-distance"]}, "Unknown beta_metrics"),
        ({"n_components": 0}, "n_components"),
        ({"with_replacement": "yes"}, "with_replacement"),
        ({"chunk_size": 0}, "chunk_size"),
        ({"feature_chunk_size": True}, "chunk_size"),
    ],
)
def test_core_metrics_rejects_invalid_configuration(
    kwargs: dict[str, object], message: str
) -> None:
    with pytest.raises(ValidationError, match=message):
        diversity.core_metrics(_counts(), **kwargs)
