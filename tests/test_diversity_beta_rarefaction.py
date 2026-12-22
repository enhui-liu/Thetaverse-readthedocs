"""Scientific contracts for repeated beta-diversity rarefaction."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.diversity import BetaRarefactionResult, beta_rarefaction


def _counts() -> ThetaData:
    matrix = pd.DataFrame(
        [
            [8, 2, 0, 0],
            [7, 3, 0, 0],
            [0, 0, 8, 2],
            [0, 0, 7, 3],
            [4, 1, 4, 1],
        ],
        index=["a", "b", "c", "d", "e"],
        columns=["f1", "f2", "f3", "f4"],
        dtype=float,
    )
    obs = pd.DataFrame(
        {"group": ["left", "left", "right", "right", "bridge"]},
        index=matrix.index,
    )
    return ThetaData(matrix, obs=obs)


def test_beta_rarefaction_persists_complete_stability_evidence() -> None:
    data = _counts()
    result = beta_rarefaction(
        data,
        sampling_depth=8,
        iterations=5,
        metric="braycurtis",
        correlation_method="spearman",
        clustering_method="upgma",
        confidence_level=0.8,
        seed=7,
    )
    assert isinstance(result, BetaRarefactionResult)
    assert result.coordinates.shape == (5, 2)
    assert result.correlations.shape == (5, 5)
    assert len(result.distance_iterations) == 5 * 10
    assert len(result.coordinate_iterations) == 5 * 5
    assert result.uncertainty.shape == (5, 8)
    assert result.cluster_support["support"].between(0, 1).all()
    assert result.linkage.shape[0] == 4
    assert result.base_tree.endswith(";")
    assert data.uns["beta_rarefaction"]["sampling"] == ("hypergeometric_without_replacement")
    assert data.uns["beta_rarefaction"]["support_trials"] == 4
    assert data.obsm["beta_rarefaction_pcoa"].equals(result.coordinates)
    assert data.obsp["beta_rarefaction_mean_distance"].equals(result.mean_distance)
    for suffix in (
        "distance_iterations",
        "correlations",
        "pcoa_iterations",
        "pcoa_uncertainty",
        "pcoa_variance_iterations",
        "cluster_support",
        "linkage",
        "base_tree",
    ):
        assert f"beta_rarefaction_{suffix}" in data.uns
    assert data.provenance[-1].operation == "tl.beta_rarefaction"


def test_beta_rarefaction_without_replacement_is_exact_at_full_depth() -> None:
    data = _counts()
    result = beta_rarefaction(
        data,
        sampling_depth=10,
        iterations=4,
        seed=2,
        confidence_level=0.8,
        inplace=False,
    )
    np.testing.assert_allclose(result.correlations, 1.0)
    assert result.uncertainty.filter(like="_sd").eq(0.0).all(axis=None)
    assert result.cluster_support["support"].eq(1.0).all()
    for _, subset in result.distance_iterations.groupby(["sample_a", "sample_b"]):
        assert subset["distance"].nunique() == 1


def test_beta_rarefaction_with_replacement_is_explicit_and_variable() -> None:
    result = beta_rarefaction(
        _counts(),
        sampling_depth=10,
        iterations=8,
        with_replacement=True,
        seed=3,
        inplace=False,
    )
    assert result.metadata["sampling"] == "multinomial_with_replacement"
    assert result.uncertainty.filter(like="_sd").gt(0).any(axis=None)
    assert (
        result.distance_iterations.groupby(["sample_a", "sample_b"])["distance"].nunique().max() > 1
    )


def test_beta_rarefaction_drops_only_samples_below_fixed_depth() -> None:
    data = _counts()
    data.X.loc["a"] = [1, 1, 0, 0]
    result = beta_rarefaction(
        data,
        sampling_depth=8,
        iterations=3,
        seed=1,
        inplace=False,
    )
    assert result.metadata["dropped_samples"] == ["a"]
    assert result.metadata["retained_samples"] == ["b", "c", "d", "e"]
    assert list(result.coordinates.index) == ["b", "c", "d", "e"]


def test_beta_rarefaction_inplace_false_is_side_effect_free() -> None:
    data = _counts()
    result = beta_rarefaction(
        data,
        sampling_depth=8,
        iterations=3,
        seed=1,
        inplace=False,
    )
    assert isinstance(result, BetaRarefactionResult)
    assert "beta_rarefaction" not in data.uns
    assert "beta_rarefaction_pcoa" not in data.obsm
    assert "beta_rarefaction_mean_distance" not in data.obsp
    assert len(data.provenance) == 0


def test_beta_rarefaction_distance_iterations_reconstruct_mean_matrix() -> None:
    result = beta_rarefaction(
        _counts(),
        sampling_depth=8,
        iterations=4,
        seed=11,
        inplace=False,
    )
    reconstructed = np.zeros_like(result.mean_distance.to_numpy(dtype=float))
    positions = {sample: index for index, sample in enumerate(result.mean_distance.index)}
    means = result.distance_iterations.groupby(["sample_a", "sample_b"])["distance"].mean()
    for (sample_a, sample_b), value in means.items():
        left, right = positions[sample_a], positions[sample_b]
        reconstructed[left, right] = value
        reconstructed[right, left] = value
    np.testing.assert_allclose(reconstructed, result.mean_distance)


def test_beta_rarefaction_sparse_matches_dense_without_materialising(monkeypatch) -> None:
    dense = _counts()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy(dtype=int)),
        obs=dense.obs.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    expected = beta_rarefaction(
        dense,
        sampling_depth=8,
        iterations=4,
        metric="jaccard",
        confidence_level=0.8,
        seed=13,
        inplace=False,
    )

    def fail_dense(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse beta rarefaction requested a dense feature table")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense)
    actual = beta_rarefaction(
        sparse_data,
        sampling_depth=8,
        iterations=4,
        metric="jaccard",
        confidence_level=0.8,
        seed=13,
        inplace=False,
    )
    for field in (
        "coordinates",
        "uncertainty",
        "correlations",
        "cluster_support",
        "distance_iterations",
        "coordinate_iterations",
        "variance_iterations",
        "mean_distance",
        "linkage",
    ):
        pd.testing.assert_frame_equal(getattr(actual, field), getattr(expected, field))
    assert actual.base_tree == expected.base_tree
    assert actual.metadata == expected.metadata


def test_beta_rarefaction_neighbor_joining_support_is_real_optional_backend() -> None:
    pytest.importorskip("skbio")
    result = beta_rarefaction(
        _counts(),
        sampling_depth=8,
        iterations=3,
        clustering_method="nj",
        seed=5,
        inplace=False,
    )
    assert result.linkage.empty
    assert not result.cluster_support.empty
    assert result.cluster_support["method"].eq("nj").all()
    assert result.cluster_support["support_trials"].eq(2).all()
    assert result.base_tree.endswith(";\n")


@pytest.mark.parametrize("metric", ["weighted_unifrac", "unweighted_unifrac"])
def test_beta_rarefaction_supports_real_phylogenetic_metrics(metric: str) -> None:
    pytest.importorskip("skbio")
    tree = "((f1:1,f2:1):1,(f3:1,f4:1):1);"
    result = beta_rarefaction(
        _counts(),
        sampling_depth=8,
        iterations=3,
        metric=metric,
        tree=tree,
        seed=5,
        inplace=False,
    )
    assert result.metadata["metric"] == metric
    assert result.metadata["tree"] == tree
    assert np.isfinite(result.mean_distance.to_numpy()).all()
    assert np.allclose(result.mean_distance, result.mean_distance.T)


def test_beta_rarefaction_phylogenetic_sparse_path_matches_dense() -> None:
    pytest.importorskip("skbio")
    tree = "((f1:1,f2:1):1,(f3:1,f4:1):1);"
    dense = _counts()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy(dtype=int)),
        obs=dense.obs.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    expected = beta_rarefaction(
        dense,
        sampling_depth=8,
        iterations=3,
        metric="weighted_unifrac",
        tree=tree,
        seed=13,
        inplace=False,
    )
    actual = beta_rarefaction(
        sparse_data,
        sampling_depth=8,
        iterations=3,
        metric="weighted_unifrac",
        tree=tree,
        seed=13,
        inplace=False,
    )
    pd.testing.assert_frame_equal(actual.mean_distance, expected.mean_distance)
    pd.testing.assert_frame_equal(actual.correlations, expected.correlations)


def test_beta_rarefaction_rejects_implicit_or_ignored_phylogeny() -> None:
    with pytest.raises(Exception, match=r"requires.*tree"):
        beta_rarefaction(_counts(), sampling_depth=8, metric="weighted_unifrac", iterations=3)
    with pytest.raises(Exception, match="only valid"):
        beta_rarefaction(
            _counts(),
            sampling_depth=8,
            metric="braycurtis",
            tree="((f1:1,f2:1):1,(f3:1,f4:1):1);",
            iterations=3,
        )


def test_beta_rarefaction_keeps_undefined_constant_distance_correlations_visible() -> None:
    data = ThetaData(
        pd.DataFrame(
            np.eye(4, dtype=int) * 4,
            index=["a", "b", "c", "d"],
            columns=["f1", "f2", "f3", "f4"],
        )
    )
    result = beta_rarefaction(
        data,
        sampling_depth=4,
        iterations=3,
        metric="jaccard",
        seed=1,
        inplace=False,
    )
    off_diagonal = result.correlations.to_numpy()[np.triu_indices(3, k=1)]
    assert np.isnan(off_diagonal).all()
    assert result.metadata["undefined_correlation_pairs"] == 3


def test_beta_rarefaction_rejects_fractional_counts() -> None:
    data = _counts()
    data.X.iloc[0, 0] = 1.5
    with pytest.raises(Exception, match="requires integer counts"):
        beta_rarefaction(data, sampling_depth=2, iterations=3)
    assert "beta_rarefaction" not in data.uns


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"sampling_depth": 0}, "sampling_depth"),
        ({"iterations": 1}, "iterations"),
        ({"metric": "unknown"}, "metric"),
        ({"clustering_method": "ward"}, "clustering_method"),
        ({"correlation_method": "kendall"}, "correlation_method"),
        ({"n_components": 1}, "n_components"),
        ({"with_replacement": "yes"}, "with_replacement"),
        ({"confidence_level": 1.0}, "confidence_level"),
        ({"seed": True}, "seed"),
        ({"key_added": ""}, "key_added"),
    ],
)
def test_beta_rarefaction_rejects_invalid_parameters(
    kwargs: dict[str, object], message: str
) -> None:
    parameters: dict[str, object] = {"sampling_depth": 8, "iterations": 3}
    parameters.update(kwargs)
    with pytest.raises(Exception, match=message):
        beta_rarefaction(_counts(), **parameters)


def test_beta_rarefaction_requires_three_retained_samples() -> None:
    data = _counts()
    data.X.loc[["a", "b", "c"]] = 0
    with pytest.raises(Exception, match="at least 3 samples"):
        beta_rarefaction(data, sampling_depth=8, iterations=3)
