"""Phylogeny-aware diversity and action contracts."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import thetaverse as tv
from thetaverse.core import SparseThetaData, ThetaData, ValidationError


def _data() -> ThetaData:
    source = tv.datasets.toy_taxonomy(n_samples=6, n_features=3, seed=17)
    features = ["f1", "f2", "f3"]
    return ThetaData(
        source.X.set_axis(features, axis=1),
        obs=source.obs.copy(),
        var=pd.DataFrame(index=features),
    )


def _tree() -> str:
    # A rooted, fully branch-length annotated tree accepted by scikit-bio.
    return "((f1:1,f2:1):1,f3:1);"


def test_faith_pd_runs_against_current_scikit_bio_api() -> None:
    pytest.importorskip("skbio")
    data = _data()
    scores = tv.phylogeny.faith_pd(data, _tree())
    assert scores.index.equals(data.obs_names)
    assert np.isfinite(scores.to_numpy(dtype=float)).all()
    assert data.obs["faith_pd"].equals(scores)
    assert "faith_pd" in data.uns


def test_unifrac_weighted_and_unweighted_store_aligned_distances() -> None:
    pytest.importorskip("skbio")
    data = _data()
    weighted = tv.phylogeny.unifrac(data, _tree(), weighted=True, key_added="weighted")
    unweighted = tv.phylogeny.unifrac(data, _tree(), weighted=False, key_added="unweighted")
    for key, result in (("weighted", weighted), ("unweighted", unweighted)):
        assert result.index.equals(data.obs_names)
        assert result.columns.equals(data.obs_names)
        assert np.isfinite(result.to_numpy(dtype=float)).all()
        assert np.allclose(result.to_numpy(), result.to_numpy().T)
        assert np.allclose(np.diag(result), 0.0)
        assert data.obsp[key].equals(result)


def test_core_metrics_phylogenetic_is_one_reproducible_tree_aware_workflow() -> None:
    """Phylogenetic core metrics share one rarefied layer and manifest."""
    pytest.importorskip("skbio")
    source = _data()
    result = tv.phylogeny.core_metrics_phylogenetic(
        source,
        _tree(),
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        seed=19,
    )

    assert result is not source
    assert source.layers == {}
    manifest = result.uns["core_metrics_phylogenetic"]
    assert manifest["effective_sampling_depth"] == 10
    assert manifest["tree"] == _tree()
    assert manifest["beta_metrics"] == ["weighted_unifrac", "unweighted_unifrac"]
    assert set(result.uns["core_metrics_phylogenetic_alpha"]) == {"observed", "shannon"}
    assert "core_metrics_phylogenetic_faith_pd" in result.obs
    for metric in manifest["beta_metrics"]:
        distance_key = manifest["distance_keys"][metric]
        ordination_key = manifest["ordination_keys"][metric]
        assert result.obsp[distance_key].shape == (6, 6)
        assert result.obsm[ordination_key].shape == (6, 2)


def test_core_metrics_phylogenetic_observation_chunked_matches_whole() -> None:
    """Tree-aware composites preserve draws and alpha evidence by window."""
    pytest.importorskip("skbio")
    whole = tv.phylogeny.core_metrics_phylogenetic(
        _data(), _tree(), sampling_depth=10, alpha_metrics=("observed", "shannon"), seed=19
    )
    chunked = tv.phylogeny.core_metrics_phylogenetic(
        _data(),
        _tree(),
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        seed=19,
        chunk_size=2,
    )
    np.testing.assert_array_equal(chunked.X.to_numpy(), whole.X.to_numpy())
    pd.testing.assert_frame_equal(
        chunked.uns["core_metrics_phylogenetic_alpha"],
        whole.uns["core_metrics_phylogenetic_alpha"],
    )
    for metric in ("weighted_unifrac", "unweighted_unifrac"):
        np.testing.assert_allclose(
            chunked.obsp[f"core_metrics_phylogenetic_{metric}"].to_numpy(),
            whole.obsp[f"core_metrics_phylogenetic_{metric}"].to_numpy(),
        )
    np.testing.assert_allclose(
        chunked.obs["core_metrics_phylogenetic_faith_pd"].to_numpy(),
        whole.obs["core_metrics_phylogenetic_faith_pd"].to_numpy(),
    )
    assert chunked.uns["core_metrics_phylogenetic"]["chunk_size"] == 2


def test_core_metrics_phylogenetic_rejects_missing_tree() -> None:
    with pytest.raises(ValidationError, match="requires a rooted tree"):
        tv.phylogeny.core_metrics_phylogenetic(_data(), None)


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_core_metrics_phylogenetic_rejects_invalid_chunk_size(chunk_size: object) -> None:
    with pytest.raises(ValidationError, match="chunk_size"):
        tv.phylogeny.core_metrics_phylogenetic(_data(), _tree(), chunk_size=chunk_size)  # type: ignore[arg-type]


def test_sparse_phylogenetic_metrics_bound_dense_materialisation(monkeypatch) -> None:
    """Sparse Faith/UniFrac agree with dense results without expanding the table."""
    pytest.importorskip("skbio")
    dense = _data()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy(dtype=float)),
        obs=dense.obs.copy(),
        var=dense.var.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
        assay_type=dense.assay_type,
    )
    expected_faith = tv.phylogeny.faith_pd(dense, _tree(), inplace=False)
    expected_weighted = tv.phylogeny.unifrac(dense, _tree(), weighted=True, inplace=False)
    expected_unweighted = tv.phylogeny.unifrac(dense, _tree(), weighted=False, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse phylogenetic metrics unexpectedly requested a dense table")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    faith = tv.phylogeny.faith_pd(sparse_data, _tree(), inplace=False)
    weighted = tv.phylogeny.unifrac(sparse_data, _tree(), weighted=True, inplace=False)
    unweighted = tv.phylogeny.unifrac(sparse_data, _tree(), weighted=False, inplace=False)

    np.testing.assert_allclose(faith.to_numpy(), expected_faith.to_numpy())
    np.testing.assert_allclose(weighted.to_numpy(), expected_weighted.to_numpy())
    np.testing.assert_allclose(unweighted.to_numpy(), expected_unweighted.to_numpy())
    assert weighted.index.equals(sparse_data.obs_names)
    assert unweighted.columns.equals(sparse_data.obs_names)


def test_load_tree_accepts_long_newick_strings_without_filename_probe_error() -> None:
    pytest.importorskip("skbio")
    newick = "(" + ",".join(f"f{i}:1" for i in range(80)) + ");"
    tree = tv.phylogeny.load_tree(newick)
    assert len(list(tree.tips())) == 80
