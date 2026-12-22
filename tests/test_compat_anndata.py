"""Dual-accept: pp / tl operate on AnnData and sync results back."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse import differential, diversity, integrate, ml, ordination, pp
from thetaverse.core import ThetaData
from thetaverse.core.lazy import is_available
from thetaverse.io import to_anndata

pytestmark = pytest.mark.skipif(
    not is_available("anndata"),
    reason="anndata not installed (thetaverse[scverse])",
)


def _counts(n_obs: int = 10, n_vars: int = 12, seed: int = 1) -> ThetaData:
    rng = np.random.default_rng(seed)
    X = pd.DataFrame(
        rng.poisson(5, size=(n_obs, n_vars)).astype(float) + 1.0,
        index=[f"s{i}" for i in range(n_obs)],
        columns=[f"f{i}" for i in range(n_vars)],
    )
    obs = pd.DataFrame(
        {"group": ["case"] * (n_obs // 2) + ["ctrl"] * (n_obs - n_obs // 2)},
        index=X.index,
    )
    return ThetaData(X, obs=obs, assay_type="taxonomy", name="counts")


def test_relative_abundance_on_anndata_returns_anndata() -> None:
    adata = to_anndata(_counts())
    out = pp.relative_abundance(adata, copy=True)
    assert type(out).__name__ == "AnnData"
    assert out is not adata
    totals = np.asarray(out.X).sum(axis=1)
    assert np.allclose(totals, 1.0)


def test_relative_abundance_inplace_syncs_original() -> None:
    adata = to_anndata(_counts())
    out = pp.relative_abundance(adata, copy=False)
    assert out is adata
    assert "relative" in adata.layers
    assert "counts" in adata.layers
    assert np.allclose(np.asarray(adata.X).sum(axis=1), 1.0)


def test_presence_absence_on_anndata_returns_binary_layer() -> None:
    adata = to_anndata(_counts())
    out = pp.presence_absence(adata, copy=True)
    assert type(out).__name__ == "AnnData"
    values = np.asarray(out.X)
    assert set(np.unique(values)) <= {0.0, 1.0}
    assert "presence_absence" in out.layers
    assert "counts" in out.layers


def test_sparse_anndata_dual_accept_preserves_csr() -> None:
    """AnnData dual-accept should not densify an in-memory CSR assay."""
    from scipy import sparse

    adata = to_anndata(_counts(), sparse=True)
    copied = pp.relative_abundance(adata, copy=True)
    assert sparse.isspmatrix_csr(copied.X)
    assert sparse.isspmatrix_csr(copied.layers["counts"])

    result = pp.relative_abundance(adata, copy=False)
    assert result is adata
    assert sparse.isspmatrix_csr(adata.X)
    assert sparse.isspmatrix_csr(adata.layers["counts"])
    assert sparse.isspmatrix_csr(adata.layers["relative"])


def test_alpha_diversity_writes_obs_and_uns() -> None:
    import json

    adata = to_anndata(_counts())
    table = diversity.alpha_diversity(adata, metric=["shannon", "observed"], inplace=True)
    assert isinstance(table, pd.DataFrame)
    assert "alpha_diversity_shannon" in adata.obs.columns
    assert "alpha_diversity" in adata.uns
    provenance = adata.uns["thetaverse"]["provenance"]
    if isinstance(provenance, str):
        provenance = json.loads(provenance)
    assert "tl.alpha_diversity" in [r["operation"] for r in provenance]


def test_graph_analysis_dual_accept_syncs_neighbors_and_embedding() -> None:
    """Distance graphs and spectral coordinates use the same AnnData bridge."""
    adata = to_anndata(_counts())
    diversity.beta_diversity(adata, metric="braycurtis", inplace=True)
    graph = ordination.neighbors(adata, distance_key="braycurtis", n_neighbors=3, inplace=True)
    assert isinstance(graph, pd.DataFrame)
    assert "neighbors_connectivities" in adata.obsp
    coordinates = ordination.spectral_embedding(
        adata,
        connectivity_key="neighbors_connectivities",
        n_components=2,
        inplace=True,
    )
    assert isinstance(coordinates, pd.DataFrame)
    assert "spectral" in adata.obsm
    assert "spectral_eigenvalues" in adata.uns
    labels = ordination.cluster(
        adata,
        connectivity_key="neighbors_connectivities",
        method="connected_components",
        inplace=True,
    )
    assert isinstance(labels, pd.Series)
    assert "cluster" in adata.obs
    assert "cluster" in adata.uns


def test_filter_features_shape_change_on_anndata() -> None:
    tdata = _counts()
    tdata.X.iloc[:, -1] = 0.0
    adata = to_anndata(tdata)
    out = pp.filter_features(adata, min_prevalence=0.5, copy=True)
    assert out.n_vars < adata.n_vars
    assert type(out).__name__ == "AnnData"


def test_highly_variable_features_on_anndata_preserves_annotations() -> None:
    adata = to_anndata(_counts())
    out = pp.highly_variable_features(adata, n_top_features=4, copy=True)
    assert type(out).__name__ == "AnnData"
    assert out.var["highly_variable"].sum() == 4
    assert "highly_variable" in out.uns
    assert "highly_variable" not in adata.var


def test_highly_variable_selection_flows_through_pca_and_beta_on_anndata() -> None:
    adata = to_anndata(_counts())
    pp.highly_variable_features(adata, n_top_features=4, copy=False)
    ordination.pca(adata, n_components=2, use_highly_variable=True, inplace=True)
    distances = diversity.beta_diversity(
        adata,
        metric="braycurtis",
        use_highly_variable=True,
        inplace=True,
    )

    assert distances.shape == (adata.n_obs, adata.n_obs)
    assert adata.obsm["pca"].shape == (adata.n_obs, 2)
    assert adata.uns["thetaverse"]["provenance"]


def test_paired_differential_abundance_on_anndata_syncs_result() -> None:
    tdata = _counts(n_obs=12)
    tdata.obs["subject"] = np.repeat([f"p{i}" for i in range(6)], 2)
    tdata.obs["visit"] = np.tile(["before", "after"], 6)
    adata = to_anndata(tdata)

    result = differential.paired_differential_abundance(
        adata,
        group_key="visit",
        subject_key="subject",
        min_pairs=3,
        inplace=True,
    )

    assert isinstance(result, pd.DataFrame)
    assert result["n_pairs"].eq(6).all()
    assert "paired_differential_abundance" in adata.uns


def test_rank_features_groups_on_anndata_syncs_tidy_table() -> None:
    adata = to_anndata(_counts(n_obs=12))
    result = ml.rank_features_groups(adata, group_key="group", n_top_features=3, inplace=True)

    assert isinstance(result, pd.DataFrame)
    assert set(result["group"]) == {"case", "ctrl"}
    assert result.groupby("group", observed=True).size().to_dict() == {"case": 3, "ctrl": 3}
    stored = adata.uns["rank_features_groups"]
    assert isinstance(stored, pd.DataFrame)
    pd.testing.assert_frame_equal(stored, result)


def test_aggregate_samples_on_anndata_returns_grouped_anndata() -> None:
    adata = to_anndata(_counts(n_obs=12))
    result = integrate.aggregate_samples(adata, by="group")

    assert type(result).__name__ == "AnnData"
    assert result.n_obs == 2
    assert result.obs_names.tolist() == ["case", "ctrl"]
    assert result.obs["n_samples"].tolist() == [6, 6]
    assert result.obs["source_samples"].str.len().gt(0).all()


def test_paired_nb_gee_on_anndata_syncs_count_result() -> None:
    pytest.importorskip("statsmodels")
    tdata = _counts(n_obs=12)
    tdata.obs["subject"] = np.repeat([f"p{i}" for i in range(6)], 2)
    tdata.obs["visit"] = np.tile(["before", "after"], 6)
    adata = to_anndata(tdata)

    result = differential.paired_differential_abundance(
        adata,
        group_key="visit",
        subject_key="subject",
        method="nb_gee",
        min_pairs=3,
        inplace=True,
    )

    assert set(result["fit_status"]) == {"ok"}
    stored = adata.uns["paired_differential_abundance"]
    assert isinstance(stored, pd.DataFrame)
    assert "group_coefficient" in stored.columns


def test_microassay_path_unchanged() -> None:
    tdata = _counts()
    out = pp.relative_abundance(tdata, copy=True)
    assert isinstance(out, ThetaData)
    assert np.allclose(out.X.sum(axis=1).to_numpy(), 1.0)


def test_pl_downstream_accepts_anndata() -> None:
    """Downstream plots dual-accept AnnData the same way pp / tl do."""
    pytest.importorskip("matplotlib")
    from thetaverse import pl

    tdata = _counts()
    diversity.alpha_diversity(tdata, metric=["shannon"], inplace=True)
    diversity.beta_diversity(tdata, metric="braycurtis", inplace=True)
    ordination.pcoa(tdata, n_components=2, inplace=True)
    adata = to_anndata(tdata)

    ax = pl.downstream.plot_ordination(adata, color="group")
    assert ax is not None
    heat = pl.downstream.plot_distance_heatmap(adata, key="braycurtis")
    assert heat is not None
    alpha_ax = pl.downstream.plot_alpha_diversity(adata, group_key="group")
    assert alpha_ax is not None
