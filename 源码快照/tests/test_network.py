"""ThetaData-native co-occurrence network analysis and rendering."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import ThetaData
from thetaverse.core.exceptions import ValidationError


def _network_data() -> ThetaData:
    data = tv.datasets.toy_taxonomy(n_samples=12, n_features=18, seed=19)
    trends = {
        "P0": np.linspace(8.0, 44.0, data.n_obs),
        "P1": np.linspace(10.0, 50.0, data.n_obs),
        "P2": np.linspace(50.0, 12.0, data.n_obs),
        "P3": np.linspace(6.0, 36.0, data.n_obs),
    }
    for feature in data.var_names:
        data.X.loc[:, feature] = trends[str(data.var.loc[feature, "phylum"])]
    return data


def test_theta_data_network_stores_complete_auditable_result() -> None:
    data = _network_data()
    result = tv.network.cooccurrence_network_tdata(
        data,
        taxonomy_key="phylum",
        min_total=0.0,
    )
    assert result is data.uns["cooccurrence_network"]
    assert set(result) >= {"collapsed", "corr", "pval", "edges", "roles", "metadata"}
    assert list(result["collapsed"].index) == ["P0", "P1", "P2", "P3"]
    assert set(result["edges"].columns) == {"source", "target", "weight", "pvalue", "sign"}
    assert set(result["roles"].columns) == {"node", "zi", "pi", "role", "module"}
    assert result["metadata"]["taxonomy_key"] == "phylum"
    assert result["metadata"]["n_edges"] == len(result["edges"])
    assert tv.core.get_cooccurrence_network(data) is result
    assert data.provenance[-1].operation == "tl.cooccurrence_network"


def test_network_caps_features_after_collapse_and_recomputes_edges() -> None:
    data = _network_data()
    result = tv.network.cooccurrence_network_tdata(data, max_features=2, min_total=0.0)
    assert len(result["collapsed"]) == 2
    assert result["metadata"]["selected_features"] == ["P1", "P0"]
    assert set(result["roles"]["node"]) == {"P0", "P1"}


def test_network_rejects_negative_values() -> None:
    data = _network_data()
    data.X.iloc[0, 0] = -1.0
    with pytest.raises(ValidationError, match="non-negative"):
        tv.network.cooccurrence_network_tdata(data)


def test_network_dual_accept_round_trips_through_anndata() -> None:
    pytest.importorskip("anndata")
    data = _network_data()
    adata = tv.io.to_anndata(data)
    tv.network.cooccurrence_network_tdata(adata, taxonomy_key="phylum", min_total=0.0)
    restored = tv.io.from_anndata(adata)
    result = tv.core.get_cooccurrence_network(restored)
    assert result is not None
    assert isinstance(result["edges"], pd.DataFrame)


@pytest.mark.plot
def test_network_plot_uses_role_shapes_and_plot_spec() -> None:
    pytest.importorskip("matplotlib")
    data = _network_data()
    tv.network.cooccurrence_network_tdata(data, min_total=0.0)
    ax = tv.pl.plot_cooccurrence_network(data, label_top=2)
    assert ax.figure is not None
    assert "Co-occurrence network" in ax.get_title()
    figure_ax = tv.pl.spec("cooccurrence_network", top_n=2, label_top=1).render(data)
    assert figure_ax.figure is not None
    import matplotlib.pyplot as plt

    plt.close(ax.figure)
    plt.close(figure_ax.figure)
