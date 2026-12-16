"""Tests for alpha-diversity group significance."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse import diversity
from thetaverse.core import SparseThetaData, ThetaData, ValidationError
from thetaverse.core.getters import get_alpha_group_significance


def _assay() -> ThetaData:
    values = np.asarray(
        [
            [90, 10, 0],
            [85, 15, 0],
            [95, 5, 0],
            [45, 35, 20],
            [40, 30, 30],
            [50, 25, 25],
            [5, 5, 90],
            [10, 10, 80],
            [8, 12, 80],
        ],
        dtype=float,
    )
    obs = pd.DataFrame({"group": ["control"] * 3 + ["case"] * 3 + ["recovery"] * 3})
    return ThetaData(pd.DataFrame(values, columns=["a", "b", "c"]), obs=obs)


def test_alpha_group_significance_global_and_pairwise_are_tidy() -> None:
    result = diversity.alpha_group_significance(
        _assay(), group_key="group", metric="shannon", min_group_size=2, inplace=False
    )

    assert result["comparison"].tolist() == ["global", "pairwise", "pairwise", "pairwise"]
    assert set(result.loc[result["comparison"] == "pairwise", "method"]) == {"mannwhitney"}
    assert result.loc[0, "effect_size_name"] == "eta_squared"
    assert np.isfinite(result["pvalue"]).all()
    assert np.isfinite(result.loc[result["comparison"] == "pairwise", "qvalue"]).all()
    assert result.loc[0, "significant"]


def test_alpha_group_significance_anova_and_inplace_getter() -> None:
    assay = _assay()
    result = diversity.alpha_group_significance(
        assay,
        group_key="group",
        metric="observed",
        method="anova",
        pairwise=False,
    )

    assert result.shape[0] == 1
    assert result.iloc[0]["method"] == "anova"
    assert result.iloc[0]["effect_size_name"] == "eta_squared"
    assert "alpha_diversity_observed" in assay.obs
    assert get_alpha_group_significance(assay).equals(assay.uns["alpha_group_significance"])
    assert assay.provenance[-1].operation == "tl.alpha_group_significance"
    assert "0 pairwise comparison(s)" in assay.provenance[-1].notes


def test_alpha_group_significance_feeds_grouped_plot_annotation() -> None:
    pytest.importorskip("matplotlib")
    assay = _assay()
    diversity.alpha_group_significance(assay, group_key="group", metric="shannon")
    axis = tv.pl.plot_alpha_diversity(assay, metric="shannon", group_key="group")
    assert "kruskal p=" in axis.get_title()
    import matplotlib.pyplot as plt

    plt.close("all")


def test_alpha_group_significance_sparse_matches_dense_global() -> None:
    dense = _assay()
    sparse = SparseThetaData(dense.X, obs=dense.obs, var=dense.var)
    dense_result = diversity.alpha_group_significance(
        dense, group_key="group", pairwise=False, inplace=False
    )
    sparse_result = diversity.alpha_group_significance(
        sparse, group_key="group", pairwise=False, inplace=False
    )
    assert sparse_result.iloc[0]["statistic"] == pytest.approx(dense_result.iloc[0]["statistic"])
    assert sparse_result.iloc[0]["pvalue"] == pytest.approx(dense_result.iloc[0]["pvalue"])


def test_alpha_group_significance_identical_values_are_explicitly_null() -> None:
    assay = ThetaData(
        pd.DataFrame(np.ones((6, 3)), columns=["a", "b", "c"]),
        obs=pd.DataFrame({"group": ["a"] * 3 + ["b"] * 3}),
    )
    result = diversity.alpha_group_significance(assay, group_key="group", inplace=False)
    assert result["statistic"].tolist() == [0.0, 0.0]
    assert result["pvalue"].tolist() == [1.0, 1.0]
    assert result["effect_size"].tolist() == [0.0, 0.0]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"method": "not-a-method"}, "Unknown alpha-group method"),
        ({"metric": "not-a-metric"}, "Unknown alpha-diversity metric"),
        ({"alpha": 0.0}, "alpha must be"),
        ({"min_group_size": 1}, "min_group_size"),
    ],
)
def test_alpha_group_significance_rejects_invalid_options(
    kwargs: dict[str, object], message: str
) -> None:
    with pytest.raises(ValidationError, match=message):
        diversity.alpha_group_significance(_assay(), group_key="group", **kwargs)


def test_alpha_group_significance_rejects_missing_labels_and_small_groups() -> None:
    assay = _assay()
    assay.obs.loc[assay.obs.index[0], "group"] = None
    with pytest.raises(ValidationError, match="missing"):
        diversity.alpha_group_significance(assay, group_key="group")

    assay = _assay()
    assay.obs.loc[assay.obs.index[:2], "group"] = "singleton"
    with pytest.raises(ValidationError, match="too small"):
        diversity.alpha_group_significance(assay, group_key="group")
