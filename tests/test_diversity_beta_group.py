"""Tests for beta-diversity group significance."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import pdist, squareform

import thetaverse as tv
from thetaverse import diversity, ordination
from thetaverse.core import ThetaData, ValidationError


def _assay() -> ThetaData:
    samples = [f"s{i}" for i in range(9)]
    values = np.asarray(
        [[0, 0], [0, 1], [1, 0], [8, 8], [8, 9], [9, 8], [3, 3], [3, 4], [4, 3]],
        dtype=float,
    )
    tdata = ThetaData(
        pd.DataFrame(values, index=samples, columns=["f1", "f2"]),
        obs=pd.DataFrame(
            {"group": ["control"] * 3 + ["case"] * 3 + ["recovery"] * 3}, index=samples
        ),
    )
    tdata.obsp["euclidean"] = pd.DataFrame(
        squareform(pdist(values)), index=samples, columns=samples
    )
    return tdata


def _covariate_assay() -> ThetaData:
    """Construct a group effect that is explained by a continuous nuisance axis."""
    samples = [f"s{i}" for i in range(12)]
    age = np.arange(12, dtype=float)
    # The second coordinate is balanced within both groups, so only age should
    # explain the apparent separation between the first six and last six.
    values = np.column_stack([age, np.asarray([0, 1] * 6, dtype=float)])
    tdata = ThetaData(
        pd.DataFrame(values, index=samples, columns=["age_axis", "balanced_axis"]),
        obs=pd.DataFrame({"group": ["control"] * 6 + ["case"] * 6, "age": age}, index=samples),
    )
    tdata.obsp["euclidean"] = pd.DataFrame(
        squareform(pdist(values)), index=samples, columns=samples
    )
    return tdata


def _interaction_assay() -> ThetaData:
    """Construct a reproducible group-by-time interaction in two dimensions."""
    samples = [f"s{i}" for i in range(12)]
    groups = np.asarray(["control"] * 6 + ["case"] * 6, dtype=object)
    time = np.tile(np.asarray([0.0, 1.0, 2.0]), 4)
    # The control slope is one while the case slope is four; a main-effect-only
    # model cannot represent that change in trajectory.
    response = np.where(groups == "control", time, 4.0 * time)
    values = np.column_stack([np.arange(12, dtype=float) * 0.01, response])
    tdata = ThetaData(
        pd.DataFrame(values, index=samples, columns=["noise", "response"]),
        obs=pd.DataFrame({"group": groups, "time": time}, index=samples),
    )
    tdata.obsp["euclidean"] = pd.DataFrame(
        squareform(pdist(values)), index=samples, columns=samples
    )
    return tdata


@pytest.mark.parametrize("method", ["permanova", "anosim", "permdisp"])
def test_beta_group_significance_global_and_pairwise(method: str) -> None:
    result = diversity.beta_group_significance(
        _assay(),
        group_key="group",
        distance_key="euclidean",
        method=method,
        permutations=9,
        seed=4,
    )
    assert result["comparison"].tolist() == ["global", "pairwise", "pairwise", "pairwise"]
    assert result["method"].eq(method).all()
    assert set(result.loc[result["comparison"] == "pairwise", "qvalue"].dropna())
    assert result.loc[0, "distance_key"] == "euclidean"


def test_beta_group_significance_is_deterministic_and_stores_tidy_table() -> None:
    tdata = _assay()
    first = diversity.beta_group_significance(
        tdata,
        group_key="group",
        distance_key="euclidean",
        permutations=19,
        seed=3,
        pairwise=False,
    )
    second = diversity.beta_group_significance(
        _assay(),
        group_key="group",
        distance_key="euclidean",
        permutations=19,
        seed=3,
        pairwise=False,
    )
    pd.testing.assert_frame_equal(first, second)
    assert tv.get_beta_group_significance(tdata).equals(tdata.uns["beta_group_significance"])
    assert tdata.provenance[-1].operation == "tl.beta_group_significance"


def test_beta_group_significance_permdisp_median_and_no_pairs() -> None:
    result = diversity.beta_group_significance(
        _assay(),
        group_key="group",
        distance_key="euclidean",
        method="permdisp",
        permdisp_test="median",
        pairwise=False,
        permutations=0,
        inplace=False,
    )
    assert result.shape[0] == 1
    assert result.iloc[0]["permdisp_test"] == "median"
    assert np.isnan(result.iloc[0]["pvalue"])
    assert not result.iloc[0]["significant"]


def test_beta_group_significance_restricts_permutations_to_strata() -> None:
    tdata = _assay()
    # Every batch contains one biological group. A valid stratified null
    # therefore cannot exchange any group labels and must return p=1.
    tdata.obs["batch"] = ["batch-a"] * 3 + ["batch-b"] * 3 + ["batch-c"] * 3
    restricted = diversity.beta_group_significance(
        tdata,
        group_key="group",
        distance_key="euclidean",
        strata_key="batch",
        pairwise=False,
        permutations=19,
        seed=4,
    )
    assert restricted.iloc[0]["pvalue"] == 1.0
    assert restricted.iloc[0]["strata_key"] == "batch"
    assert tdata.provenance[-1].parameters["strata_key"] == "batch"


def test_beta_group_significance_rejects_missing_strata_values() -> None:
    tdata = _assay()
    tdata.obs.loc["s0", "batch"] = "batch-a"
    with pytest.raises(ValidationError, match="strata"):
        diversity.beta_group_significance(
            tdata, group_key="group", distance_key="euclidean", strata_key="batch", permutations=0
        )


def test_permanova_adjusts_numeric_covariate_and_formula_is_equivalent() -> None:
    tdata = _covariate_assay()
    unadjusted = diversity.permanova(
        tdata,
        group_key="group",
        distance_key="euclidean",
        permutations=49,
        seed=7,
        inplace=False,
    )
    adjusted = diversity.permanova(
        tdata,
        group_key="group",
        distance_key="euclidean",
        covariates=["age"],
        permutations=49,
        seed=7,
        inplace=False,
    )
    formula = diversity.permanova(
        tdata,
        group_key="group",
        distance_key="euclidean",
        formula="group ~ age",
        permutations=49,
        seed=7,
        inplace=False,
    )

    assert unadjusted["r_squared"] > 0.7
    assert adjusted["r_squared"] < 0.01
    assert adjusted["pvalue"] > 0.05
    assert adjusted["covariates"] == ["age"]
    assert adjusted["formula"] is None
    assert formula["formula"] == "group ~ age"
    assert formula["test_statistic"] == pytest.approx(adjusted["test_statistic"])
    assert formula["pvalue"] == adjusted["pvalue"]
    assert adjusted["df_group"] == 1
    assert adjusted["df_residual"] == 9


def test_permanova_tests_explicit_group_metadata_interaction() -> None:
    result = diversity.permanova(
        _interaction_assay(),
        group_key="group",
        distance_key="euclidean",
        interaction="time",
        permutations=19,
        seed=11,
        inplace=False,
    )

    assert result["interaction"] == "time"
    assert result["tested_term"] == "group:time"
    assert result["df_interaction"] == result["df_group"] == 1
    assert result["df_group_main"] == 1
    assert result["partial_r_squared"] > 0.9
    assert result["interaction_ss"] > 0
    assert result["interaction_main_ss"] > 0
    assert result["pvalue"] == pytest.approx(0.05)


def test_beta_group_significance_propagates_interaction_and_categorical_encoding() -> None:
    tdata = _interaction_assay()
    tdata.obs["batch"] = np.tile(["b1", "b2", "b3"], 4)
    result = diversity.beta_group_significance(
        tdata,
        group_key="group",
        distance_key="euclidean",
        method="permanova",
        interaction="batch",
        pairwise=False,
        permutations=3,
        seed=5,
    )

    assert result.iloc[0]["interaction"] == "batch"
    assert result.iloc[0]["formula"] is None
    assert result.iloc[0]["covariates"] == []


@pytest.mark.parametrize("interaction", ["missing", "group", "time"])
def test_permanova_rejects_invalid_interaction(interaction: str) -> None:
    tdata = _interaction_assay()
    if interaction == "time":
        tdata.obs["time"] = 1.0
    with pytest.raises(ValidationError, match="interaction"):
        diversity.permanova(
            tdata,
            group_key="group",
            distance_key="euclidean",
            interaction=interaction,
            permutations=0,
            inplace=False,
        )


def test_beta_group_significance_rejects_interaction_for_unadjusted_methods() -> None:
    with pytest.raises(ValidationError, match="interaction is only valid"):
        diversity.beta_group_significance(
            _interaction_assay(),
            group_key="group",
            distance_key="euclidean",
            method="anosim",
            interaction="time",
            permutations=0,
        )


def test_beta_group_significance_records_categorical_covariate_and_rejects_other_methods() -> None:
    tdata = _assay()
    tdata.obs["batch"] = ["b1", "b2", "b1", "b2", "b1", "b2", "b1", "b2", "b1"]
    result = diversity.beta_group_significance(
        tdata,
        group_key="group",
        distance_key="euclidean",
        method="permanova",
        covariates=["batch"],
        pairwise=False,
        permutations=9,
        seed=2,
    )
    assert result.iloc[0]["covariates"] == ["batch"]
    assert result.iloc[0]["formula"] is None
    assert tdata.provenance[-1].parameters["covariates"] == ["batch"]

    with pytest.raises(ValidationError, match="only valid with method='permanova'"):
        diversity.beta_group_significance(
            tdata,
            group_key="group",
            distance_key="euclidean",
            method="anosim",
            covariates=["batch"],
            permutations=0,
        )


@pytest.mark.parametrize(
    "formula",
    ["group ~ age * batch", "other ~ age", "group ~ 0 + age"],
)
def test_permanova_rejects_unsupported_formula_terms(formula: str) -> None:
    with pytest.raises(ValidationError, match="formula"):
        diversity.permanova(
            _covariate_assay(),
            group_key="group",
            distance_key="euclidean",
            formula=formula,
            permutations=0,
            inplace=False,
        )


def test_beta_group_significance_feeds_ordination_title() -> None:
    pytest.importorskip("matplotlib")
    tdata = _assay()
    ordination.pcoa(tdata, distance_key="euclidean", n_components=2)
    diversity.beta_group_significance(
        tdata, group_key="group", distance_key="euclidean", pairwise=False, permutations=2
    )
    axis = tv.pl.plot_ordination(tdata, color="group")
    assert "permanova p=" in axis.get_title()
    import matplotlib.pyplot as plt

    plt.close("all")


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"method": "other"}, "Unknown beta-group method"),
        ({"permdisp_test": "other"}, "permdisp_test"),
        ({"permutations": -1}, "non-negative integer"),
        ({"min_group_size": 1}, "min_group_size"),
        ({"alpha": 0.0}, "alpha must"),
    ],
)
def test_beta_group_significance_rejects_invalid_options(
    kwargs: dict[str, object], message: str
) -> None:
    with pytest.raises(ValidationError, match=message):
        diversity.beta_group_significance(
            _assay(), group_key="group", distance_key="euclidean", **kwargs
        )
