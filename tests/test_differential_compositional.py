"""Scientific checks for the explicit CLR-Welch DA method."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import MissingDependencyError, ThetaData, ValidationError
from thetaverse.differential import differential_abundance


def _compositional_assay() -> ThetaData:
    values = pd.DataFrame(
        [[9.0, 1.0, 4.0], [11.0, 1.0, 5.0], [1.0, 9.0, 4.0], [1.0, 11.0, 5.0]],
        index=["a1", "a2", "b1", "b2"],
        columns=["shifted", "opposite", "stable"],
    )
    obs = pd.DataFrame({"group": ["A", "A", "B", "B"]}, index=values.index)
    return ThetaData(values, obs=obs)


def test_clr_welch_is_compositional_and_matches_closed_form_clr() -> None:
    tdata = _compositional_assay()
    result = differential_abundance(
        tdata,
        group_key="group",
        group_a="A",
        group_b="B",
        method="clr_welch",
        pseudocount=1.0,
        min_group_size=2,
        inplace=False,
    ).set_index("feature")

    # Independent definition: log each shifted abundance, then subtract the
    # row-wise log geometric mean before comparing group means.
    logged = np.log(tdata.X.to_numpy(dtype=float) + 1.0)
    clr = logged - logged.mean(axis=1, keepdims=True)
    expected = clr[:2].mean(axis=0) - clr[2:].mean(axis=0)
    assert result.loc["shifted", "clr_mean_difference"] == pytest.approx(expected[0])
    assert result.loc["opposite", "clr_mean_difference"] == pytest.approx(expected[1])
    assert result.loc["shifted", "log2_fold_change"] != result.loc["shifted", "log2_fold_change"]
    assert result.loc["shifted", "prevalence_A"] == 1.0
    assert result.loc["shifted", "prevalence_B"] == 1.0
    assert result.loc["shifted", "cohens_d"] > 0


def test_clr_welch_auto_pseudocount_handles_zeros_and_records_provenance() -> None:
    tdata = _compositional_assay()
    tdata.X.loc["a1", "stable"] = 0.0
    result = differential_abundance(
        tdata,
        group_key="group",
        method="clr_welch",
        min_group_size=2,
        inplace=True,
    )

    assert np.isfinite(result["statistic"].dropna()).all()
    record = tdata.provenance.to_list()[-1]
    assert record["operation"] == "tl.differential_abundance"
    assert record["parameters"]["method"] == "clr_welch"
    assert record["parameters"]["pseudocount"] > 0


@pytest.mark.parametrize(
    "kwargs",
    [
        {"method": "clr_welch", "pseudocount": -1.0},
        {"method": "clr_welch", "pseudocount": float("inf")},
        {"method": "wilcoxon", "pseudocount": 1.0},
    ],
)
def test_clr_welch_rejects_invalid_pseudocount_contract(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValidationError, match="pseudocount"):
        differential_abundance(_compositional_assay(), group_key="group", **kwargs)


def test_clr_welch_rejects_negative_input() -> None:
    tdata = _compositional_assay()
    tdata.X.loc["a1", "stable"] = -1.0
    with pytest.raises(ValidationError, match="non-negative"):
        differential_abundance(tdata, group_key="group", method="clr_welch")


def _model_assay() -> ThetaData:
    values = pd.DataFrame(
        [
            [12.0, 5.0, 3.0],
            [10.0, 6.0, 4.0],
            [11.0, 4.0, 5.0],
            [13.0, 5.0, 4.0],
            [20.0, 5.0, 3.0],
            [18.0, 7.0, 4.0],
            [22.0, 6.0, 5.0],
            [19.0, 8.0, 4.0],
        ],
        index=[f"s{i}" for i in range(8)],
        columns=["f1", "f2", "f3"],
    )
    obs = pd.DataFrame(
        {
            "group": ["A"] * 4 + ["B"] * 4,
            "age": [1.0, 2.0, 3.0, 4.0] * 2,
            "batch": ["x", "y", "x", "y"] * 2,
        },
        index=values.index,
    )
    return ThetaData(values, obs=obs)


def test_clr_ols_matches_independent_adjusted_design() -> None:
    from scipy import stats

    tdata = _model_assay()
    result = differential_abundance(
        tdata,
        group_key="group",
        group_a="A",
        group_b="B",
        method="clr_ols",
        pseudocount=1.0,
        covariates=["age"],
        min_group_size=3,
        inplace=False,
    ).set_index("feature")

    logged = np.log(tdata.X.to_numpy(dtype=float) + 1.0)
    clr = logged - logged.mean(axis=1, keepdims=True)
    design = np.column_stack(
        [np.ones(8), (tdata.obs["group"].to_numpy() == "B").astype(float), tdata.obs["age"]]
    )
    inverse = np.linalg.inv(design.T @ design)
    for index, feature in enumerate(tdata.var_names):
        coefficients, _, _, _ = np.linalg.lstsq(design, clr[:, index], rcond=None)
        residuals = clr[:, index] - design @ coefficients
        dof = design.shape[0] - design.shape[1]
        variance = float(np.dot(residuals, residuals) / dof)
        standard_error = float(np.sqrt(variance * inverse[1, 1]))
        statistic = float(coefficients[1] / standard_error)
        pvalue = float(2 * stats.t.sf(abs(statistic), dof))
        assert result.loc[feature, "clr_group_coefficient"] == pytest.approx(coefficients[1])
        assert result.loc[feature, "statistic"] == pytest.approx(statistic)
        assert result.loc[feature, "pvalue"] == pytest.approx(pvalue)

    record = tdata.provenance.to_list()[-1] if tdata.provenance else None
    assert record is None  # inplace=False must not mutate the source or its audit log


def test_clr_ols_supports_categorical_covariates_and_records_parameters() -> None:
    tdata = _model_assay()
    differential_abundance(
        tdata,
        group_key="group",
        method="clr_ols",
        covariates=("batch",),
        min_group_size=3,
        inplace=True,
    )

    assert "clr_group_coefficient" in tdata.uns["differential_abundance"]
    record = tdata.provenance.to_list()[-1]
    assert record["parameters"]["method"] == "clr_ols"
    assert record["parameters"]["covariates"] == ["batch"]


@pytest.mark.parametrize(
    "covariates, message",
    [
        (("missing",), "No covariate column"),
        (("group_copy",), "rank deficient"),
        (("age", "age"), "duplicate"),
    ],
)
def test_clr_ols_rejects_invalid_design(covariates: tuple[str, ...], message: str) -> None:
    tdata = _model_assay()
    tdata.obs["group_copy"] = tdata.obs["group"]
    with pytest.raises(ValidationError, match=message):
        differential_abundance(
            tdata,
            group_key="group",
            method="clr_ols",
            covariates=covariates,
            min_group_size=3,
        )


def test_covariates_are_not_silently_ignored_by_other_methods() -> None:
    with pytest.raises(ValidationError, match="only valid with method='clr_ols'"):
        differential_abundance(
            _model_assay(), group_key="group", method="clr_welch", covariates=("age",)
        )


def test_nb_glm_is_count_aware_and_records_fit_status() -> None:
    tdata = _model_assay()
    result = differential_abundance(
        tdata,
        group_key="group",
        method="nb_glm",
        covariates=("age",),
        dispersion=0.7,
        min_group_size=3,
        inplace=True,
    )

    assert result["fit_status"].eq("ok").all()
    assert np.isfinite(result["group_coefficient"]).all()
    assert np.isfinite(result["incidence_rate_ratio"]).all()
    assert tdata.provenance.to_list()[-1]["parameters"]["dispersion"] == pytest.approx(0.7)


@pytest.mark.parametrize(
    "mutation, message",
    [
        ("fractional", "integer-like counts"),
        ("negative", "non-negative counts"),
    ],
)
def test_nb_glm_rejects_non_count_input(mutation: str, message: str) -> None:
    tdata = _model_assay()
    if mutation == "fractional":
        tdata.X.iloc[0, 0] += 0.5
    else:
        tdata.X.iloc[0, 0] = -1.0
    with pytest.raises(ValidationError, match=message):
        differential_abundance(tdata, group_key="group", method="nb_glm", min_group_size=3)


def test_nb_glm_rejects_invalid_dispersion_contract() -> None:
    with pytest.raises(ValidationError, match="dispersion"):
        differential_abundance(
            _model_assay(), group_key="group", method="nb_glm", dispersion=float("inf")
        )
    with pytest.raises(ValidationError, match="only valid with method='nb_glm'"):
        differential_abundance(_model_assay(), group_key="group", method="clr_ols", dispersion=0.5)


def test_nb_glm_reports_missing_optional_backend(monkeypatch) -> None:
    import importlib

    module = importlib.import_module("thetaverse.differential._differential")

    def missing(module_name: str, *, purpose: str):
        raise MissingDependencyError("statsmodels", extra="longitudinal", purpose=purpose)

    monkeypatch.setattr(module, "require", missing)
    with pytest.raises(MissingDependencyError, match="statsmodels"):
        differential_abundance(_model_assay(), group_key="group", method="nb_glm")
