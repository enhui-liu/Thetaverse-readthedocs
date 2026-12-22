"""Scientific contracts for the explicit two-part hurdle DA screen."""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest
from scipy import sparse, stats

from thetaverse.core import MissingDependencyError, SparseThetaData, ThetaData, ValidationError
from thetaverse.differential import differential_abundance
from thetaverse.differential._differential import _fit_zero_truncated_nb_positive


def _hurdle_assay() -> ThetaData:
    n_per_group = 20
    group = np.asarray(["A"] * n_per_group + ["B"] * n_per_group)
    batch = np.asarray(["x", "y"] * n_per_group)

    presence_shift = np.asarray(
        [
            *[12, 15, 0, 10, 13, 0, 9, 16, 11, 0, 14, 8, 0, 12, 18, 0, 9, 13, 11, 0],
            *[0, 0, 9, 0, 11, 0, 0, 8, 0, 12, 0, 0, 10, 0, 0, 9, 0, 13, 0, 0],
        ],
        dtype=float,
    )
    positive_shift = np.asarray(
        [
            *[8, 10, 12, 0, 11, 9, 0, 13, 10, 12, 0, 8, 9, 11, 0, 10, 12, 9, 8, 0],
            *[38, 45, 51, 0, 42, 55, 0, 47, 50, 44, 0, 53, 41, 49, 0, 46, 52, 40, 48, 0],
        ],
        dtype=float,
    )
    all_positive = np.asarray([30 + (index % 4) for index in range(40)], dtype=float)
    all_zero = np.zeros(40, dtype=float)
    values = pd.DataFrame(
        {
            "presence_shift": presence_shift,
            "positive_shift": positive_shift,
            "all_positive": all_positive,
            "all_zero": all_zero,
        },
        index=[f"s{index}" for index in range(40)],
    )
    obs = pd.DataFrame({"group": group, "batch": batch}, index=values.index)
    return ThetaData(values, obs=obs)


def test_hurdle_glm_reports_and_combines_both_components() -> None:
    scipy_stats = pytest.importorskip("scipy.stats")
    pytest.importorskip("statsmodels.api")
    tdata = _hurdle_assay()

    result = differential_abundance(
        tdata,
        group_key="group",
        method="hurdle_glm",
        covariates=("batch",),
        dispersion=0.7,
        min_group_size=10,
        inplace=True,
    ).set_index("feature")

    expected = {
        "presence_coefficient",
        "presence_statistic",
        "presence_pvalue",
        "positive_coefficient",
        "positive_statistic",
        "positive_pvalue",
        "fit_status",
    }
    assert expected <= set(result.columns)
    for feature in ("presence_shift", "positive_shift"):
        row = result.loc[feature]
        assert row["fit_status"] == "ok"
        expected_statistic = -2.0 * (
            np.log(row["presence_pvalue"]) + np.log(row["positive_pvalue"])
        )
        assert row["statistic"] == pytest.approx(expected_statistic)
        assert row["pvalue"] == pytest.approx(scipy_stats.chi2.sf(expected_statistic, df=4))

    assert result.loc["all_positive", "fit_status"] == "presence_constant"
    assert np.isnan(result.loc["all_positive", "pvalue"])
    assert result.loc["all_zero", "fit_status"] == "all_zero"
    assert np.isnan(result.loc["all_zero", "pvalue"])

    record = tdata.provenance.to_list()[-1]
    assert record["parameters"]["method"] == "hurdle_glm"
    assert record["parameters"]["covariates"] == ["batch"]
    assert record["parameters"]["dispersion"] == pytest.approx(0.7)
    assert "model fit issue" in record["notes"]


def test_hurdle_ztnb_uses_formal_zero_truncated_positive_component() -> None:
    pytest.importorskip("scipy.optimize")
    pytest.importorskip("statsmodels.api")
    result = differential_abundance(
        _hurdle_assay(),
        group_key="group",
        method="hurdle_ztnb",
        dispersion=0.7,
        min_group_size=10,
        inplace=False,
    )
    successful = result[result["fit_status"] == "ok"]
    assert not successful.empty
    assert successful["positive_model"].eq("zero_truncated_negative_binomial").all()
    assert np.isfinite(successful["positive_coefficient"]).all()
    assert np.isfinite(successful["positive_pvalue"]).all()
    assert set(result.loc[result["feature"].isin(["all_zero", "all_positive"]), "fit_status"]) == {
        "all_zero",
        "presence_constant",
    }


def test_zero_truncated_nb_recovers_known_simulated_group_effect() -> None:
    rng = np.random.default_rng(4321)
    dispersion = 0.5
    size = 1.0 / dispersion
    observations: list[int] = []
    groups: list[int] = []
    for group, mean in ((0, 3.0), (1, 7.0)):
        detected: list[int] = []
        while len(detected) < 500:
            draws = stats.nbinom.rvs(
                size,
                size / (size + mean),
                size=800,
                random_state=rng,
            )
            detected.extend(draws[draws > 0].tolist())
        observations.extend(detected[:500])
        groups.extend([group] * 500)

    design = np.column_stack([np.ones(1000), groups])
    coefficient, statistic, pvalue, status = _fit_zero_truncated_nb_positive(
        np.asarray(observations, dtype=float),
        design,
        np.zeros(1000, dtype=float),
        dispersion,
        stats,
    )
    assert status == "ok"
    assert coefficient == pytest.approx(np.log(7.0 / 3.0), abs=0.12)
    assert statistic > 10.0
    assert pvalue < 1e-20


@pytest.mark.parametrize(
    ("mutation", "message"),
    [("fractional", "integer-like counts"), ("negative", "non-negative counts")],
)
def test_hurdle_glm_rejects_non_count_input(mutation: str, message: str) -> None:
    data = _hurdle_assay()
    if mutation == "fractional":
        data.X.iloc[0, 0] += 0.5
    else:
        data.X.iloc[0, 0] = -1.0
    with pytest.raises(ValidationError, match=message):
        differential_abundance(data, group_key="group", method="hurdle_glm")


@pytest.mark.parametrize("dispersion", [0.0, -0.5, float("inf"), True])
def test_hurdle_glm_rejects_invalid_dispersion(dispersion: object) -> None:
    with pytest.raises(ValidationError, match="positive finite"):
        differential_abundance(
            _hurdle_assay(),
            group_key="group",
            method="hurdle_glm",
            dispersion=dispersion,  # type: ignore[arg-type]
        )


def test_hurdle_glm_reports_missing_optional_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    module = importlib.import_module("thetaverse.differential._differential")

    def missing(module_name: str, *, purpose: str):
        raise MissingDependencyError("statsmodels", extra="longitudinal", purpose=purpose)

    monkeypatch.setattr(module, "require", missing)
    with pytest.raises(MissingDependencyError, match="statsmodels"):
        differential_abundance(_hurdle_assay(), group_key="group", method="hurdle_glm")


def test_hurdle_glm_preserves_sparse_column_execution() -> None:
    pytest.importorskip("statsmodels.api")
    dense = _hurdle_assay()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy()),
        obs=dense.obs.copy(),
        obs_names=list(dense.obs.index),
        var_names=list(dense.var_names),
    )
    result = differential_abundance(
        sparse_data,
        group_key="group",
        method="hurdle_glm",
        min_group_size=10,
        inplace=False,
    )
    assert set(result["fit_status"]) >= {"ok", "presence_constant", "all_zero"}
