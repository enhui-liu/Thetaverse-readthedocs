"""Real optional zero-inflated Negative-Binomial differential-abundance tests."""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import MissingDependencyError, ThetaData, ValidationError
from thetaverse.differential import differential_abundance


def _zero_heavy_assay() -> ThetaData:
    # Fixed count observations with an all-positive housekeeping feature keep
    # every library size valid while f2/f3 retain structural-zero variation.
    values = np.asarray(
        [
            [60, 26, 50],
            [130, 13, 50],
            [135, 80, 50],
            [54, 0, 50],
            [0, 95, 50],
            [75, 43, 50],
            [3, 94, 50],
            [21, 0, 50],
            [0, 76, 50],
            [76, 75, 50],
            [66, 23, 50],
            [0, 47, 50],
            [75, 52, 50],
            [47, 87, 50],
            [0, 0, 50],
            [18, 52, 50],
            [0, 54, 50],
            [17, 48, 50],
            [50, 20, 50],
            [50, 20, 50],
            [0, 211, 50],
            [46, 27, 50],
            [142, 181, 50],
            [0, 45, 50],
            [74, 0, 50],
            [47, 67, 50],
            [15, 405, 50],
            [193, 293, 50],
            [75, 153, 50],
            [120, 110, 50],
            [0, 11, 50],
            [119, 71, 50],
            [88, 119, 50],
            [67, 70, 50],
            [238, 60, 50],
            [51, 124, 50],
            [6, 259, 50],
            [16, 147, 50],
            [215, 0, 50],
            [75, 76, 50],
        ],
        dtype=float,
    )
    return ThetaData(
        pd.DataFrame(values, columns=["f2", "f3", "stable"]),
        obs=pd.DataFrame({"group": ["A"] * 20 + ["B"] * 20}),
    )


def test_zinb_glm_returns_count_and_inflation_evidence() -> None:
    result = differential_abundance(
        _zero_heavy_assay(),
        group_key="group",
        method="zinb_glm",
        min_group_size=10,
        inplace=False,
    )

    expected = {
        "group_coefficient",
        "model_log2_fold_change",
        "incidence_rate_ratio",
        "inflation_coefficient",
        "inflation_statistic",
        "inflation_pvalue",
        "fit_status",
    }
    assert expected <= set(result.columns)
    assert "ok" in set(result["fit_status"])
    successful = result[result["fit_status"] == "ok"]
    assert np.isfinite(successful["group_coefficient"]).all()
    assert np.isfinite(successful["inflation_coefficient"]).all()


@pytest.mark.parametrize(
    ("mutation", "message"),
    [("fractional", "integer-like counts"), ("negative", "non-negative counts")],
)
def test_zinb_glm_rejects_non_count_input(mutation: str, message: str) -> None:
    data = _zero_heavy_assay()
    if mutation == "fractional":
        data.X.iloc[0, 0] += 0.5
    else:
        data.X.iloc[0, 0] = -1.0
    with pytest.raises(ValidationError, match=message):
        differential_abundance(data, group_key="group", method="zinb_glm", min_group_size=10)


def test_zinb_glm_rejects_fixed_dispersion_argument() -> None:
    with pytest.raises(ValidationError, match="only valid with method='nb_glm'"):
        differential_abundance(
            _zero_heavy_assay(),
            group_key="group",
            method="zinb_glm",
            dispersion=0.5,
            min_group_size=10,
        )


def test_zinb_glm_reports_missing_optional_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    module = importlib.import_module("thetaverse.differential._differential")

    def missing(module_name: str, *, purpose: str):
        raise MissingDependencyError("statsmodels", extra="longitudinal", purpose=purpose)

    monkeypatch.setattr(module, "require", missing)
    with pytest.raises(MissingDependencyError, match="statsmodels"):
        differential_abundance(
            _zero_heavy_assay(), group_key="group", method="zinb_glm", min_group_size=10
        )
