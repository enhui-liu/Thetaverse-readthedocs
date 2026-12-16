"""Tests for the PERMDISP dispersion companion to PERMANOVA."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import pdist, squareform

import thetaverse as tv
from thetaverse.core import ThetaData, ValidationError
from thetaverse.diversity import permdisp


def _dispersion_assay() -> ThetaData:
    # A one-dimensional configuration with deliberately unequal within-group
    # spread.  The feature matrix itself is only a carrier for the distance
    # result, as is normal for distance-based tests.
    positions = np.array([0.0, 1.0, 2.0, 3.0, 10.0, 20.0, 30.0, 40.0])
    samples = [f"s{i}" for i in range(len(positions))]
    tdata = ThetaData(
        pd.DataFrame({"feature": np.ones(len(positions))}, index=samples),
        obs=pd.DataFrame({"group": ["A"] * 4 + ["B"] * 4}, index=samples),
    )
    tdata.obsp["euclidean"] = pd.DataFrame(
        squareform(pdist(positions[:, None], metric="euclidean")),
        index=samples,
        columns=samples,
    )
    return tdata


def test_permdisp_detects_unequal_group_spread() -> None:
    result = permdisp(
        _dispersion_assay(), group_key="group", distance_key="euclidean", permutations=199, seed=0
    )

    assert result["method"] == "PERMDISP"
    assert result["test"] == "centroid"
    # Closed form for the one-dimensional configuration: SS_between=162,
    # SS_within=101, hence F=162/(101/6).
    assert result["test_statistic"] == pytest.approx(162.0 / (101.0 / 6.0))
    # With only eight samples the exact permutation floor is coarse; the
    # observed F still sits in the lower tail of the null distribution.
    assert result["pvalue"] <= 0.25
    assert result["dispersion_A"] < result["dispersion_B"]
    assert result["n_positive_axes"] == 1


def test_permdisp_is_deterministic_and_supports_spatial_median() -> None:
    first = permdisp(
        _dispersion_assay(),
        group_key="group",
        distance_key="euclidean",
        test="median",
        permutations=49,
        seed=42,
    )
    second = permdisp(
        _dispersion_assay(),
        group_key="group",
        distance_key="euclidean",
        test="median",
        permutations=49,
        seed=42,
    )

    assert first["test"] == "median"
    assert first["pvalue"] == second["pvalue"]
    assert first["test_statistic"] == pytest.approx(second["test_statistic"])


def test_permdisp_zero_permutations_reports_observed_statistic_only() -> None:
    result = permdisp(
        _dispersion_assay(), group_key="group", distance_key="euclidean", permutations=0
    )
    assert np.isfinite(result["test_statistic"])
    assert np.isnan(result["pvalue"])
    assert result["permutations"] == 0


def test_permdisp_stores_result_and_getter_reads_it() -> None:
    tdata = _dispersion_assay()
    result = permdisp(tdata, group_key="group", distance_key="euclidean", permutations=9, seed=1)
    assert tv.get_permdisp(tdata) is result
    assert "tl.permdisp" in [record.operation for record in tdata.provenance]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"test": "bogus"}, "centroid.*median"),
        ({"permutations": -1}, "non-negative integer"),
        ({"permutations": 1.5}, "non-negative integer"),
    ],
)
def test_permdisp_rejects_invalid_parameters(kwargs: dict[str, object], message: str) -> None:
    with pytest.raises(ValidationError, match=message):
        permdisp(_dispersion_assay(), group_key="group", distance_key="euclidean", **kwargs)


def test_permdisp_rejects_invalid_distance_matrix() -> None:
    tdata = _dispersion_assay()
    bad = tdata.obsp["euclidean"].copy()
    bad.iloc[0, 1] += 1.0
    tdata.obsp["bad"] = bad
    with pytest.raises(ValidationError, match="symmetric"):
        permdisp(tdata, group_key="group", distance_key="bad", permutations=0)


@pytest.mark.parametrize("method", ["permanova", "anosim"])
def test_distance_group_tests_reject_invalid_distance_matrix(method: str) -> None:
    """Every low-level distance test enforces the same labelled matrix contract."""
    tdata = _dispersion_assay()
    bad = tdata.obsp["euclidean"].copy()
    bad.iloc[0, 1] += 1.0
    tdata.obsp["bad"] = bad
    function = getattr(tv.diversity, method)
    with pytest.raises(ValidationError, match="symmetric"):
        function(tdata, group_key="group", distance_key="bad", permutations=0)


def test_permdisp_missing_distance_points_to_beta_diversity() -> None:
    tdata = _dispersion_assay()
    del tdata.obsp["euclidean"]
    with pytest.raises(KeyError, match="beta_diversity"):
        permdisp(tdata, group_key="group", distance_key="euclidean")
