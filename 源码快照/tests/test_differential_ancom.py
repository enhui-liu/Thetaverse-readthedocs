"""ANCOM compositional differential-abundance tests."""

from __future__ import annotations

import pandas as pd
import pytest

from thetaverse.core import ThetaData, ValidationError
from thetaverse.differential import ancom


def _reference_table() -> tuple[pd.DataFrame, pd.Series]:
    table = pd.DataFrame(
        [
            [12, 11, 10, 10, 10, 10, 10],
            [9, 11, 12, 10, 10, 10, 10],
            [1, 11, 10, 11, 10, 5, 9],
            [22, 21, 9, 10, 10, 10, 10],
            [20, 22, 10, 10, 13, 10, 10],
            [23, 21, 14, 10, 10, 10, 10],
        ],
        index=["s1", "s2", "s3", "s4", "s5", "s6"],
        columns=["b1", "b2", "b3", "b4", "b5", "b6", "b7"],
    )
    grouping = pd.Series(
        ["treatment", "treatment", "treatment", "placebo", "placebo", "placebo"],
        index=table.index,
        name="group",
    )
    return table, grouping


def test_ancom_matches_scikit_bio_w_statistics_and_significance() -> None:
    skbio = pytest.importorskip("skbio.stats.composition")
    table, grouping = _reference_table()
    tdata = ThetaData(table, obs=grouping.to_frame())

    result = ancom(tdata, group_key="group", inplace=False)
    expected, _ = skbio.ancom(table, grouping)

    observed_w = result.set_index("feature")["W"].to_dict()
    expected_w = expected["W"].astype(int).to_dict()
    assert observed_w == expected_w
    observed_signif = result.set_index("feature")["Signif"].to_dict()
    expected_signif = expected["Signif"].astype(bool).to_dict()
    assert observed_signif == expected_signif


def test_ancom_stores_pairwise_evidence_percentiles_and_provenance() -> None:
    table, grouping = _reference_table()
    tdata = ThetaData(table, obs=grouping.to_frame())
    result = ancom(tdata, group_key="group")

    assert list(result.columns) == [
        "feature",
        "W",
        "w_fraction",
        "min_pairwise_qvalue",
        "Signif",
        "significant",
    ]
    assert tdata.uns["ancom_pairwise_pvalues"].shape == (7, 7)
    assert tdata.uns["ancom_pairwise_qvalues"].shape == (7, 7)
    percentiles = tdata.uns["ancom_percentiles"]
    assert percentiles.columns.names == ["Percentile", "Group"]
    assert result.attrs["p_adjust"] == "holm"
    assert tdata.provenance[-1].operation == "tl.ancom"


def test_ancom_zero_handling_is_explicit_and_deterministic() -> None:
    table, grouping = _reference_table()
    table.iloc[0, 0] = 0
    tdata = ThetaData(table, obs=grouping.to_frame())

    result = ancom(tdata, group_key="group", pseudocount="auto", inplace=False)
    assert result.attrs["pseudocount"] == 0.5
    with pytest.raises(ValidationError, match="positive finite"):
        ancom(tdata, group_key="group", pseudocount=0.0, inplace=False)


@pytest.mark.parametrize("kwargs", [{"alpha": 0.0}, {"tau": 1.0}, {"theta": -0.1}])
def test_ancom_rejects_invalid_cutoff_parameters(kwargs: dict[str, float]) -> None:
    table, grouping = _reference_table()
    with pytest.raises(ValidationError, match="finite number"):
        ancom(ThetaData(table, obs=grouping.to_frame()), group_key="group", **kwargs)
