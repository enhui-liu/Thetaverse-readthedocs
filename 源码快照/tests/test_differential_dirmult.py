"""Dirichlet-multinomial and structural-zero composition tests."""

from __future__ import annotations

import importlib

import pandas as pd
import pytest

from thetaverse.core import ThetaData, ValidationError
from thetaverse.differential import dirmult_ttest, structural_zeros


def _table() -> tuple[pd.DataFrame, pd.DataFrame]:
    table = pd.DataFrame(
        [
            [10, 0, 3],
            [12, 0, 4],
            [2, 7, 2],
            [1, 8, 1],
            [4, 3, 2],
            [5, 4, 3],
        ],
        index=[f"s{i}" for i in range(6)],
        columns=["a", "b", "c"],
    )
    metadata = pd.DataFrame({"group": ["A", "A", "B", "B", "C", "C"]}, index=table.index)
    return table, metadata


def test_structural_zeros_matches_official_backend() -> None:
    backend = pytest.importorskip("skbio.stats.composition")
    if not callable(getattr(backend, "struc_zero", None)):
        pytest.skip("installed scikit-bio is older than 0.7.1")
    table, metadata = _table()
    tdata = ThetaData(table, obs=metadata)
    observed = structural_zeros(tdata, group_key="group")
    expected = backend.struc_zero(table, metadata, "group")
    expected.index = expected.index.astype(str)
    expected.columns = expected.columns.astype(str)
    pd.testing.assert_frame_equal(observed, expected)
    assert bool(observed.loc["b", "A"])
    assert tdata.provenance[-1].operation == "tl.structural_zeros"


def test_dirmult_ttest_matches_official_backend_and_stores_attrs() -> None:
    backend = pytest.importorskip("skbio.stats.composition")
    if not callable(getattr(backend, "dirmult_ttest", None)):
        pytest.skip("installed scikit-bio is older than 0.7.1")
    table, metadata = _table()
    tdata = ThetaData(table, obs=metadata)
    observed = dirmult_ttest(
        tdata,
        group_key="group",
        treatment="A",
        reference="B",
        draws=8,
        seed=1,
    )
    expected = backend.dirmult_ttest(
        table,
        metadata["group"],
        treatment="A",
        reference="B",
        pseudocount=0.5,
        draws=8,
        p_adjust="holm",
        seed=1,
    )
    expected = expected.reset_index(names="feature").rename(
        columns={
            "T-statistic": "statistic",
            "Log2(FC)": "log2_fold_change",
            "CI(2.5)": "ci_low",
            "CI(97.5)": "ci_high",
        }
    )
    pd.testing.assert_frame_equal(
        observed.set_index("feature").loc[
            :, ["statistic", "log2_fold_change", "ci_low", "ci_high", "pvalue", "qvalue", "Signif"]
        ],
        expected.set_index("feature").loc[
            :, ["statistic", "log2_fold_change", "ci_low", "ci_high", "pvalue", "qvalue", "Signif"]
        ],
        check_exact=False,
        rtol=1e-12,
        atol=1e-12,
    )
    assert tdata.uns["dirmult_ttest"].equals(observed)
    assert observed.attrs["treatment"] == "A"
    assert observed.attrs["reference"] == "B"
    assert observed.attrs["draws"] == 8
    assert tdata.provenance[-1].operation == "tl.dirmult_ttest"


def test_composition_diagnostics_validate_zero_depth_and_draws() -> None:
    table, metadata = _table()
    zero_depth = table.copy()
    zero_depth.iloc[0, :] = 0
    with pytest.raises(ValidationError, match="positive depth"):
        structural_zeros(ThetaData(zero_depth, obs=metadata), group_key="group")
    with pytest.raises(ValidationError, match="draws"):
        dirmult_ttest(ThetaData(table, obs=metadata), group_key="group", draws=1)


def test_dirmult_reports_missing_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    module = importlib.import_module("thetaverse.differential._dirmult")
    table, metadata = _table()
    monkeypatch.setattr(
        module, "_backend", lambda name: (_ for _ in ()).throw(ValidationError("missing backend"))
    )
    with pytest.raises(ValidationError, match="missing backend"):
        module.dirmult_ttest(ThetaData(table, obs=metadata), group_key="group", draws=2)
