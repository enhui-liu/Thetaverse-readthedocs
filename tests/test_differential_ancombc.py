"""ANCOM-BC optional-backend contract tests."""

from __future__ import annotations

import pandas as pd
import pytest

from thetaverse.core import ThetaData, ValidationError
from thetaverse.differential import ancombc


def _table() -> tuple[pd.DataFrame, pd.DataFrame]:
    table = pd.DataFrame(
        [
            [1, 2, 3],
            [2, 2, 3],
            [10, 2, 1],
            [11, 1, 1],
            [5, 2, 4],
            [6, 3, 4],
        ],
        index=[f"s{i}" for i in range(6)],
        columns=["a", "b", "c"],
    )
    metadata = pd.DataFrame(
        {"group": ["A", "A", "B", "B", "C", "C"], "age": [1, 2, 3, 4, 5, 6]},
        index=table.index,
    )
    return table, metadata


def test_ancombc_matches_official_backend_and_retains_global_evidence() -> None:
    backend = pytest.importorskip("skbio.stats.composition")
    if not callable(getattr(backend, "ancombc", None)):
        pytest.skip("installed scikit-bio is older than 0.7.1")
    table, metadata = _table()
    tdata = ThetaData(table, obs=metadata)
    observed = ancombc(
        tdata,
        formula="group + age",
        grouping="group",
        max_iter=10,
        inplace=True,
    )
    raw = backend.ancombc(
        table,
        metadata,
        "group + age",
        grouping="group",
        max_iter=10,
    )
    if isinstance(raw, tuple):
        expected, expected_global = raw
    else:
        # scikit-bio >= 0.7.4 returns an ANCOMBCResult container.
        expected, expected_global = raw.result, raw.global_test()
    expected_main = expected.reset_index().rename(
        columns={
            "FeatureID": "feature",
            "Covariate": "covariate",
            "Log2(FC)": "log2_fold_change",
            "Log(FC)": "log2_fold_change",
            "SE": "standard_error",
        }
    )
    expected_main["feature"] = expected_main["feature"].astype(str)
    expected_main["covariate"] = expected_main["covariate"].astype(str)
    expected_main = expected_main.set_index(["feature", "covariate"]).sort_index()
    actual_main = observed.set_index(["feature", "covariate"]).sort_index()
    pd.testing.assert_frame_equal(
        actual_main.loc[
            :, ["log2_fold_change", "standard_error", "W", "pvalue", "qvalue", "Signif"]
        ],
        expected_main.loc[
            :, ["log2_fold_change", "standard_error", "W", "pvalue", "qvalue", "Signif"]
        ],
        check_exact=False,
        rtol=1e-12,
        atol=1e-12,
    )
    assert tdata.uns["ancombc_global"].shape[0] == expected_global.shape[0]
    assert {"feature", "W", "pvalue", "qvalue", "significant"} <= set(
        tdata.uns["ancombc_global"].columns
    )
    assert observed.attrs["backend"] == "scikit-bio"
    assert observed.attrs["formula"] == "group + age"
    assert tdata.provenance[-1].operation == "tl.ancombc"


def test_ancombc_zero_handling_and_formula_validation() -> None:
    pytest.importorskip("skbio.stats.composition")
    table, metadata = _table()
    table.iloc[0, 0] = 0
    result = ancombc(ThetaData(table, obs=metadata), formula="group", max_iter=10, inplace=False)
    assert result.attrs["pseudocount"] == 0.5
    with pytest.raises(ValidationError, match="positive finite"):
        ancombc(ThetaData(table, obs=metadata), formula="group", pseudocount=0, inplace=False)
    two_group = metadata.copy()
    two_group["group"] = ["A", "A", "B", "B", "A", "A"]
    with pytest.raises(ValidationError, match="global grouping requires"):
        ancombc(ThetaData(table, obs=two_group), formula="group", grouping="group", inplace=False)
    with pytest.raises(ValidationError, match="failed for formula"):
        ancombc(
            ThetaData(table, obs=metadata), formula="missing_column", max_iter=10, inplace=False
        )


def test_ancombc_reports_missing_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    import importlib

    module = importlib.import_module("thetaverse.differential._ancombc")
    table, metadata = _table()

    class Backend:
        pass

    monkeypatch.setattr(module, "require", lambda *args, **kwargs: Backend())
    with pytest.raises(ValidationError, match="does not expose ancombc"):
        module.ancombc(ThetaData(table, obs=metadata), formula="group", inplace=False)
