"""Dirichlet-multinomial mixed-effects parity and validation tests."""

from __future__ import annotations

import importlib

import pandas as pd
import pytest

from thetaverse.core import ThetaData, ValidationError
from thetaverse.longitudinal import dirmult_lme


def _table() -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[list[float]] = []
    metadata: list[tuple[int, int, int]] = []
    for patient in range(1, 5):
        for timepoint in (1, 2, 3):
            rows.append(
                [
                    1.0 + 0.1 * (timepoint % 2),
                    6.0 + patient + timepoint,
                    3.0 + patient,
                ]
            )
            metadata.append((patient, 1 if patient < 3 else 2, timepoint))
    index = [f"s{i}" for i in range(12)]
    table = pd.DataFrame(rows, index=index, columns=["Y1", "Y2", "Y3"])
    meta = pd.DataFrame(metadata, index=index, columns=["patient", "treatment", "time"])
    return table, meta


def test_dirmult_lme_matches_official_backend() -> None:
    backend = pytest.importorskip("skbio.stats.composition")
    if not callable(getattr(backend, "dirmult_lme", None)):
        pytest.skip("installed scikit-bio is older than 0.7.0")
    table, metadata = _table()
    tdata = ThetaData(table, obs=metadata)
    observed = dirmult_lme(
        tdata,
        formula="time + treatment",
        group_key="patient",
        draws=2,
        seed=1,
    )
    expected = backend.dirmult_lme(
        table,
        metadata,
        formula="time + treatment",
        grouping="patient",
        pseudocount=0.5,
        draws=2,
        p_adjust="holm",
        seed=1,
    )
    expected = expected.rename(
        columns={
            "FeatureID": "feature",
            "Covariate": "covariate",
            "Reps": "draws_supported",
            "Log2(FC)": "log2_fold_change",
            "CI(2.5)": "ci_low",
            "CI(97.5)": "ci_high",
        }
    )
    expected["Signif"] = expected["Signif"].fillna(False).astype(bool)
    columns = [
        "feature",
        "covariate",
        "draws_supported",
        "log2_fold_change",
        "ci_low",
        "ci_high",
        "pvalue",
        "qvalue",
        "Signif",
    ]
    pd.testing.assert_frame_equal(
        observed.loc[:, columns],
        expected.loc[:, columns],
        check_exact=False,
        rtol=1e-12,
        atol=1e-12,
    )
    assert tdata.uns["dirmult_lme"].equals(observed)
    assert observed.attrs["formula"] == "time + treatment"
    assert observed.attrs["group_key"] == "patient"
    assert observed.attrs["draws"] == 2
    assert tdata.provenance[-1].operation == "tl.dirmult_lme"


def test_dirmult_lme_validates_mixed_effect_grouping() -> None:
    table, metadata = _table()
    bad = metadata.assign(patient=1)
    with pytest.raises(ValidationError, match="at least two random-effects"):
        dirmult_lme(
            ThetaData(table, obs=bad),
            formula="time + treatment",
            group_key="patient",
            draws=2,
        )


def test_dirmult_lme_reports_missing_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    module = importlib.import_module("thetaverse.longitudinal._dirmult_lme")
    table, metadata = _table()
    monkeypatch.setattr(
        module,
        "_backend",
        lambda name: (_ for _ in ()).throw(ValidationError("missing backend")),
    )
    with pytest.raises(ValidationError, match="missing backend"):
        module.dirmult_lme(
            ThetaData(table, obs=metadata),
            formula="time + treatment",
            group_key="patient",
            draws=2,
        )
