"""Generalized random-intercept longitudinal model contracts."""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import MissingDependencyError, ThetaData, ValidationError


def _data() -> ThetaData:
    samples = [f"s{i}" for i in range(24)]
    obs = pd.DataFrame(
        {
            "subject": np.repeat([f"p{i}" for i in range(8)], 3),
            "time": np.tile([0.0, 1.0, 2.0], 8),
            "binary": [
                0,
                0,
                1,
                0,
                1,
                1,
                0,
                0,
                1,
                0,
                1,
                1,
                0,
                0,
                1,
                1,
                1,
                1,
                0,
                1,
                1,
                0,
                1,
                1,
            ],
            "counts": [1, 2, 3, 2, 1, 4, 0, 1, 2, 1, 3, 4, 0, 2, 1, 2, 3, 5, 1, 1, 2, 0, 3, 6],
            "arm": ["control", "control", "control", "treated", "treated", "treated"] * 4,
        },
        index=samples,
    )
    X = pd.DataFrame(1.0, index=samples, columns=["f1", "f2"])
    return ThetaData(X, obs=obs)


def test_binomial_generalized_mixed_effects_retains_model_evidence() -> None:
    pytest.importorskip("statsmodels.genmod.bayes_mixed_glm")
    data = _data()
    result = tv.longitudinal.generalized_mixed_effects(
        data,
        subject="subject",
        time="time",
        metric="binary",
        covariates=("arm",),
        categorical=("arm",),
        family="binomial",
        max_iter=100,
    )
    assert result.coefficients.index.tolist() == ["Intercept", "arm[T.treated]", "time"]
    assert {"estimate", "std_error", "p_value", "q_value", "ci_lower", "ci_upper"} <= set(
        result.coefficients.columns
    )
    assert result.variance_components.index.tolist() == [
        "subject_log_sd",
        "subject_sd",
        "subject_variance",
    ]
    assert result.observations.shape == (24, 10)
    assert (
        np.isfinite(
            result.observations[["observed", "population_fitted", "conditional_fitted", "residual"]]
        )
        .all()
        .all()
    )
    assert result.diagnostics["family"] == "binomial"
    assert result.diagnostics["converged"] is True
    assert result.diagnostics["formula"] == "binary ~ time + arm"
    assert result.diagnostics["fit_kwargs"] == {}
    assert result.diagnostics["formula_interface"] == "trusted-structured-v1"
    assert data.uns["generalized_mixed_effects"]["diagnostics"]["family"] == "binomial"
    assert data.provenance[-1].operation == "tl.generalized_mixed_effects"


def test_poisson_generalized_mixed_effects_and_response_contract() -> None:
    pytest.importorskip("statsmodels.genmod.bayes_mixed_glm")
    data = _data()
    result = tv.longitudinal.generalized_mixed_effects(
        data,
        subject="subject",
        time="time",
        metric="counts",
        family="poisson",
        inference="vb",
        max_iter=100,
    )
    assert result.diagnostics["family"] == "poisson"
    assert result.diagnostics["inference"] == "vb"
    assert np.isfinite(result.coefficients.to_numpy(dtype=float)).all()

    data.obs["counts"] = data.obs["counts"].astype(float)
    data.obs.loc["s0", "counts"] = 0.5
    with pytest.raises(ValidationError, match="integer-like counts"):
        tv.longitudinal.generalized_mixed_effects(
            data,
            subject="subject",
            time="time",
            metric="counts",
            family="poisson",
            inplace=False,
        )
    with pytest.raises(ValidationError, match="0/1"):
        tv.longitudinal.generalized_mixed_effects(
            _data(),
            subject="subject",
            time="time",
            metric="counts",
            family="binomial",
            inplace=False,
        )


def test_generalized_mixed_effects_rejects_invalid_controls() -> None:
    with pytest.raises(ValidationError, match="family"):
        tv.longitudinal.generalized_mixed_effects(
            _data(),
            subject="subject",
            time="time",
            metric="binary",
            family="negative_binomial",  # type: ignore[arg-type]
            inplace=False,
        )
    with pytest.raises(ValidationError, match="positive integer"):
        tv.longitudinal.generalized_mixed_effects(
            _data(),
            subject="subject",
            time="time",
            metric="binary",
            max_iter=0,
            inplace=False,
        )


def test_generalized_mixed_effects_missing_backend_is_explicit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = importlib.import_module("thetaverse.longitudinal._generalized_mixed")

    def unavailable(name: str, purpose: str | None = None):
        raise MissingDependencyError("statsmodels", extra="longitudinal", purpose=purpose)

    monkeypatch.setattr(module, "require", unavailable)
    with pytest.raises(MissingDependencyError, match=r"thetaverse\[longitudinal\]"):
        module.generalized_mixed_effects(
            _data(),
            subject="subject",
            time="time",
            metric="binary",
            inplace=False,
        )


def test_generalized_mixed_effects_accepts_anndata() -> None:
    pytest.importorskip("anndata")
    data = tv.io.to_anndata(_data())
    result = tv.longitudinal.generalized_mixed_effects(
        data,
        subject="subject",
        time="time",
        metric="binary",
        max_iter=100,
    )
    assert isinstance(result, tv.longitudinal.GeneralizedMixedEffectsResult)
    assert "generalized_mixed_effects" in data.uns


def test_generalized_mixed_effects_screen_roundtrips_multilevel_anndata(tmp_path) -> None:
    pytest.importorskip("anndata")
    source = tv.datasets.toy_taxonomy(n_samples=12, n_features=2, seed=24)
    source.obs["subject"] = [f"p{i // 3}" for i in range(12)]
    source.obs["time"] = np.tile([0.0, 1.0, 2.0], 4)
    data = tv.io.to_anndata(source)
    result = tv.longitudinal.generalized_mixed_effects_screen(
        data,
        subject="subject",
        time="time",
        features=tuple(source.var_names),
        family="poisson",
        max_iter=100,
    )
    path = tmp_path / "generalized-screen.h5ad"
    tv.io.write_h5ad(tv.io.from_anndata(data), path)
    restored = tv.io.read_h5ad(path)
    stored = restored.uns["generalized_mixed_effects_screen"]["coefficients"]
    assert isinstance(stored.index, pd.MultiIndex)
    assert stored.index.names == ["feature", "term"]
    pd.testing.assert_frame_equal(stored, result.coefficients)


@pytest.mark.plot
def test_generalized_mixed_effects_reuses_longitudinal_forest_renderer() -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    result = tv.longitudinal.generalized_mixed_effects(
        _data(),
        subject="subject",
        time="time",
        metric="binary",
        covariates=("arm",),
        categorical=("arm",),
        max_iter=100,
    )
    ax = tv.pl.longitudinal_effects(result, order="significance")
    assert ax.get_title() == "Longitudinal mixed-effects model — n=24, subjects=8"
    assert ax.get_xlabel() == "fixed-effect estimate with confidence interval"
    assert {text.get_text() for text in ax.get_yticklabels()} == {
        "arm[T.treated]",
        "time",
    }


@pytest.mark.plot
def test_generalized_mixed_effects_screen_corrects_across_features() -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    pytest.importorskip("statsmodels.genmod.bayes_mixed_glm")
    data = _data()
    values = [
        0,
        0,
        1,
        0,
        1,
        1,
        0,
        0,
        1,
        0,
        1,
        1,
        0,
        0,
        1,
        1,
        1,
        1,
        0,
        1,
        1,
        0,
        1,
        1,
    ]
    data.X.iloc[:, 0] = values
    data.X.iloc[:, 1] = [1 - value for value in values]
    result = tv.longitudinal.generalized_mixed_effects_screen(
        data,
        subject="subject",
        time="time",
        features=tuple(data.var_names[:2]),
        family="binomial",
        max_iter=100,
    )
    assert result.coefficients.index.names == ["feature", "term"]
    assert set(result.coefficients.index.get_level_values("feature")) == {"f1", "f2"}
    assert result.coefficients["fit_status"].eq("ok").all()
    assert result.coefficients["q_value"].notna().all()
    assert result.coefficients["within_feature_q_value"].notna().all()
    assert result.feature_summary["status"].to_dict() == {"f1": "ok", "f2": "ok"}
    assert result.diagnostics["n_features_converged"] == 2
    assert result.diagnostics["formula"] == "<feature> ~ time"
    assert data.uns["generalized_mixed_effects_screen"]["feature_summary"].shape[0] == 2
    assert data.provenance[-1].operation == "tl.generalized_mixed_effects_screen"
    ax = tv.pl.longitudinal_effects(result, max_terms=2, show_pvalues=False)
    assert len(ax.get_yticklabels()) == 2


def test_generalized_mixed_effects_screen_records_feature_failures() -> None:
    pytest.importorskip("statsmodels.genmod.bayes_mixed_glm")
    data = _data()
    data.X.iloc[:, 0] = [0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1]
    result = tv.longitudinal.generalized_mixed_effects_screen(
        data,
        subject="subject",
        time="time",
        features=("f1", "f2"),
        family="binomial",
        max_iter=100,
    )
    assert result.feature_summary.loc["f1", "status"] == "ok"
    assert result.feature_summary.loc["f2", "status"] == "failed"
    assert "non-zero variation" in result.feature_summary.loc["f2", "error"]
    assert set(result.coefficients.index.get_level_values("feature")) == {"f1"}
    with pytest.raises(ValidationError, match="feature 'f2' failed"):
        tv.longitudinal.generalized_mixed_effects_screen(
            data,
            subject="subject",
            time="time",
            features=("f1", "f2"),
            family="binomial",
            failure_policy="raise",
            max_iter=100,
            inplace=False,
        )
