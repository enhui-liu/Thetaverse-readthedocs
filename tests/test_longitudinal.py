"""Repeated-measures analysis and volatility visualization contracts."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import ThetaData
from thetaverse.core.exceptions import MissingDependencyError, ValidationError
from thetaverse.longitudinal._longitudinal import TimeVaryingExposureResult


def _longitudinal_data() -> ThetaData:
    samples = ["a0", "a2", "a5", "b0", "b1", "b4"]
    obs = pd.DataFrame(
        {
            "subject_id": ["a", "a", "a", "b", "b", "b"],
            "day": [0.0, 2.0, 5.0, 0.0, 1.0, 4.0],
            "score": [1.0, 5.0, 11.0, 2.0, 1.0, 7.0],
            "arm": ["control"] * 3 + ["treated"] * 3,
        },
        index=samples,
    )
    matrix = pd.DataFrame(
        {
            "taxon-a": [0.10, 0.20, 0.50, 0.40, 0.30, 0.10],
            "taxon-b": [0.90, 0.80, 0.50, 0.60, 0.70, 0.90],
        },
        index=samples,
    )
    return ThetaData(matrix, obs=obs, name="longitudinal-test")


def _mixed_model_data() -> ThetaData:
    rng = np.random.default_rng(314159)
    records: list[dict[str, object]] = []
    for position in range(12):
        subject = f"p{position:02d}"
        arm = "treated" if position >= 6 else "control"
        subject_intercept = rng.normal(0.0, 1.2)
        for day in (0.0, 1.0, 2.0, 4.0):
            score = (
                10.0
                + 1.5 * day
                + 2.0 * (arm == "treated")
                + 0.8 * day * (arm == "treated")
                + subject_intercept
                + rng.normal(0.0, 0.5)
            )
            records.append(
                {
                    "sample": f"{subject}-{day:g}",
                    "subject_id": subject,
                    "day": day,
                    "score": score,
                    "arm": arm,
                    "numeric_arm": int(arm == "treated"),
                }
            )
    obs = pd.DataFrame.from_records(records).set_index("sample")
    matrix = pd.DataFrame(
        {
            "taxon-a": obs["score"].to_numpy(dtype=float) / 100.0,
            "taxon-b": np.linspace(0.1, 0.9, obs.shape[0]),
        },
        index=obs.index,
    )
    return ThetaData(matrix, obs=obs, name="mixed-model-test")


def _nonlinear_model_data() -> ThetaData:
    records: list[dict[str, object]] = []
    for position in range(8):
        subject = f"n{position:02d}"
        offset = (position - 3.5) * 0.06
        for day in (0.0, 1.0, 2.0, 4.0):
            score = 2.0 + 3.0 * (1.0 - np.exp(-0.6 * day)) + offset
            score += 0.02 * np.sin(position + day)
            records.append(
                {
                    "sample": f"{subject}-{day:g}",
                    "subject_id": subject,
                    "day": day,
                    "score": score,
                }
            )
    obs = pd.DataFrame.from_records(records).set_index("sample")
    matrix = pd.DataFrame({"taxon-a": obs["score"].to_numpy(dtype=float) / 10.0}, index=obs.index)
    return ThetaData(matrix, obs=obs, name="nonlinear-model-test")


def _add_time_copy(data: ThetaData) -> None:
    values = data.obs["day"].to_numpy(copy=True)
    data.obs["time_copy"] = values


def test_first_differences_preserve_irregular_intervals_and_provenance() -> None:
    data = _longitudinal_data()
    result = tv.longitudinal.first_differences(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        group="arm",
    )

    assert result.index.tolist() == ["a2", "a5", "b1", "b4"]
    assert result["previous_sample"].tolist() == ["a0", "a2", "b0", "b1"]
    assert result["interval"].tolist() == [2.0, 3.0, 1.0, 3.0]
    assert result["difference"].tolist() == [4.0, 6.0, -1.0, 6.0]
    assert result["rate"].tolist() == [2.0, 2.0, -1.0, 2.0]
    assert result["mode"].eq("sequential").all()
    assert result["source"].eq("obs").all()
    assert result["group"].tolist() == ["control", "control", "treated", "treated"]
    pd.testing.assert_frame_equal(data.uns["longitudinal_differences"], result)
    assert data.provenance[-1].operation == "tl.first_differences"
    assert data.provenance[-1].parameters["n_subjects"] == 2


def test_baseline_and_feature_modes_are_explicit() -> None:
    data = _longitudinal_data()
    baseline = tv.longitudinal.first_differences(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        baseline=0,
        inplace=False,
    )
    assert baseline.index.tolist() == ["a2", "a5", "b1", "b4"]
    assert baseline["previous_sample"].tolist() == ["a0", "a0", "b0", "b0"]
    assert baseline["difference"].tolist() == [4.0, 10.0, -1.0, 5.0]
    assert baseline["rate"].tolist() == [2.0, 2.0, -1.0, 1.25]
    assert baseline["mode"].eq("baseline").all()

    feature = tv.longitudinal.first_differences(
        data,
        subject="subject_id",
        time="day",
        feature="taxon-a",
        inplace=False,
    )
    assert feature["source"].eq("feature").all()
    assert feature["value_name"].eq("taxon-a").all()
    assert feature.loc["a2", "difference"] == pytest.approx(0.1)
    assert feature.loc["b4", "rate"] == pytest.approx(-0.2 / 3.0)


@pytest.mark.parametrize(
    ("change", "match"),
    [
        (lambda data: data.obs.__setitem__("score", [1, 2, np.nan, 2, 3, 4]), "finite"),
        (lambda data: data.obs.__setitem__("day", [0, 0, 5, 0, 1, 4]), "replicate"),
        (
            lambda data: data.obs.__setitem__(
                "arm", ["control", "treated", "control", "treated", "treated", "treated"]
            ),
            "stable",
        ),
        (
            lambda data: data.obs.__setitem__("subject_id", ["a", "a", "a", "b", "b", "c"]),
            "singleton",
        ),
    ],
)
def test_longitudinal_contracts_reject_ambiguous_observations(change, match: str) -> None:
    data = _longitudinal_data()
    change(data)
    with pytest.raises(ValidationError, match=match):
        tv.longitudinal.first_differences(
            data,
            subject="subject_id",
            time="day",
            metric="score",
            group="arm",
        )


def test_longitudinal_selector_and_baseline_failures_are_explicit() -> None:
    data = _longitudinal_data()
    common = {"subject": "subject_id", "time": "day", "inplace": False}
    with pytest.raises(ValidationError, match="exactly one"):
        tv.longitudinal.first_differences(data, metric="score", feature="taxon-a", **common)
    with pytest.raises(ValidationError, match="exactly one"):
        tv.longitudinal.first_differences(data, **common)
    with pytest.raises(ValidationError, match="baseline 3"):
        tv.longitudinal.first_differences(data, metric="score", baseline=3, **common)
    with pytest.raises(ValidationError, match="no metric"):
        tv.longitudinal.first_differences(data, metric="missing", **common)
    with pytest.raises(ValidationError, match="feature 'missing'"):
        tv.longitudinal.first_differences(data, feature="missing", **common)


def test_longitudinal_volatility_retains_subjects_groups_and_uncertainty() -> None:
    data = _longitudinal_data()
    ax = tv.pl.longitudinal_volatility(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        group="arm",
        uncertainty="iqr",
    )
    assert ax.get_title() == "Longitudinal volatility"
    assert ax.get_xlabel() == "day"
    assert ax.get_ylabel() == "score"
    labels = [text.get_text() for text in ax.get_legend().get_texts()]
    assert labels == ["control (n=1)", "treated (n=1)"]
    assert len(ax.lines) == 4  # two subject paths plus two group summaries

    rendered = tv.pl.spec(
        "longitudinal_volatility",
        subject="subject_id",
        time="day",
        feature="taxon-a",
        group="arm",
        aggregate="median",
        uncertainty=None,
    ).render(data)
    assert rendered.get_ylabel() == "taxon-a"


def test_longitudinal_volatility_rejects_invalid_display_contracts() -> None:
    data = _longitudinal_data()
    common = {"subject": "subject_id", "time": "day", "metric": "score"}
    with pytest.raises(ValidationError, match="aggregate"):
        tv.pl.longitudinal_volatility(data, aggregate="mode", **common)
    with pytest.raises(ValidationError, match="uncertainty"):
        tv.pl.longitudinal_volatility(data, uncertainty="range", **common)
    with pytest.raises(ValidationError, match="boolean"):
        tv.pl.longitudinal_volatility(data, show_individuals=1, **common)


def test_first_differences_accepts_and_persists_anndata(tmp_path: Path) -> None:
    anndata = pytest.importorskip("anndata")
    adata = tv.io.to_anndata(_longitudinal_data())
    result = tv.longitudinal.first_differences(
        adata,
        subject="subject_id",
        time="day",
        metric="score",
        group="arm",
    )
    assert result.shape == (4, 13)
    assert result["difference"].tolist() == [4.0, 6.0, -1.0, 6.0]
    assert "longitudinal_differences" in adata.uns

    path = tmp_path / "longitudinal.h5ad"
    adata.write_h5ad(path)
    restored = anndata.read_h5ad(path)
    assert "longitudinal_differences" in restored.uns
    roundtrip = tv.io.from_anndata(restored)
    assert roundtrip.uns["longitudinal_differences"]["difference"].tolist() == [
        4.0,
        6.0,
        -1.0,
        6.0,
    ]


def test_linear_mixed_effects_returns_auditable_converged_model() -> None:
    data = _mixed_model_data()
    result = tv.longitudinal.linear_mixed_effects(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        covariates=("arm",),
        interaction="time",
    )

    assert isinstance(result, tv.longitudinal.LinearMixedEffectsResult)
    assert result.coefficients.index.tolist() == [
        "Intercept",
        "arm[T.treated]",
        "day",
        "day:arm[T.treated]",
    ]
    assert result.coefficients.loc["day", "estimate"] == pytest.approx(1.524921, abs=1e-6)
    assert result.coefficients.loc["day:arm[T.treated]", "estimate"] == pytest.approx(
        0.698457, abs=1e-6
    )
    assert result.variance_components.index.tolist() == [
        "random_intercept_variance",
        "residual_variance",
    ]
    assert result.observations.shape == (48, 9)
    assert np.isfinite(
        result.observations[
            ["observed", "population_fitted", "conditional_fitted", "residual"]
        ].to_numpy()
    ).all()
    assert result.diagnostics["converged"] is True
    assert result.diagnostics["formula_interface"] == "trusted-structured-v1"
    assert result.diagnostics["formula"] == "score ~ day * (arm)"
    assert result.diagnostics["n_subjects"] == 12
    assert result.diagnostics["fixed_design_rank"] == 4
    assert data.provenance[-1].operation == "tl.linear_mixed_effects"
    assert "longitudinal_mixed_effects" in data.uns
    pd.testing.assert_frame_equal(
        data.uns["longitudinal_mixed_effects"]["coefficients"], result.coefficients
    )


def test_linear_mixed_effects_feature_reference_and_random_slope_contracts() -> None:
    data = _mixed_model_data()
    result = tv.longitudinal.linear_mixed_effects(
        data,
        subject="subject_id",
        time="day",
        feature="taxon-a",
        covariates=("numeric_arm",),
        categorical=("numeric_arm",),
        reference_levels={"numeric_arm": "1"},
        interaction="none",
        random_slope=True,
        optimizer="powell",
        inplace=False,
    )

    assert "numeric_arm[T.0]" in result.coefficients.index
    assert result.observations["source"].eq("feature").all()
    assert result.observations["value_name"].eq("taxon-a").all()
    assert result.diagnostics["random_slope"] is True
    assert result.variance_components.index.tolist() == [
        "random_intercept_variance",
        "random_intercept__day_covariance",
        "day_variance",
        "residual_variance",
    ]


def test_time_varying_exposure_uses_explicit_within_between_terms() -> None:
    data = _mixed_model_data()
    within_pattern = np.asarray([0.20, -0.10, 0.31, -0.14])
    exposure = np.tile(within_pattern, 12) + np.repeat(np.linspace(-0.4, 0.5, 12), 4)
    data.obs["exposure"] = exposure

    result = tv.longitudinal.time_varying_exposure_effects(
        data,
        subject="subject_id",
        time="day",
        exposure="exposure",
        metric="score",
    )

    assert isinstance(result, TimeVaryingExposureResult)
    assert "exposure_within" in result.coefficients.index
    assert "exposure_between" in result.coefficients.index
    assert result.observations["exposure"].to_numpy().shape == (48,)
    assert np.allclose(
        result.observations["exposure"],
        result.observations["exposure_within"] + result.observations["exposure_between"],
    )
    assert result.diagnostics["model"] == "time_varying_exposure_within_between"
    assert result.diagnostics["causal_interpretation"] == "associational_only"
    assert "__tv_exposure_within" not in data.obs.columns
    assert "__tv_exposure_between" not in data.obs.columns
    assert data.provenance[-1].operation == "tl.time_varying_exposure_effects"
    assert "time_varying_exposure_effects" in data.uns
    ax = tv.pl.longitudinal_effects(result, order="significance")
    assert "Longitudinal mixed-effects model" in ax.get_title()


def test_time_varying_exposure_rejects_invariant_subjects_by_default() -> None:
    data = _mixed_model_data()
    data.obs["exposure"] = np.tile([0.2, -0.1, 0.3, -0.15], 12)
    data.obs.loc[data.obs["subject_id"] == "p00", "exposure"] = 0.4
    with pytest.raises(ValidationError, match="vary within every subject"):
        tv.longitudinal.time_varying_exposure_effects(
            data,
            subject="subject_id",
            time="day",
            exposure="exposure",
            metric="score",
            inplace=False,
        )


def test_nonlinear_mixed_effects_returns_named_auditable_trajectory() -> None:
    data = _nonlinear_model_data()
    result = tv.longitudinal.nonlinear_mixed_effects(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        family="saturating",
    )

    assert isinstance(result, tv.longitudinal.NonlinearMixedEffectsResult)
    assert result.coefficients.index.tolist() == ["baseline", "amplitude", "rate"]
    assert result.coefficients.loc["baseline", "estimate"] == pytest.approx(2.0, abs=0.1)
    assert result.coefficients.loc["amplitude", "estimate"] == pytest.approx(3.0, abs=0.15)
    assert result.diagnostics["family"] == "saturating"
    assert result.diagnostics["converged"] is True
    assert result.diagnostics["random_intercept"] is True
    assert result.observations.shape == (32, 9)
    assert np.isfinite(
        result.observations[
            ["observed", "population_fitted", "conditional_fitted", "residual"]
        ].to_numpy()
    ).all()
    assert data.provenance[-1].operation == "tl.nonlinear_mixed_effects"
    stored = tv.get_nonlinear_mixed_effects(data)
    assert stored is not None
    pd.testing.assert_frame_equal(stored["coefficients"], result.coefficients)
    ax = tv.pl.longitudinal_effects(result)
    assert "Longitudinal mixed-effects model" in ax.get_title()


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"family": "unknown"}, "family must be one of"),
        ({"family": "saturating", "initial_parameters": {"baseline": 1.0}}, "must specify every"),
    ],
)
def test_nonlinear_mixed_effects_rejects_ambiguous_contracts(kwargs, match: str) -> None:
    with pytest.raises(ValidationError, match=match):
        tv.longitudinal.nonlinear_mixed_effects(
            _nonlinear_model_data(),
            subject="subject_id",
            time="day",
            metric="score",
            inplace=False,
            **kwargs,
        )


def test_nonlinear_mixed_effects_requires_three_time_states() -> None:
    data = _nonlinear_model_data()
    data = data.subset(obs=data.obs["day"] <= 1.0)
    with pytest.raises(ValidationError, match="at least three distinct"):
        tv.longitudinal.nonlinear_mixed_effects(
            data,
            subject="subject_id",
            time="day",
            metric="score",
            family="saturating",
            inplace=False,
        )


def test_time_varying_exposure_roundtrips_through_anndata(tmp_path: Path) -> None:
    anndata = pytest.importorskip("anndata")
    native = _mixed_model_data()
    native.obs["exposure"] = np.tile([0.20, -0.10, 0.31, -0.14], 12) + np.repeat(
        np.linspace(-0.4, 0.5, 12), 4
    )
    adata = tv.io.to_anndata(native)
    tv.longitudinal.time_varying_exposure_effects(
        adata,
        subject="subject_id",
        time="day",
        exposure="exposure",
        metric="score",
    )
    path = tmp_path / "exposure.h5ad"
    adata.write_h5ad(path)
    restored = anndata.read_h5ad(path)
    result = tv.core.get_time_varying_exposure_effects(restored)
    assert result is not None
    assert result["diagnostics"]["exposure"] == "exposure"
    assert "exposure_within" in result["coefficients"].index


@pytest.mark.parametrize(
    ("mutation", "kwargs", "match"),
    [
        (
            lambda data: data.obs.__setitem__("score", np.nan),
            {},
            "finite numeric",
        ),
        (
            lambda data: data.obs.__setitem__("constant", 1.0),
            {"covariates": ("constant",)},
            "no variation",
        ),
        (
            _add_time_copy,
            {"covariates": ("time_copy",)},
            "rank deficient",
        ),
        (
            lambda data: None,
            {"covariates": ("arm",), "reference_levels": {"arm": "missing"}},
            "reference level",
        ),
    ],
)
def test_linear_mixed_effects_rejects_invalid_scientific_designs(
    mutation, kwargs: dict[str, object], match: str
) -> None:
    data = _mixed_model_data()
    mutation(data)
    with pytest.raises(ValidationError, match=match):
        tv.longitudinal.linear_mixed_effects(
            data,
            subject="subject_id",
            time="day",
            metric="score",
            inplace=False,
            **kwargs,
        )


def test_linear_mixed_effects_optional_dependency_error_names_extra(monkeypatch) -> None:
    import thetaverse.longitudinal._longitudinal as module

    def unavailable(name: str, purpose: str | None = None):
        raise MissingDependencyError("statsmodels", extra="longitudinal", purpose=purpose)

    monkeypatch.setattr(module, "require", unavailable)
    with pytest.raises(MissingDependencyError, match=r"thetaverse\[longitudinal\]"):
        tv.longitudinal.linear_mixed_effects(
            _mixed_model_data(),
            subject="subject_id",
            time="day",
            metric="score",
            inplace=False,
        )


def test_linear_mixed_effects_accepts_and_persists_anndata(tmp_path: Path) -> None:
    anndata = pytest.importorskip("anndata")
    adata = tv.io.to_anndata(_mixed_model_data())
    result = tv.longitudinal.linear_mixed_effects(
        adata,
        subject="subject_id",
        time="day",
        metric="score",
        covariates=("arm",),
        interaction="time",
    )
    assert isinstance(result, tv.longitudinal.LinearMixedEffectsResult)
    assert "longitudinal_mixed_effects" in adata.uns

    path = tmp_path / "mixed-model.h5ad"
    adata.write_h5ad(path)
    restored = anndata.read_h5ad(path)
    roundtrip = tv.io.from_anndata(restored)
    stored = roundtrip.uns["longitudinal_mixed_effects"]
    # anndata round-trips uns scalars as numpy bools on current releases;
    # compare by value, not identity.
    assert bool(stored["diagnostics"]["converged"]) is True
    pd.testing.assert_frame_equal(stored["coefficients"], result.coefficients)


@pytest.mark.plot
def test_longitudinal_effects_plot_retains_terms_intervals_and_redundant_significance() -> None:
    data = _mixed_model_data()
    result = tv.longitudinal.linear_mixed_effects(
        data,
        subject="subject_id",
        time="day",
        metric="score",
        covariates=("arm",),
        interaction="time",
    )
    ax = tv.pl.longitudinal_effects(result, order="significance")
    assert ax.get_title() == "Longitudinal mixed-effects model — n=48, subjects=12"
    assert ax.get_xlabel() == "fixed-effect estimate with confidence interval"
    assert {text.get_text() for text in ax.get_yticklabels()} == {
        "arm[T.treated]",
        "day",
        "day:arm[T.treated]",
    }
    assert [text.get_text() for text in ax.get_legend().get_texts()] == [
        "p ≥ 0.05",
        "p < 0.05",
    ]

    rendered = tv.pl.spec(
        "longitudinal_effects", include_intercept=True, show_pvalues=False
    ).render(data)
    assert "Intercept" in {text.get_text() for text in rendered.get_yticklabels()}


@pytest.mark.plot
def test_longitudinal_effects_plot_rejects_incomplete_or_impossible_evidence() -> None:
    with pytest.raises(ValidationError, match="coefficients DataFrame"):
        tv.pl.longitudinal_effects({})
    bad = pd.DataFrame(
        {
            "estimate": [2.0],
            "std_error": [0.1],
            "p_value": [0.01],
            "ci_lower": [3.0],
            "ci_upper": [4.0],
        },
        index=["term"],
    )
    with pytest.raises(ValidationError, match="must contain"):
        tv.pl.longitudinal_effects({"coefficients": bad})
    with pytest.raises(ValidationError, match="positive integer"):
        tv.pl.longitudinal_effects({"coefficients": bad}, max_terms=0)
