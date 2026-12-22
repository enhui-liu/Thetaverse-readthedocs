"""Auditable generalized mixed-effects models for repeated metagenomic samples.

This module is an explicit boundary around statsmodels' Bayesian
``BinomialBayesMixedGLM`` and ``PoissonBayesMixedGLM`` implementations.  It is
intended for transparent screening of binary detection or integer count
responses with a subject-level random intercept; it is not a replacement for
ANCOM-BC, a zero-inflated likelihood, or a causal longitudinal model.
"""

from __future__ import annotations

import importlib.metadata
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy.stats import norm

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.thetadata import ThetaData
from ..differential._differential import benjamini_hochberg
from ._longitudinal import (
    _display_term,
    _mixed_model_observations,
    _name_sequence,
)

__all__ = [
    "GeneralizedMixedEffectsResult",
    "GeneralizedMixedEffectsScreenResult",
    "generalized_mixed_effects",
    "generalized_mixed_effects_screen",
]


@dataclass(frozen=True)
class GeneralizedMixedEffectsResult:
    """Serializable outputs from one generalized random-intercept model.

    ``coefficients`` contains fixed effects with Wald-style normal
    approximations to standard errors, confidence intervals and FDR-adjusted
    p-values. ``variance_components`` contains the fitted random-intercept
    scale, and ``observations`` retains population and subject-conditional
    fitted values. ``diagnostics`` records the exact family, structured
    formula, backend, optimizer and convergence evidence.
    """

    coefficients: pd.DataFrame
    variance_components: pd.DataFrame
    observations: pd.DataFrame
    diagnostics: Mapping[str, Any]

    def to_dict(self) -> dict[str, Any]:
        """Return a defensive representation suitable for ``ThetaData.uns``."""
        return {
            "coefficients": self.coefficients.copy(deep=True),
            "variance_components": self.variance_components.copy(deep=True),
            "observations": self.observations.copy(deep=True),
            "diagnostics": dict(self.diagnostics),
        }


@dataclass(frozen=True)
class GeneralizedMixedEffectsScreenResult:
    """Auditable feature-wise generalized mixed-effects screening outputs.

    ``coefficients`` uses a ``(feature, term)`` index and applies a second
    Benjamini-Hochberg correction across all converged feature-term tests;
    ``within_feature_q_value`` retains the correction from each individual
    model. ``feature_summary`` keeps failed and non-converged features visible,
    while ``variance_components`` retains one random-intercept scale per
    successfully fitted feature. Observation-level fits are intentionally not
    duplicated for every feature; callers can rerun the single-feature API for
    the detailed fitted-value table of a selected feature.
    """

    coefficients: pd.DataFrame
    variance_components: pd.DataFrame
    feature_summary: pd.DataFrame
    diagnostics: Mapping[str, Any]

    def to_dict(self) -> dict[str, Any]:
        """Return a defensive representation suitable for ``ThetaData.uns``."""
        return {
            "coefficients": self.coefficients.copy(deep=True),
            "variance_components": self.variance_components.copy(deep=True),
            "feature_summary": self.feature_summary.copy(deep=True),
            "diagnostics": dict(self.diagnostics),
        }


def _probability(value: float, *, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float)):
        raise ValidationError(f"{name} must be a finite value in (0, 1)")
    result = float(value)
    if not np.isfinite(result) or not 0.0 < result < 1.0:
        raise ValidationError(f"{name} must be a finite value in (0, 1)")
    return result


def _positive_int(value: int, *, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or int(value) < 1:
        raise ValidationError(f"{name} must be a positive integer")
    return int(value)


def _optimizer(value: str) -> str:
    result = str(value).strip()
    allowed = {"BFGS", "L-BFGS-B", "CG", "Powell"}
    if result not in allowed:
        raise ValidationError(f"optimizer must be one of {sorted(allowed)}, got {value!r}")
    return result


def _backend_result_status(result: Any) -> tuple[bool, dict[str, Any]]:
    raw = getattr(result, "optim_retvals", None)
    if isinstance(raw, Mapping):
        success = bool(raw.get("success", False))
        status: dict[str, Any] = {
            key: raw[key]
            for key in ("success", "status", "message", "nit", "nfev", "njev")
            if key in raw and isinstance(raw[key], (str, int, float, bool, np.integer, np.floating))
        }
        status["success"] = success
        return success, status
    return False, {"success": False, "message": "backend returned no optimization status"}


def _fit_result(
    model: Any,
    *,
    inference: str,
    optimizer: str,
    max_iter: int,
    fit_kwargs: Mapping[str, Any],
) -> Any:
    options = dict(fit_kwargs)
    if "maxiter" in options:
        raise ValidationError("fit_kwargs must not override maxiter; use max_iter")
    options["maxiter"] = max_iter
    try:
        if inference == "vb":
            return model.fit_vb(
                fit_method=optimizer,
                minim_opts=options,
                verbose=False,
            )
        return model.fit_map(method=optimizer, minim_opts=options)
    except (TypeError, ValueError, RuntimeError) as exc:
        raise ValidationError(f"generalized mixed-effects fit failed: {exc}") from exc


def _term_aliases(covariates: tuple[str, ...], *, time: str, value: str) -> dict[str, str]:
    aliases = {"_tv_value": value, "_tv_time": time}
    aliases.update({f"_tv_cov_{position}": column for position, column in enumerate(covariates)})
    return aliases


def _diagnostic_fit_kwargs(options: Mapping[str, Any]) -> dict[str, Any]:
    """Keep optimizer options JSON-safe when they are persisted in ``uns``."""
    normalized: dict[str, Any] = {}
    for key, value in options.items():
        if value is None or isinstance(value, (bool, int, float, str)):
            normalized[str(key)] = value
            continue
        if isinstance(value, np.generic):
            normalized[str(key)] = value.item()
            continue
        normalized[str(key)] = repr(value)
    return normalized


def _coefficients(
    result: Any,
    model: Any,
    *,
    aliases: Mapping[str, str],
    confidence: float,
) -> pd.DataFrame:
    names = [str(value) for value in getattr(model, "exog_names", ())]
    estimates = np.asarray(getattr(result, "fe_mean", ()), dtype=float)
    standard_errors = np.asarray(getattr(result, "fe_sd", ()), dtype=float)
    if len(names) != estimates.size or estimates.size != standard_errors.size:
        raise ValidationError(
            "generalized mixed-effects backend returned inconsistent fixed effects"
        )
    if not np.isfinite(estimates).all() or not np.isfinite(standard_errors).all():
        raise ValidationError("generalized mixed-effects fixed effects contain non-finite values")
    if np.any(standard_errors <= 0):
        raise ValidationError("generalized mixed-effects standard errors must be positive")
    z_scores = estimates / standard_errors
    p_values = 2.0 * norm.sf(np.abs(z_scores))
    q_values = benjamini_hochberg(p_values)
    critical = float(norm.ppf(0.5 + confidence / 2.0))
    terms = [_display_term(name, aliases) for name in names]
    frame = pd.DataFrame(
        {
            "term": terms,
            "estimate": estimates,
            "std_error": standard_errors,
            "z": z_scores,
            "p_value": p_values,
            "q_value": q_values,
            "ci_lower": estimates - critical * standard_errors,
            "ci_upper": estimates + critical * standard_errors,
            "significant": q_values <= 1.0 - confidence,
        }
    )
    frame = frame.set_index("term")
    frame.index.name = "term"
    return frame


def _variance_components(result: Any) -> pd.DataFrame:
    log_sd = np.asarray(getattr(result, "vcp_mean", ()), dtype=float)
    log_sd_error = np.asarray(getattr(result, "vcp_sd", ()), dtype=float)
    names = [str(value) for value in getattr(result, "model", result).vcp_names]
    if log_sd.size != len(names) or log_sd_error.size != log_sd.size:
        raise ValidationError(
            "generalized mixed-effects backend returned inconsistent variance components"
        )
    if not np.isfinite(log_sd).all() or not np.isfinite(log_sd_error).all():
        raise ValidationError("generalized mixed-effects variance components are non-finite")
    rows: list[dict[str, object]] = []
    for name, value, error in zip(names, log_sd, log_sd_error, strict=True):
        sd = float(np.exp(value))
        # Delta-method uncertainty on exp(log SD), retained as an explicit
        # approximation rather than presenting it as a profile likelihood CI.
        sd_error = float(sd * error)
        rows.extend(
            [
                {
                    "component": f"{name}_log_sd",
                    "estimate": float(value),
                    "std_error": float(error),
                    "scale": "log_sd",
                },
                {
                    "component": f"{name}_sd",
                    "estimate": sd,
                    "std_error": sd_error,
                    "scale": "sd",
                },
                {
                    "component": f"{name}_variance",
                    "estimate": float(sd * sd),
                    "std_error": float(2.0 * sd * sd_error),
                    "scale": "variance",
                },
            ]
        )
    frame = pd.DataFrame(rows).set_index("component")
    frame.index.name = "component"
    return frame


def generalized_mixed_effects(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    metric: str | None = None,
    feature: str | None = None,
    layer: str | None = None,
    covariates: Sequence[str] = (),
    categorical: Sequence[str] = (),
    reference_levels: Mapping[str, str] | None = None,
    family: Literal["binomial", "poisson"] = "binomial",
    inference: Literal["vb", "map"] = "vb",
    optimizer: Literal["BFGS", "L-BFGS-B", "CG", "Powell"] = "BFGS",
    max_iter: int = 200,
    fit_kwargs: Mapping[str, Any] | None = None,
    confidence: float = 0.95,
    require_convergence: bool = True,
    key_added: str = K.GENERALIZED_MIXED_EFFECTS,
    inplace: bool = True,
) -> GeneralizedMixedEffectsResult:
    """Fit a binary or count random-intercept model for repeated samples.

    ``metric`` selects a numeric ``obs`` column and ``feature`` selects one
    feature from ``X``/``layer``; exactly one is required. The structured
    design always includes the numeric ``time`` column and optional
    covariates. Subjects receive one random intercept through statsmodels'
    ``0 + C(subject)`` variance component. ``family="binomial"`` requires
    exact 0/1 observations, while ``family="poisson"`` requires
    non-negative integer-like observations.

    This is a transparent generalized mixed-model screen. P-values are Wald
    normal approximations to the backend posterior means, and q-values apply
    Benjamini-Hochberg across fixed terms. It is not a zero-inflated,
    bias-corrected compositional model and does not establish causality.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(
            f"generalized mixed-effects analysis requires a ThetaData, got {type(tdata).__name__}"
        )
    if family not in {"binomial", "poisson"}:
        raise ValidationError("family must be 'binomial' or 'poisson'")
    if inference not in {"vb", "map"}:
        raise ValidationError("inference must be 'vb' or 'map'")
    optimizer_value = _optimizer(optimizer)
    max_iter_value = _positive_int(max_iter, name="max_iter")
    confidence_value = _probability(confidence, name="confidence")
    if not isinstance(require_convergence, (bool, np.bool_)):
        raise ValidationError("require_convergence must be boolean")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    if fit_kwargs is None:
        fit_options: dict[str, Any] = {}
    elif isinstance(fit_kwargs, Mapping):
        fit_options = dict(fit_kwargs)
    else:
        raise ValidationError("fit_kwargs must be a mapping or None")

    covariate_names = _name_sequence(covariates, role="covariates")
    categorical_names = _name_sequence(categorical, role="categorical")
    references = dict(reference_levels or {})
    frame, value_label, source, _ = _mixed_model_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        covariates=covariate_names,
        categorical=categorical_names,
        reference_levels=references,
        random_slope=False,
    )
    response = frame["_tv_value"].to_numpy(dtype=float)
    if family == "binomial":
        if not np.isin(response, [0.0, 1.0]).all():
            raise ValidationError(
                "binomial generalized mixed-effects responses must be exactly 0/1"
            )
    elif np.any(response < 0) or not np.allclose(response, np.round(response), rtol=0.0, atol=1e-8):
        raise ValidationError(
            "poisson generalized mixed-effects responses must be non-negative integer-like counts"
        )

    aliases = _term_aliases(covariate_names, time=time, value=value_label)
    rhs = " + ".join(["_tv_time", *[f"_tv_cov_{i}" for i in range(len(covariate_names))]])
    formula = f"_tv_value ~ {rhs}"
    backend = require(
        "statsmodels.genmod.bayes_mixed_glm",
        purpose="to fit generalized mixed-effects models",
    )
    model_class = (
        getattr(backend, "BinomialBayesMixedGLM", None)
        if family == "binomial"
        else getattr(backend, "PoissonBayesMixedGLM", None)
    )
    if not callable(model_class):
        raise ValidationError(
            f"installed statsmodels does not expose the {family} BayesMixedGLM backend"
        )
    try:
        model = model_class.from_formula(
            formula,
            {"subject": "0 + C(_tv_subject)"},
            frame,
        )
    except (TypeError, ValueError, RuntimeError) as exc:
        raise ValidationError(f"generalized mixed-effects design failed: {exc}") from exc

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        result = _fit_result(
            model,
            inference=inference,
            optimizer=optimizer_value,
            max_iter=max_iter_value,
            fit_kwargs=fit_options,
        )
    converged, optimizer_status = _backend_result_status(result)
    warning_messages = [str(item.message) for item in captured]
    if require_convergence and not converged:
        message = optimizer_status.get("message", "backend did not report successful convergence")
        raise ValidationError(f"generalized mixed-effects model did not converge: {message}")

    coefficients = _coefficients(
        result,
        model,
        aliases=aliases,
        confidence=confidence_value,
    )
    variance_components = _variance_components(result)
    fixed = np.asarray(result.fe_mean, dtype=float)
    random = np.asarray(result.vc_mean, dtype=float)
    population_linear = np.asarray(model.exog, dtype=float) @ fixed
    conditional_linear = population_linear + np.asarray(model.exog_vc @ random).ravel()
    if family == "binomial":

        def inverse_link(values: np.ndarray) -> np.ndarray:
            return 1.0 / (1.0 + np.exp(-np.clip(values, -700.0, 700.0)))
    else:

        def inverse_link(values: np.ndarray) -> np.ndarray:
            return np.exp(np.clip(values, -700.0, 700.0))

    population_fitted = inverse_link(population_linear)
    conditional_fitted = inverse_link(conditional_linear)
    if not np.isfinite(population_fitted).all() or not np.isfinite(conditional_fitted).all():
        raise ValidationError("generalized mixed-effects fitted values are non-finite")
    observations = pd.DataFrame(
        {
            "sample": frame.index.astype(str),
            "subject": frame["_tv_subject"].astype(str).to_numpy(),
            "time": frame["_tv_time"].to_numpy(dtype=float),
            "observed": response,
            "population_fitted": population_fitted,
            "conditional_fitted": conditional_fitted,
            "residual": response - conditional_fitted,
            "family": family,
            "source": source,
            "value_name": value_label,
        },
        index=frame.index.copy(),
    )
    observations.index.name = "sample"
    try:
        backend_version = importlib.metadata.version("statsmodels")
    except importlib.metadata.PackageNotFoundError:  # pragma: no cover - unusual editable installs
        backend_version = None
    diagnostics: dict[str, Any] = {
        "backend": "statsmodels",
        "backend_version": backend_version,
        "family": family,
        "inference": inference,
        "optimizer": optimizer_value,
        "max_iter": max_iter_value,
        "formula": _display_term(formula, aliases),
        "formula_interface": "trusted-structured-v1",
        "subject": subject,
        "time": time,
        "n_observations": len(observations),
        "n_subjects": int(frame["_tv_subject"].nunique()),
        "converged": converged,
        "optimizer_status": optimizer_status,
        "warnings": warning_messages,
        "confidence": confidence_value,
        "require_convergence": bool(require_convergence),
        "covariates": list(covariate_names),
        "categorical": list(categorical_names),
        "reference_levels": references,
        "fit_kwargs": _diagnostic_fit_kwargs(fit_options),
        "source": source,
        "value_name": value_label,
    }
    output = GeneralizedMixedEffectsResult(
        coefficients=coefficients,
        variance_components=variance_components,
        observations=observations,
        diagnostics=diagnostics,
    )
    if inplace:
        tdata.uns[str(key_added).strip()] = output.to_dict()
        tdata.record(
            "tl.generalized_mixed_effects",
            subject=subject,
            time=time,
            metric=metric,
            feature=feature,
            layer=layer,
            covariates=list(covariate_names),
            categorical=list(categorical_names),
            reference_levels=references,
            family=family,
            inference=inference,
            optimizer=optimizer_value,
            max_iter=max_iter_value,
            fit_kwargs=_diagnostic_fit_kwargs(fit_options),
            confidence=confidence_value,
            require_convergence=bool(require_convergence),
            key_added=str(key_added).strip(),
            n_observations=len(observations),
            n_subjects=int(frame["_tv_subject"].nunique()),
        )
    return output


def generalized_mixed_effects_screen(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    features: Sequence[str] | None = None,
    layer: str | None = None,
    covariates: Sequence[str] = (),
    categorical: Sequence[str] = (),
    reference_levels: Mapping[str, str] | None = None,
    family: Literal["binomial", "poisson"] = "binomial",
    inference: Literal["vb", "map"] = "vb",
    optimizer: Literal["BFGS", "L-BFGS-B", "CG", "Powell"] = "BFGS",
    max_iter: int = 200,
    fit_kwargs: Mapping[str, Any] | None = None,
    confidence: float = 0.95,
    require_convergence: bool = True,
    failure_policy: Literal["record", "raise"] = "record",
    key_added: str = K.GENERALIZED_MIXED_EFFECTS_SCREEN,
    inplace: bool = True,
) -> GeneralizedMixedEffectsScreenResult:
    """Screen every selected feature with a shared generalized mixed design.

    Each feature is fitted through :func:`generalized_mixed_effects`, so the
    response-family and random-intercept contracts are identical to the
    single-feature API. The result retains a ``(feature, term)`` coefficient
    table, a feature-level status table and one variance-component table per
    fitted feature. By default an individual feature failure is recorded and
    the screen continues; ``failure_policy="raise"`` turns the first such
    failure into a hard error. Only converged coefficients receive the global
    ``q_value`` correction and ``significant`` flag.

    ``features=None`` selects every feature in ``layer`` (or ``X``). Fitted
    observation-level values are deliberately not copied for every feature;
    call :func:`generalized_mixed_effects` for a selected feature when those
    diagnostics are needed.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(
            f"generalized mixed-effects screening requires a ThetaData, got {type(tdata).__name__}"
        )
    if family not in {"binomial", "poisson"}:
        raise ValidationError("family must be 'binomial' or 'poisson'")
    if inference not in {"vb", "map"}:
        raise ValidationError("inference must be 'vb' or 'map'")
    optimizer_value = _optimizer(optimizer)
    max_iter_value = _positive_int(max_iter, name="max_iter")
    confidence_value = _probability(confidence, name="confidence")
    if not isinstance(require_convergence, (bool, np.bool_)):
        raise ValidationError("require_convergence must be boolean")
    if failure_policy not in {"record", "raise"}:
        raise ValidationError("failure_policy must be 'record' or 'raise'")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    if fit_kwargs is None:
        fit_options: dict[str, Any] = {}
    elif isinstance(fit_kwargs, Mapping):
        fit_options = dict(fit_kwargs)
    else:
        raise ValidationError("fit_kwargs must be a mapping or None")
    if "maxiter" in fit_options:
        raise ValidationError("fit_kwargs must not override maxiter; use max_iter")

    covariate_names = _name_sequence(covariates, role="covariates")
    categorical_names = _name_sequence(categorical, role="categorical")
    references = dict(reference_levels or {})
    subject_name = str(subject).strip()
    time_name = str(time).strip()
    if not subject_name or not time_name:
        raise ValidationError("subject and time column names cannot be empty")
    if subject_name == time_name:
        raise ValidationError("subject and time must name different obs columns")
    if subject_name in covariate_names or time_name in covariate_names:
        raise ValidationError("covariates must not repeat the subject or time column")
    unknown_categorical = sorted(set(categorical_names) - set(covariate_names))
    if unknown_categorical:
        raise ValidationError(
            f"categorical contains columns absent from covariates: {unknown_categorical}"
        )
    unknown_references = sorted(set(references) - set(covariate_names))
    if unknown_references:
        raise ValidationError(
            f"reference_levels contains columns absent from covariates: {unknown_references}"
        )
    missing_obs = [
        column for column in (subject_name, time_name, *covariate_names) if column not in tdata.obs
    ]
    if missing_obs:
        raise ValidationError(
            f"longitudinal obs is missing column(s) {missing_obs}; "
            f"available: {list(tdata.obs.columns)}"
        )

    matrix = tdata.get_matrix(layer)
    available = [str(value) for value in matrix.columns]
    if features is None:
        feature_names = tuple(available)
    else:
        feature_names = _name_sequence(features, role="features")
    if not feature_names:
        raise ValidationError("features must select at least one feature")
    if len(set(feature_names)) != len(feature_names):
        raise ValidationError(f"features contains duplicate column names: {list(feature_names)}")
    missing_features = [feature for feature in feature_names if feature not in matrix.columns]
    if missing_features:
        raise ValidationError(
            f"features are absent from layer {layer!r}: {missing_features}; "
            f"available examples: {available[:5]}"
        )

    coefficient_tables: dict[str, pd.DataFrame] = {}
    variance_tables: dict[str, pd.DataFrame] = {}
    summaries: list[dict[str, Any]] = []
    feature_diagnostics: dict[str, Any] = {}
    for feature_name in feature_names:
        try:
            fitted = generalized_mixed_effects(
                tdata,
                subject=subject_name,
                time=time_name,
                feature=feature_name,
                layer=layer,
                covariates=covariate_names,
                categorical=categorical_names,
                reference_levels=references,
                family=family,
                inference=inference,
                optimizer=optimizer_value,  # type: ignore[arg-type]
                max_iter=max_iter_value,
                fit_kwargs=fit_options,
                confidence=confidence_value,
                require_convergence=bool(require_convergence),
                inplace=False,
            )
        except ValidationError as exc:
            if failure_policy == "raise":
                raise ValidationError(f"feature {feature_name!r} failed: {exc}") from exc
            summaries.append(
                {
                    "feature": feature_name,
                    "status": "failed",
                    "converged": False,
                    "n_terms": 0,
                    "n_observations": None,
                    "n_subjects": None,
                    "optimizer_success": False,
                    "optimizer_message": "",
                    "warnings": "",
                    "error": str(exc),
                }
            )
            feature_diagnostics[feature_name] = {"status": "failed", "error": str(exc)}
            continue

        diagnostics = dict(fitted.diagnostics)
        converged = bool(diagnostics.get("converged", False))
        status = "ok" if converged else "nonconverged"
        optimizer_status = diagnostics.get("optimizer_status", {})
        if not isinstance(optimizer_status, Mapping):
            optimizer_status = {}
        warning_values = diagnostics.get("warnings", [])
        if isinstance(warning_values, (list, tuple)):
            warning_text = " | ".join(str(value) for value in warning_values)
        else:
            warning_text = str(warning_values)
        coefficient_table = fitted.coefficients.copy(deep=True)
        coefficient_table["within_feature_q_value"] = coefficient_table["q_value"]
        coefficient_table["fit_status"] = status
        coefficient_table["error"] = ""
        coefficient_tables[feature_name] = coefficient_table
        variance_table = fitted.variance_components.copy(deep=True)
        variance_table["fit_status"] = status
        variance_tables[feature_name] = variance_table
        summaries.append(
            {
                "feature": feature_name,
                "status": status,
                "converged": converged,
                "n_terms": int(coefficient_table.shape[0]),
                "n_observations": int(diagnostics.get("n_observations", 0)),
                "n_subjects": int(diagnostics.get("n_subjects", 0)),
                "optimizer_success": bool(optimizer_status.get("success", converged)),
                "optimizer_message": str(optimizer_status.get("message", "")),
                "warnings": warning_text,
                "error": "",
            }
        )
        feature_diagnostics[feature_name] = {
            "status": status,
            "converged": converged,
            "formula": diagnostics.get("formula"),
            "backend": diagnostics.get("backend"),
            "backend_version": diagnostics.get("backend_version"),
            "optimizer_status": dict(optimizer_status),
            "warnings": list(warning_values)
            if isinstance(warning_values, (list, tuple))
            else [warning_text],
        }

    if coefficient_tables:
        coefficients = pd.concat(coefficient_tables, names=["feature", "term"])
        coefficients.index.names = ["feature", "term"]
        converged_mask = coefficients["fit_status"].eq("ok")
        coefficients["q_value"] = np.nan
        if converged_mask.any():
            p_values = coefficients.loc[converged_mask, "p_value"].to_numpy(dtype=float)
            coefficients.loc[converged_mask, "q_value"] = benjamini_hochberg(p_values)
        coefficients["significant"] = False
        coefficients.loc[converged_mask, "significant"] = (
            coefficients.loc[converged_mask, "q_value"] <= 1.0 - confidence_value
        )
    else:
        coefficients = pd.DataFrame(
            columns=[
                "estimate",
                "std_error",
                "z",
                "p_value",
                "q_value",
                "ci_lower",
                "ci_upper",
                "significant",
                "within_feature_q_value",
                "fit_status",
                "error",
            ],
            index=pd.MultiIndex.from_arrays([[], []], names=["feature", "term"]),
        )
    if variance_tables:
        variance_components = pd.concat(variance_tables, names=["feature", "component"])
        variance_components.index.names = ["feature", "component"]
    else:
        variance_components = pd.DataFrame(
            columns=["estimate", "std_error", "scale", "fit_status"],
            index=pd.MultiIndex.from_arrays([[], []], names=["feature", "component"]),
        )

    feature_summary = pd.DataFrame.from_records(summaries).set_index("feature")
    feature_summary.index.name = "feature"
    alias_map = _term_aliases(covariate_names, time=time_name, value="<feature>")
    rhs = " + ".join(["_tv_time", *[f"_tv_cov_{i}" for i in range(len(covariate_names))]])
    formula_template = _display_term(f"_tv_value ~ {rhs}", alias_map)
    diagnostics = {
        "backend": "statsmodels",
        "family": family,
        "inference": inference,
        "optimizer": optimizer_value,
        "max_iter": max_iter_value,
        "fit_kwargs": _diagnostic_fit_kwargs(fit_options),
        "confidence": confidence_value,
        "require_convergence": bool(require_convergence),
        "failure_policy": failure_policy,
        "formula": formula_template,
        "formula_interface": "trusted-structured-v1",
        "subject": subject_name,
        "time": time_name,
        "covariates": list(covariate_names),
        "categorical": list(categorical_names),
        "reference_levels": references,
        "features": list(feature_names),
        "n_features_requested": len(feature_names),
        "n_features_converged": int((feature_summary["status"] == "ok").sum()),
        "n_features_nonconverged": int((feature_summary["status"] == "nonconverged").sum()),
        "n_features_failed": int((feature_summary["status"] == "failed").sum()),
        "feature_diagnostics": feature_diagnostics,
        "source": "feature",
    }
    output = GeneralizedMixedEffectsScreenResult(
        coefficients=coefficients,
        variance_components=variance_components,
        feature_summary=feature_summary,
        diagnostics=diagnostics,
    )
    if inplace:
        key = str(key_added).strip()
        tdata.uns[key] = output.to_dict()
        tdata.record(
            "tl.generalized_mixed_effects_screen",
            subject=subject_name,
            time=time_name,
            features=list(feature_names),
            layer=layer,
            covariates=list(covariate_names),
            categorical=list(categorical_names),
            reference_levels=references,
            family=family,
            inference=inference,
            optimizer=optimizer_value,
            max_iter=max_iter_value,
            fit_kwargs=_diagnostic_fit_kwargs(fit_options),
            confidence=confidence_value,
            require_convergence=bool(require_convergence),
            failure_policy=failure_policy,
            key_added=key,
            n_features_requested=len(feature_names),
            n_features_converged=diagnostics["n_features_converged"],
            n_features_nonconverged=diagnostics["n_features_nonconverged"],
            n_features_failed=diagnostics["n_features_failed"],
        )
    return output
