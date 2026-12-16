"""Controlled nonlinear longitudinal trajectories with random intercepts."""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import norm

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.thetadata import ThetaData
from ._longitudinal import _longitudinal_observations

__all__ = ["NonlinearMixedEffectsResult", "nonlinear_mixed_effects"]

NonlinearFamily = Literal["exponential", "saturating", "logistic", "gompertz"]

_PARAMETERS: dict[str, tuple[str, ...]] = {
    "exponential": ("baseline", "amplitude", "rate"),
    "saturating": ("baseline", "amplitude", "rate"),
    "logistic": ("lower", "upper", "rate", "midpoint"),
    "gompertz": ("lower", "amplitude", "rate", "midpoint"),
}


@dataclass(frozen=True)
class NonlinearMixedEffectsResult:
    """Auditable nonlinear trajectory fit with a subject random intercept.

    The supported trajectory family is recorded in ``diagnostics`` and is
    deliberately finite: arbitrary callables and formula strings are not
    accepted. Fixed-parameter uncertainty is a local Jacobian approximation;
    the random intercept uses an empirical-Bayes shrinkage update. This makes
    the result useful for association and trajectory visualisation while
    avoiding a claim of exact nonlinear likelihood or causal inference.
    """

    coefficients: pd.DataFrame
    variance_components: pd.DataFrame
    observations: pd.DataFrame
    diagnostics: Mapping[str, Any]

    def to_dict(self) -> dict[str, Any]:
        """Return a defensive, AnnData-safe representation for ``uns``."""
        return {
            "coefficients": self.coefficients.copy(deep=True),
            "variance_components": self.variance_components.copy(deep=True),
            "observations": self.observations.copy(deep=True),
            "diagnostics": dict(self.diagnostics),
        }


def _curve(family: str, parameters: np.ndarray, time: np.ndarray) -> np.ndarray:
    """Evaluate one of the finite, named trajectory families."""
    if family == "exponential":
        baseline, amplitude, rate = parameters
        exponent = np.clip(rate * time, -50.0, 50.0)
        return baseline + amplitude * np.expm1(exponent)
    if family == "saturating":
        baseline, amplitude, rate = parameters
        return baseline + amplitude * (-np.expm1(-rate * time))
    if family == "logistic":
        lower, upper, rate, midpoint = parameters
        exponent = np.clip(-rate * (time - midpoint), -50.0, 50.0)
        return lower + (upper - lower) / (1.0 + np.exp(exponent))
    if family == "gompertz":
        lower, amplitude, rate, midpoint = parameters
        exponent = np.clip(-rate * (time - midpoint), -50.0, 50.0)
        return lower + amplitude * np.exp(-np.exp(exponent))
    raise ValidationError(f"Unsupported nonlinear family {family!r}")


def _initial_and_bounds(
    family: str,
    values: np.ndarray,
    time: np.ndarray,
    initial_parameters: Mapping[str, float] | None,
) -> tuple[np.ndarray, tuple[np.ndarray, np.ndarray], dict[str, float]]:
    names = _PARAMETERS[family]
    spread = max(float(np.ptp(values)), 1.0)
    low_value = float(np.min(values) - 10.0 * spread)
    high_value = float(np.max(values) + 10.0 * spread)
    if family == "exponential":
        initial = [float(values.mean()), float(values[-1] - values[0]), 0.1]
        lower = [low_value, -20.0 * spread, -8.0]
        upper = [high_value, 20.0 * spread, 8.0]
    elif family == "saturating":
        initial = [float(values.min()), float(values.max() - values.min()), 1.0]
        lower = [low_value, -20.0 * spread, 1e-6]
        upper = [high_value, 20.0 * spread, 12.0]
    elif family == "logistic":
        initial = [float(values.min()), float(values.max()), 1.0, 0.0]
        lower = [low_value, low_value, 1e-6, float(np.min(time) - 8.0)]
        upper = [high_value, high_value, 12.0, float(np.max(time) + 8.0)]
    else:  # gompertz
        initial = [float(values.min()), float(values.max() - values.min()), 1.0, 0.0]
        lower = [low_value, -20.0 * spread, 1e-6, float(np.min(time) - 8.0)]
        upper = [high_value, 20.0 * spread, 12.0, float(np.max(time) + 8.0)]

    provided = dict(initial_parameters or {})
    unknown = sorted(set(provided) - set(names))
    missing = sorted(set(names) - set(provided)) if initial_parameters is not None else []
    if unknown:
        raise ValidationError(
            f"initial_parameters contains unknown {family} parameter(s): {unknown}; "
            f"available: {list(names)}"
        )
    if missing:
        raise ValidationError(
            f"initial_parameters must specify every {family} parameter; missing: {missing}"
        )
    if provided:
        initial = [float(provided[name]) for name in names]
    initial_array = np.asarray(initial, dtype=float)
    lower_array = np.asarray(lower, dtype=float)
    upper_array = np.asarray(upper, dtype=float)
    if not np.isfinite(initial_array).all():
        raise ValidationError("initial_parameters must contain finite numeric values")
    if (initial_array < lower_array).any() or (initial_array > upper_array).any():
        raise ValidationError("initial_parameters fall outside the supported family bounds")
    return (
        initial_array,
        (lower_array, upper_array),
        {name: float(value) for name, value in zip(names, initial_array)},
    )


def nonlinear_mixed_effects(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    metric: str | None = None,
    feature: str | None = None,
    layer: str | None = None,
    family: NonlinearFamily = "logistic",
    initial_parameters: Mapping[str, float] | None = None,
    max_iter: int = 200,
    tolerance: float = 1e-7,
    confidence: float = 0.95,
    require_convergence: bool = True,
    key_added: str = K.NONLINEAR_MIXED_EFFECTS,
    inplace: bool = True,
) -> NonlinearMixedEffectsResult:
    """Fit a named nonlinear trajectory with a subject random intercept.

    ``family`` is one of ``"exponential"``, ``"saturating"``,
    ``"logistic"`` or ``"gompertz"``. The time axis is centered and scaled
    internally for numerical stability, while the original numeric time is
    retained in ``observations``. Subject intercepts are updated by
    empirical-Bayes shrinkage around the nonlinear population curve. This is a
    controlled approximate nonlinear mixed-effects fit, not an arbitrary
    user-executable formula, exact likelihood, causal model or imputation path.

    Exactly one numeric ``metric`` or matrix ``feature`` is required. Every
    subject needs at least two states and at least three distinct time states
    are required for trajectory identification. Missing, duplicate or
    non-finite observations, rank-deficient Jacobians and failed convergence
    are rejected. ``initial_parameters`` can be supplied to make a difficult
    curve fit reproducible; omitted values use deterministic data-derived
    starts. The result stores fixed-parameter intervals, random-intercept and
    residual variances, population/conditional fits and convergence evidence.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError("nonlinear mixed-effects analysis requires a ThetaData or AnnData")
    if family not in _PARAMETERS:
        raise ValidationError(f"family must be one of {list(_PARAMETERS)}, got {family!r}")
    if isinstance(max_iter, bool) or not isinstance(max_iter, int) or max_iter < 1:
        raise ValidationError("max_iter must be a positive integer")
    if isinstance(tolerance, bool) or not math.isfinite(float(tolerance)) or tolerance <= 0:
        raise ValidationError("tolerance must be finite and strictly positive")
    if isinstance(confidence, bool) or not math.isfinite(float(confidence)):
        raise ValidationError("confidence must be finite and strictly between zero and one")
    confidence_value = float(confidence)
    if not 0 < confidence_value < 1:
        raise ValidationError("confidence must be finite and strictly between zero and one")
    key = str(key_added).strip()
    if not key:
        raise ValidationError("key_added cannot be empty")

    observations, value_label, source = _longitudinal_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        group=None,
    )
    if observations["time"].nunique() < 3:
        raise ValidationError("nonlinear trajectories require at least three distinct time states")
    values = observations["value"].to_numpy(dtype=float)
    raw_time = observations["time"].to_numpy(dtype=float)
    center = float(raw_time.mean())
    scale = float(raw_time.std(ddof=0))
    if not math.isfinite(scale) or scale <= 0:
        raise ValidationError("nonlinear trajectory time scale must be finite and positive")
    normalized_time = (raw_time - center) / scale
    if family == "saturating":
        model_time = normalized_time - float(normalized_time.min())
    else:
        model_time = normalized_time

    initial, bounds, initial_mapping = _initial_and_bounds(
        family, values, model_time, initial_parameters
    )
    subjects = observations["subject"].astype(str).to_numpy()
    subject_levels = pd.Index(pd.unique(subjects))
    subject_codes = subject_levels.get_indexer(subjects)
    counts = np.bincount(subject_codes, minlength=len(subject_levels)).astype(float)
    sigma2 = max(float(np.var(values)), np.finfo(float).eps)
    subject_means = np.asarray(
        pd.Series(values).groupby(subject_codes, sort=False).mean(), dtype=float
    )
    tau2 = max(float(np.var(subject_means)), np.finfo(float).eps)
    random_intercepts = np.zeros(len(values), dtype=float)
    theta = initial.copy()
    converged = False
    iterations = 0
    fit_status = ""
    objective = math.nan
    jacobian = np.empty((0, len(theta)), dtype=float)
    for iteration in range(1, max_iter + 1):
        adjusted = values - random_intercepts
        try:
            fit = least_squares(
                lambda parameters, target=adjusted: _curve(family, parameters, model_time) - target,
                theta,
                bounds=bounds,
                max_nfev=max(100, max_iter * 5),
                xtol=tolerance,
                ftol=tolerance,
                gtol=tolerance,
            )
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            raise ValidationError(f"nonlinear trajectory optimizer failed: {exc}") from exc
        theta_new = np.asarray(fit.x, dtype=float)
        population = _curve(family, theta_new, model_time)
        residual_without_random = values - population
        grouped_means = np.asarray(
            pd.Series(residual_without_random).groupby(subject_codes, sort=False).mean(),
            dtype=float,
        )
        conditional_residual = residual_without_random - grouped_means[subject_codes]
        denominator = max(int(values.size - len(theta_new) - len(subject_levels)), 1)
        sigma2_new = max(float(np.sum(conditional_residual**2) / denominator), np.finfo(float).eps)
        tau2_new = max(float(np.mean(grouped_means**2)), np.finfo(float).eps)
        shrink = tau2_new / (tau2_new + sigma2_new / counts)
        random_new = grouped_means[subject_codes] * shrink[subject_codes]
        delta = max(
            float(np.max(np.abs(theta_new - theta))),
            float(np.max(np.abs(random_new - random_intercepts))),
            abs(math.log(tau2_new) - math.log(tau2)),
            abs(math.log(sigma2_new) - math.log(sigma2)),
        )
        theta, random_intercepts = theta_new, random_new
        tau2, sigma2 = tau2_new, sigma2_new
        iterations = iteration
        fit_status = str(getattr(fit, "message", ""))
        objective = float(2.0 * fit.cost)
        jacobian = np.asarray(fit.jac, dtype=float)
        if bool(fit.success) and delta <= float(tolerance):
            converged = True
            break

    if require_convergence and not converged:
        detail = f" ({fit_status})" if fit_status else ""
        raise ValidationError(
            f"nonlinear mixed-effects optimizer did not converge after {iterations} iteration(s)"
            f"{detail}"
        )
    if not np.isfinite(theta).all() or not math.isfinite(tau2) or not math.isfinite(sigma2):
        raise ValidationError("nonlinear mixed-effects fit contains non-finite parameters")
    population = _curve(family, theta, model_time)
    conditional = population + random_intercepts
    residual = values - conditional
    if not np.isfinite(np.column_stack([population, conditional, residual])).all():
        raise ValidationError("nonlinear mixed-effects fitted values are non-finite")
    if sigma2 <= 0 or tau2 <= 0:
        raise ValidationError("nonlinear mixed-effects variance components must be positive")

    rank = int(np.linalg.matrix_rank(jacobian)) if jacobian.size else 0
    if rank != len(theta):
        raise ValidationError(
            f"nonlinear mixed-effects trajectory Jacobian is rank deficient: rank {rank} "
            f"for {len(theta)} parameters"
        )
    covariance = sigma2 * np.linalg.pinv(jacobian.T @ jacobian)
    standard_errors = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    quantile = float(norm.ppf(0.5 + confidence_value / 2.0))
    parameter_names = _PARAMETERS[family]
    z_values = np.divide(
        theta,
        standard_errors,
        out=np.zeros_like(theta),
        where=standard_errors > 0,
    )
    p_values = 2.0 * norm.sf(np.abs(z_values))
    coefficients = pd.DataFrame(
        {
            "estimate": theta,
            "std_error": standard_errors,
            "z_value": z_values,
            "p_value": p_values,
            "ci_lower": theta - quantile * standard_errors,
            "ci_upper": theta + quantile * standard_errors,
        },
        index=pd.Index(parameter_names, name="term"),
    )
    if not np.isfinite(coefficients.to_numpy(dtype=float)).all():
        raise ValidationError("nonlinear mixed-effects coefficient table is non-finite")
    variance_components = pd.DataFrame(
        {
            "estimate": [tau2, sigma2],
            "std_error": [0.0, 0.0],
            "kind": ["random_effect", "residual"],
        },
        index=pd.Index(["random_intercept_variance", "residual_variance"], name="component"),
    )
    observation_table = pd.DataFrame(
        {
            "subject": subjects,
            "time": raw_time,
            "observed": values,
            "population_fitted": population,
            "conditional_fitted": conditional,
            "random_intercept": random_intercepts,
            "residual": residual,
            "value_name": value_label,
            "source": source,
        },
        index=pd.Index(observations.index.astype(str), name="sample"),
    )
    diagnostics: dict[str, Any] = {
        "backend": "scipy.least_squares",
        "family": family,
        "trajectory_parameters": list(parameter_names),
        "initial_parameters": initial_mapping,
        "time_center": center,
        "time_scale": scale,
        "time_transform": "(time - center) / scale",
        "iterations": iterations,
        "max_iter": max_iter,
        "tolerance": float(tolerance),
        "converged": converged,
        "optimizer_message": fit_status,
        "objective": objective,
        "jacobian_rank": rank,
        "n_observations": len(values),
        "n_subjects": len(subject_levels),
        "confidence": confidence_value,
        "random_intercept": True,
        "inference": "local_jacobian_approximation_with_empirical_bayes_intercepts",
        "causal_interpretation": "associational_only",
        "missingness": "rejected_not_imputed",
    }
    result = NonlinearMixedEffectsResult(
        coefficients=coefficients,
        variance_components=variance_components,
        observations=observation_table,
        diagnostics=diagnostics,
    )
    if inplace:
        tdata.uns[key] = result.to_dict()
        tdata.record(
            "tl.nonlinear_mixed_effects",
            subject=subject,
            time=time,
            metric=metric,
            feature=feature,
            layer=layer,
            family=family,
            initial_parameters=initial_mapping,
            max_iter=max_iter,
            tolerance=float(tolerance),
            confidence=confidence_value,
            require_convergence=require_convergence,
            key_added=key,
            converged=converged,
            n_observations=len(values),
            n_subjects=len(subject_levels),
        )
    return result
