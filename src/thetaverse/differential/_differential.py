"""Differential abundance testing between sample groups."""

from __future__ import annotations

import warnings
from collections.abc import Iterator, Sequence
from typing import Any, Literal, cast

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.statistics import validate_sample_observations
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["differential_abundance", "benjamini_hochberg", "DA_METHODS"]

_logger = get_logger(__name__)

#: Testing methods accepted by :func:`differential_abundance`.
DA_METHODS: tuple[str, ...] = (
    "wilcoxon",
    "ttest",
    "welch",
    "kruskal",
    "clr_welch",
    "clr_ols",
    "nb_glm",
    "zinb_glm",
    "hurdle_glm",
    "hurdle_ztnb",
)


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg false discovery rate correction.

    Parameters
    ----------
    pvalues
        Raw p-values. NaNs are passed through untouched and excluded from the
        correction, so features that could not be tested do not inflate the
        count of tests.

    Returns
    -------
    numpy.ndarray
        Adjusted p-values (q-values), in the input order, each clipped to 1.

    Examples
    --------
    >>> import numpy as np
    >>> benjamini_hochberg(np.array([0.01, 0.02, 0.03, 0.04])).round(3).tolist()
    [0.04, 0.04, 0.04, 0.04]
    """
    values = np.asarray(pvalues, dtype=float)
    if np.isinf(values).any() or ((values < 0) | (values > 1)).any():
        raise ValidationError("p-values must be in [0, 1] or NaN")
    adjusted = np.full(values.shape, np.nan)

    finite = np.isfinite(values)
    if not finite.any():
        return adjusted

    subset = values[finite]
    n = subset.size
    order = np.argsort(subset)
    ranked = subset[order]

    scaled = ranked * n / np.arange(1, n + 1)
    # Enforce monotonicity from the largest p-value downwards.
    monotone = np.minimum.accumulate(scaled[::-1])[::-1]

    result = np.empty(n)
    result[order] = np.clip(monotone, 0.0, 1.0)
    adjusted[finite] = result
    return adjusted


def _effect_sizes(group_a: np.ndarray, group_b: np.ndarray) -> tuple[float, float, float, float]:
    """Return mean of A, mean of B, log2 fold change, and Cohen's d.

    A fold change is a ratio, so it is only meaningful for non-negative
    abundances. On signed data — CLR values, or a scaled matrix — the ratio is
    undefined and ``log2fc`` is returned as NaN rather than as a number that
    would look interpretable but is not. ``cohens_d``, a standardised
    difference, stays valid in both cases and is the effect size to read there.
    """
    mean_a = float(np.mean(group_a))
    mean_b = float(np.mean(group_b))

    if mean_a < 0 or mean_b < 0:
        log2fc = float("nan")
    else:
        # Guard the log against zero means using the smallest positive value seen.
        combined = np.concatenate([group_a, group_b])
        positive = combined[combined > 0]
        epsilon = float(positive.min() / 2.0) if positive.size else 1e-9
        log2fc = float(np.log2((mean_a + epsilon) / (mean_b + epsilon)))

    n_a, n_b = group_a.size, group_b.size
    var_a = float(np.var(group_a, ddof=1)) if n_a > 1 else 0.0
    var_b = float(np.var(group_b, ddof=1)) if n_b > 1 else 0.0
    denominator = n_a + n_b - 2
    pooled = (
        np.sqrt(((n_a - 1) * var_a + (n_b - 1) * var_b) / denominator) if denominator > 0 else 0.0
    )
    cohens_d = float((mean_a - mean_b) / pooled) if pooled > 0 else 0.0
    return mean_a, mean_b, log2fc, cohens_d


def _mean_difference_interval(a, b, *, method, alpha):
    """Unadjusted marginal t interval, not simultaneous FDR confidence bounds."""
    if method not in {"ttest", "welch", "clr_welch"}:
        return {}
    from scipy import stats

    low = high = float("nan")
    if min(len(a), len(b)) >= 2 and np.var(a) + np.var(b) > 0:
        fitted = stats.ttest_ind(a, b, equal_var=method == "ttest")
        interval = fitted.confidence_interval(confidence_level=1 - alpha)
        low, high = float(interval.low), float(interval.high)
    return {
        "mean_difference": float(np.mean(a) - np.mean(b)),
        "ci_low": low,
        "ci_high": high,
        "confidence_level": 1 - alpha,
        "n_a": len(a),
        "n_b": len(b),
    }


def _build_two_group_design(
    tdata: ThetaData,
    groups: pd.Series,
    group_a: object,
    group_b: object,
    covariates: Sequence[str],
) -> tuple[np.ndarray, np.ndarray]:
    """Build a deterministic two-group design with optional covariates.

    The first column is an intercept and the second is the group indicator
    (zero for ``group_a``, one for ``group_b``). Numeric covariates are kept on
    their original scale; categorical covariates use sorted treatment coding.
    Returning row positions keeps the design and CLR matrix aligned even when
    ``obs`` has a nontrivial index dtype.
    """
    selected = ((groups == group_a) | (groups == group_b)).to_numpy()
    positions = np.flatnonzero(selected)
    if positions.size == 0:  # pragma: no cover - group-size validation precedes this helper
        raise ValidationError("the model has no selected samples")
    selected_groups = groups.iloc[positions]
    columns = [np.ones(positions.size, dtype=float)]
    columns.append((selected_groups.to_numpy() == group_b).astype(float))

    for name in covariates:
        if name not in tdata.obs.columns:
            raise ValidationError(
                f"No covariate column {name!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        series = tdata.obs[name].iloc[positions]
        if series.isna().any():
            raise ValidationError(
                f"model covariate {name!r} contains missing values in the selected groups"
            )
        if pd.api.types.is_numeric_dtype(series):
            try:
                values = pd.to_numeric(series, errors="raise").to_numpy(dtype=float)
            except (TypeError, ValueError) as exc:
                raise ValidationError(
                    f"model covariate {name!r} could not be converted to numeric values"
                ) from exc
            if not np.isfinite(values).all():
                raise ValidationError(f"model covariate {name!r} must contain finite values")
            if np.allclose(values, values[0]):
                raise ValidationError(f"model covariate {name!r} is constant")
            columns.append(values)
            continue

        levels = sorted(pd.unique(series).tolist(), key=lambda level: str(level))
        if len(levels) < 2:
            raise ValidationError(f"model covariate {name!r} needs at least two levels")
        for level in levels[1:]:
            columns.append((series.to_numpy() == level).astype(float))

    design = np.column_stack(columns)
    rank = int(np.linalg.matrix_rank(design))
    if rank != design.shape[1]:
        raise ValidationError(
            "model design matrix is rank deficient; remove redundant or confounded covariates"
        )
    if design.shape[0] <= design.shape[1]:
        raise ValidationError(
            f"model needs more selected samples ({design.shape[0]}) than model parameters "
            f"({design.shape[1]})"
        )
    return positions, design


def _fit_nb_feature(
    response: np.ndarray,
    design: np.ndarray,
    offset: np.ndarray,
    dispersion: float,
    statsmodels: Any,
) -> tuple[float, float, float, str]:
    """Fit one Negative-Binomial GLM and return coefficient, statistic, p-value and status."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = statsmodels.GLM(
                response,
                design,
                family=statsmodels.families.NegativeBinomial(alpha=dispersion),
                offset=offset,
            )
            fit = model.fit()
        if not bool(getattr(fit, "converged", True)):
            return float("nan"), float("nan"), float("nan"), "not_converged"
        coefficient = float(fit.params[1])
        statistic = float(fit.tvalues[1])
        pvalue = float(fit.pvalues[1])
        if not np.isfinite([coefficient, statistic, pvalue]).all():
            return float("nan"), float("nan"), float("nan"), "non_finite_fit"
        return coefficient, statistic, pvalue, "ok"
    except (FloatingPointError, np.linalg.LinAlgError, TypeError, ValueError) as exc:
        return float("nan"), float("nan"), float("nan"), f"failed:{type(exc).__name__}"


def _fit_zinb_feature(
    response: np.ndarray,
    design: np.ndarray,
    offset: np.ndarray,
    statsmodels: Any,
) -> tuple[float, float, float, float, float, float, str]:
    """Fit one zero-inflated NB model and return count/inflation evidence.

    ``ZeroInflatedNegativeBinomialP`` orders parameters as inflation terms,
    count terms and the dispersion parameter. The count group coefficient is
    therefore at ``p + 1`` and the inflation group coefficient at ``1`` when
    both components use the same ``p``-column design.
    """
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = statsmodels.ZeroInflatedNegativeBinomialP(
                endog=response,
                exog=design,
                exog_infl=design,
                offset=offset,
                inflation="logit",
            )
            fit = model.fit(method="bfgs", maxiter=200, disp=0)
        converged_value = getattr(fit, "converged", None)
        if converged_value is None:
            mle_retvals = getattr(fit, "mle_retvals", {})
            converged_value = (
                mle_retvals.get("converged", False) if isinstance(mle_retvals, dict) else False
            )
        converged = bool(converged_value)
        if not converged:
            return (float("nan"),) * 6 + ("not_converged",)
        p = design.shape[1]
        inflation_index = 1
        count_index = p + 1
        count_coefficient = float(fit.params[count_index])
        count_statistic = float(fit.tvalues[count_index])
        count_pvalue = float(fit.pvalues[count_index])
        inflation_coefficient = float(fit.params[inflation_index])
        inflation_statistic = float(fit.tvalues[inflation_index])
        inflation_pvalue = float(fit.pvalues[inflation_index])
        values = np.asarray(
            [
                count_coefficient,
                count_statistic,
                count_pvalue,
                inflation_coefficient,
                inflation_statistic,
                inflation_pvalue,
            ],
            dtype=float,
        )
        if not np.isfinite(values).all():
            return (float("nan"),) * 6 + ("non_finite_fit",)
        return (
            count_coefficient,
            count_statistic,
            count_pvalue,
            inflation_coefficient,
            inflation_statistic,
            inflation_pvalue,
            "ok",
        )
    except (
        FloatingPointError,
        np.linalg.LinAlgError,
        OverflowError,
        TypeError,
        ValueError,
        ZeroDivisionError,
    ) as exc:
        return (float("nan"),) * 6 + (f"failed:{type(exc).__name__}",)


def _fit_hurdle_feature(
    response: np.ndarray,
    design: np.ndarray,
    offset: np.ndarray,
    dispersion: float,
    statsmodels: Any,
    scipy_stats: Any,
    truncate_positive: bool = False,
) -> tuple[float, float, float, float, float, float, float, float, str]:
    """Fit auditable presence and positive-count components for one feature.

    The first component is a binomial GLM over every selected sample. The
    second is a positive-count model over detected samples only. With
    ``truncate_positive=False`` it is a Negative-Binomial GLM; with
    ``truncate_positive=True`` it is a fixed-dispersion zero-truncated
    Negative-Binomial likelihood. Fisher's method combines the two
    independently reported component p-values.
    """
    missing = float("nan")
    presence_coefficient = missing
    presence_statistic = missing
    presence_pvalue = missing
    positive_coefficient = missing
    positive_statistic = missing
    positive_pvalue = missing

    presence = (response > 0).astype(float)
    if np.unique(presence).size < 2:
        status = "all_zero" if not bool(presence.any()) else "presence_constant"
        return (missing,) * 8 + (status,)

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            presence_fit = statsmodels.GLM(
                presence,
                design,
                family=statsmodels.families.Binomial(),
            ).fit()
        if not bool(getattr(presence_fit, "converged", True)):
            return (missing,) * 8 + ("presence_not_converged",)
        presence_coefficient = float(presence_fit.params[1])
        presence_statistic = float(presence_fit.tvalues[1])
        presence_pvalue = float(presence_fit.pvalues[1])
        if not np.isfinite([presence_coefficient, presence_statistic, presence_pvalue]).all():
            return (missing,) * 8 + ("presence_non_finite",)
    except Exception as exc:  # per-feature numerical failures belong in the audit table
        return (missing,) * 8 + (f"presence_failed:{type(exc).__name__}",)

    positive = presence.astype(bool)
    positive_design = design[positive]
    if positive_design.shape[0] <= positive_design.shape[1]:
        return (
            missing,
            missing,
            presence_coefficient,
            presence_statistic,
            presence_pvalue,
            missing,
            missing,
            missing,
            "positive_part_insufficient",
        )
    if int(np.linalg.matrix_rank(positive_design)) != positive_design.shape[1]:
        return (
            missing,
            missing,
            presence_coefficient,
            presence_statistic,
            presence_pvalue,
            missing,
            missing,
            missing,
            "positive_design_rank_deficient",
        )

    if truncate_positive:
        (
            positive_coefficient,
            positive_statistic,
            positive_pvalue,
            status,
        ) = _fit_zero_truncated_nb_positive(
            response[positive], positive_design, offset[positive], dispersion, scipy_stats
        )
    else:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                positive_fit = statsmodels.GLM(
                    response[positive],
                    positive_design,
                    family=statsmodels.families.NegativeBinomial(alpha=dispersion),
                    offset=offset[positive],
                ).fit()
            if not bool(getattr(positive_fit, "converged", True)):
                status = "positive_not_converged"
            else:
                positive_coefficient = float(positive_fit.params[1])
                positive_statistic = float(positive_fit.tvalues[1])
                positive_pvalue = float(positive_fit.pvalues[1])
                status = "ok"
        except Exception as exc:  # per-feature numerical failures belong in the audit table
            status = f"positive_failed:{type(exc).__name__}"

    if (
        status != "ok"
        or not np.isfinite([positive_coefficient, positive_statistic, positive_pvalue]).all()
    ):
        if status == "ok":
            status = "positive_non_finite"
        return (
            missing,
            missing,
            presence_coefficient,
            presence_statistic,
            presence_pvalue,
            missing,
            missing,
            missing,
            status,
        )

    component_pvalues = np.clip(
        np.asarray([presence_pvalue, positive_pvalue], dtype=float),
        np.finfo(float).tiny,
        1.0,
    )
    combined_statistic = float(-2.0 * np.log(component_pvalues).sum())
    combined_pvalue = float(scipy_stats.chi2.sf(combined_statistic, df=4))
    if not np.isfinite([combined_statistic, combined_pvalue]).all():
        return (
            missing,
            missing,
            presence_coefficient,
            presence_statistic,
            presence_pvalue,
            positive_coefficient,
            positive_statistic,
            positive_pvalue,
            "combined_non_finite",
        )
    return (
        combined_statistic,
        combined_pvalue,
        presence_coefficient,
        presence_statistic,
        presence_pvalue,
        positive_coefficient,
        positive_statistic,
        positive_pvalue,
        "ok",
    )


def _fit_zero_truncated_nb_positive(
    response: np.ndarray,
    design: np.ndarray,
    offset: np.ndarray,
    dispersion: float,
    scipy_stats: Any,
) -> tuple[float, float, float, str]:
    """Fit a fixed-dispersion zero-truncated NB regression for positive counts.

    The likelihood is the Negative-Binomial PMF conditional on ``Y > 0`` with
    ``mu = exp(design @ beta + offset)`` and variance ``mu + alpha * mu**2``.
    The returned standard error uses the observed numerical information matrix;
    it is deliberately local Wald evidence rather than a claim of exact
    small-sample inference.
    """
    from scipy.optimize import minimize
    from scipy.special import gammaln

    values = np.asarray(response, dtype=float)
    if values.size == 0 or (values <= 0).any() or not np.isfinite(values).all():
        return float("nan"), float("nan"), float("nan"), "positive_nonfinite"
    if not np.isfinite(design).all() or not np.isfinite(offset).all():
        return float("nan"), float("nan"), float("nan"), "positive_nonfinite"

    size = 1.0 / float(dispersion)
    log_size = float(np.log(size))
    target = np.log(np.maximum(values, 1.0)) - offset
    beta0, *_ = np.linalg.lstsq(design, target, rcond=None)
    beta0 = np.asarray(beta0, dtype=float)
    if beta0.shape != (design.shape[1],) or not np.isfinite(beta0).all():
        beta0 = np.zeros(design.shape[1], dtype=float)

    def objective_and_gradient(beta: np.ndarray) -> tuple[float, np.ndarray]:
        eta = np.clip(offset + design @ beta, -40.0, 40.0)
        mu = np.exp(eta)
        denominator = size + mu
        log_p_zero = size * (log_size - np.log(denominator))
        # expm1 is stable when a small mean makes P(Y=0) close to one.
        one_minus_p_zero = -np.expm1(np.minimum(log_p_zero, -1e-12))
        log_pmf = (
            gammaln(values + size)
            - gammaln(size)
            - gammaln(values + 1.0)
            + size * (log_size - np.log(denominator))
            + values * (eta - np.log(denominator))
        )
        log_likelihood = np.sum(log_pmf - np.log(one_minus_p_zero))
        p_zero = np.exp(log_p_zero)
        d_log_pmf = values - (values + size) * mu / denominator
        truncation_gradient = p_zero * size * mu / (denominator * one_minus_p_zero)
        score = d_log_pmf - truncation_gradient
        objective = float(-log_likelihood)
        gradient = -np.asarray(design.T @ score, dtype=float)
        if not np.isfinite(objective) or not np.isfinite(gradient).all():
            return 1e300, np.zeros_like(beta)
        return objective, gradient

    try:
        fit = minimize(
            lambda beta: objective_and_gradient(np.asarray(beta, dtype=float)),
            beta0,
            jac=True,
            method="L-BFGS-B",
            bounds=[(-30.0, 30.0)] * design.shape[1],
            options={"maxiter": 400, "ftol": 1e-10, "gtol": 1e-7},
        )
    except (FloatingPointError, np.linalg.LinAlgError, TypeError, ValueError, RuntimeError) as exc:
        return float("nan"), float("nan"), float("nan"), f"positive_failed:{type(exc).__name__}"
    beta = np.asarray(fit.x, dtype=float)
    if not bool(fit.success) or not np.isfinite(beta).all():
        return float("nan"), float("nan"), float("nan"), "positive_not_converged"

    # Central differences of the analytic score provide an observed
    # information matrix without depending on a private SciPy API.
    p = beta.size
    hessian = np.empty((p, p), dtype=float)
    for column in range(p):
        step = 1e-5 * (1.0 + abs(float(beta[column])))
        plus = beta.copy()
        minus = beta.copy()
        plus[column] += step
        minus[column] -= step
        grad_plus = objective_and_gradient(plus)[1]
        grad_minus = objective_and_gradient(minus)[1]
        hessian[:, column] = (grad_plus - grad_minus) / (2.0 * step)
    hessian = (hessian + hessian.T) / 2.0
    rank = int(np.linalg.matrix_rank(hessian))
    if rank != p or not np.isfinite(hessian).all():
        return float("nan"), float("nan"), float("nan"), "positive_information_rank_deficient"
    eigenvalues = np.linalg.eigvalsh(hessian)
    if not np.isfinite(eigenvalues).all() or float(eigenvalues.min()) <= 0:
        return (
            float("nan"),
            float("nan"),
            float("nan"),
            "positive_information_not_positive_definite",
        )
    covariance = np.linalg.pinv(hessian)
    standard_error = float(np.sqrt(max(float(covariance[1, 1]), 0.0)))
    if not np.isfinite(standard_error) or standard_error <= 0:
        return float("nan"), float("nan"), float("nan"), "positive_nonfinite_standard_error"
    statistic = float(beta[1] / standard_error)
    pvalue = float(2.0 * scipy_stats.norm.sf(abs(statistic)))
    if not np.isfinite([beta[1], statistic, pvalue]).all():
        return float("nan"), float("nan"), float("nan"), "positive_nonfinite"
    return float(beta[1]), statistic, pvalue, "ok"


def _iter_chunked_feature_values(
    tdata: ThetaData,
    layer: str | None,
    chunk_size: int,
) -> Iterator[tuple[pd.Index, np.ndarray | Any]]:
    """Yield numeric feature blocks without crossing sparse dense boundaries."""
    for block, _, _ in tdata.chunked_vars(chunk_size, layer=layer):
        if isinstance(tdata, SparseThetaData):
            yield block.columns, block.to_scipy()
            continue
        try:
            values = block.to_numpy(dtype=float, copy=False)
        except (TypeError, ValueError) as exc:
            raise ValidationError("differential_abundance requires a numeric matrix") from exc
        yield block.columns, values


def _finish_differential_result(rows: list[dict[str, object]], alpha: float) -> pd.DataFrame:
    """Apply the established global FDR and column ordering to feature rows."""
    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable", na_position="last")
    result = result.reset_index(drop=True)
    lead = ["feature", "statistic", "pvalue", "qvalue", "significant"]
    return result[lead + [c for c in result.columns if c not in lead]]


def _differential_abundance_chunked_basic(
    tdata: ThetaData,
    *,
    group_key: str,
    groups: pd.Series,
    levels: list,
    group_a: str | None,
    group_b: str | None,
    method: Literal["wilcoxon", "ttest", "welch", "kruskal"],
    layer: str | None,
    alpha: float,
    min_group_size: int,
    key_added: str,
    inplace: bool,
    chunk_size: int,
) -> pd.DataFrame:
    """Run feature-wise scipy tests over explicit feature blocks."""
    from scipy import stats

    if method == "kruskal":
        if len(levels) < 2:
            raise ValidationError("Kruskal-Wallis needs at least two groups")
        masks = {level: (groups == level).to_numpy() for level in levels}
        too_small = {
            str(level): int(mask.sum())
            for level, mask in masks.items()
            if mask.sum() < min_group_size
        }
        if too_small:
            raise ValidationError(
                f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
            )
        rows: list[dict[str, object]] = []
        for feature_index, block in _iter_chunked_feature_values(tdata, layer, chunk_size):
            for index, feature in enumerate(feature_index):
                values = (
                    block[:, index]
                    if isinstance(block, np.ndarray)
                    else np.asarray(block.getcol(index).toarray()).ravel()
                )
                samples = [values[mask] for mask in masks.values()]
                if all(np.allclose(sample, samples[0][0]) for sample in samples):
                    statistic, pvalue = np.nan, np.nan
                else:
                    statistic, pvalue = stats.kruskal(*samples)
                row: dict[str, object] = {
                    "feature": str(feature),
                    "statistic": float(statistic),
                    "pvalue": float(pvalue),
                }
                for level, mask in masks.items():
                    row[f"mean_{level}"] = float(values[mask].mean())
                rows.append(row)
        result = _finish_differential_result(rows, alpha)
        if inplace:
            tdata.uns[key_added] = result
            tdata.record(
                "tl.differential_abundance",
                method="kruskal",
                levels=[str(level) for level in levels],
                layer=layer,
                alpha=alpha,
                chunk_size=chunk_size,
                notes=f"{int(result['significant'].sum())}/{len(result)} significant",
            )
        return result

    if group_a is None or group_b is None:
        counts = groups.value_counts()
        if len(counts) < 2:
            raise ValidationError("Column has fewer than two levels; nothing to compare")
        ranked = counts.index.tolist()
        if group_a is None and group_b is None:
            group_a, group_b = ranked[0], ranked[1]
        elif group_a is None:
            remaining = [level for level in ranked if level != group_b]
            if not remaining:
                raise ValidationError("No level other than group_b to compare against")
            group_a = remaining[0]
        else:
            remaining = [level for level in ranked if level != group_a]
            if not remaining:
                raise ValidationError("No level other than group_a to compare against")
            group_b = remaining[0]
    assert group_a is not None and group_b is not None
    if group_a == group_b:
        raise ValidationError(
            f"group_a and group_b are both {group_a!r}; a group cannot be compared with itself"
        )
    for level in (group_a, group_b):
        if level not in levels:
            raise ValidationError(f"Level {level!r} not found in obs. Available: {levels}")
    mask_a = (groups == group_a).to_numpy()
    mask_b = (groups == group_b).to_numpy()
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if n_a < min_group_size or n_b < min_group_size:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); {group_a!r} has {n_a} "
            f"and {group_b!r} has {n_b}. Lower min_group_size to test anyway."
        )

    rows = []
    for feature_index, block in _iter_chunked_feature_values(tdata, layer, chunk_size):
        for index, feature in enumerate(feature_index):
            values = (
                block[:, index]
                if isinstance(block, np.ndarray)
                else np.asarray(block.getcol(index).toarray()).ravel()
            )
            a_values = values[mask_a]
            b_values = values[mask_b]
            if (
                np.allclose(a_values, a_values[0])
                and np.allclose(b_values, b_values[0])
                and np.isclose(a_values[0], b_values[0])
            ):
                statistic, pvalue = np.nan, np.nan
            elif method == "wilcoxon":
                statistic, pvalue = stats.mannwhitneyu(a_values, b_values, alternative="two-sided")
            else:
                statistic, pvalue = stats.ttest_ind(a_values, b_values, equal_var=method == "ttest")
            mean_a, mean_b, log2fc, cohens_d = _effect_sizes(a_values, b_values)
            rows.append(
                {
                    "feature": str(feature),
                    "statistic": float(statistic),
                    "pvalue": float(pvalue),
                    f"mean_{group_a}": mean_a,
                    f"mean_{group_b}": mean_b,
                    "log2_fold_change": log2fc,
                    "cohens_d": cohens_d,
                    f"prevalence_{group_a}": float((a_values > 0).mean()),
                    f"prevalence_{group_b}": float((b_values > 0).mean()),
                    **_mean_difference_interval(a_values, b_values, method=method, alpha=alpha),
                }
            )
    result = _finish_differential_result(rows, alpha)
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.differential_abundance",
            group_key=group_key,
            group_a=group_a,
            group_b=group_b,
            method=method,
            layer=layer,
            alpha=alpha,
            min_group_size=min_group_size,
            chunk_size=chunk_size,
            notes=f"{int(result['significant'].sum())}/{len(result)} significant at FDR < {alpha}",
        )
    return result


def differential_abundance(
    tdata: ThetaData,
    *,
    group_key: str,
    group_a: str | None = None,
    group_b: str | None = None,
    method: Literal[
        "wilcoxon",
        "ttest",
        "welch",
        "kruskal",
        "clr_welch",
        "clr_ols",
        "nb_glm",
        "zinb_glm",
        "hurdle_glm",
        "hurdle_ztnb",
    ] = "wilcoxon",
    layer: str | None = None,
    chunk_size: int | None = None,
    pseudocount: float | Literal["auto"] = "auto",
    covariates: Sequence[str] = (),
    dispersion: float = 1.0,
    alpha: float = 0.05,
    min_group_size: int = 3,
    key_added: str = K.DIFFERENTIAL_ABUNDANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Test each feature for a difference in abundance between sample groups.

    Parameters
    ----------
    tdata
        Source tdata. CLR-based methods test non-negative abundances after the
        documented transform; ``nb_glm`` instead requires the raw integer
        count layer and models library size with an offset.
    group_key
        Column in ``tdata.obs`` holding the grouping.
    group_a, group_b
        The two levels to compare. If omitted, the two most frequent levels are
        used for the two-sample methods. Ignored by ``kruskal``, which tests
        every level at once.
    method
        ``"wilcoxon"``
            Mann-Whitney U, rank-based and distribution-free. The default,
            because microbiome abundances are rarely normal.
        ``"ttest"``
            Student's t-test, equal variances assumed.
        ``"welch"``
            Welch's t-test, unequal variances allowed.
        ``"kruskal"``
            Kruskal-Wallis across three or more levels.
        ``"clr_welch"``
            Welch's t-test on feature-wise centred log-ratios (CLR). Zeros are
            replaced with ``pseudocount`` before the log transform. This is a
            transparent exploratory compositional contrast; it is not an
            implementation of ANCOM-BC, ALDEx2 or MaAsLin.
        ``"clr_ols"``
            Feature-wise CLR followed by ordinary least squares with an
            intercept, a two-level group indicator and optional ``covariates``.
            Numeric covariates are kept on their original scale and categorical
            covariates use deterministic treatment coding. The group coefficient
            is tested with a residual t statistic. This is an auditable,
            dependency-light covariate adjustment; it is not a replacement for
            count-aware ANCOM-BC, ALDEx2 or MaAsLin models.
        ``"nb_glm"``
            A Negative-Binomial GLM on integer counts with a log library-size
            offset. The same deterministic group/covariate design is used as
            ``"clr_ols"``. The GLM family dispersion is fixed by
            ``dispersion``; this is a transparent count-aware screening model,
            not a replacement for bias-corrected ANCOM-BC, ALDEx2 or MaAsLin.
        ``"zinb_glm"``
            A zero-inflated Negative-Binomial model with the same deterministic
            count and covariate design, a log library-size offset and per-feature
            fit-status evidence. The model estimates its own dispersion and
            requires the optional ``longitudinal`` extra; it is exploratory and
            not a replacement for bias-corrected compositional methods.
        ``"hurdle_glm"``
            A two-part screen comprising a binomial presence/absence GLM and a
            Negative-Binomial GLM among detected samples. Fisher's method
            combines the component p-values while both remain visible. The
            positive component uses a conditional NB model, not a complete
            zero-truncated likelihood, so this remains an exploratory screen.
        ``"hurdle_ztnb"``
            A two-part screen whose positive component is a fixed-dispersion
            zero-truncated Negative-Binomial likelihood. The presence and
            positive evidence remain separate and are combined with Fisher's
            method; positive-part uncertainty is local Wald evidence.
    layer
        Matrix to test. Defaults to ``X``.
    chunk_size
        Optional maximum number of features processed per block. Currently
        supported for ``wilcoxon``, ``ttest``, ``welch`` and ``kruskal``;
        compositional CLR methods retain their row-wise whole-table boundary.
    pseudocount
        Offset for ``"clr_welch"`` and ``"clr_ols"``. ``"auto"`` uses half the smallest
        positive value in the selected matrix, matching :func:`pp.clr`.
        Passing this for another method is rejected rather than silently
        ignored.
    covariates
        Optional ``obs`` columns included in the ``"clr_ols"``, ``"nb_glm"``,
        ``"zinb_glm"``, ``"hurdle_glm"`` or ``"hurdle_ztnb"``
        design. Missing, non-finite, constant or rank-confounded columns are
        rejected. Passing covariates to another method is rejected rather than
        silently ignored.
    dispersion
        Positive fixed Negative-Binomial variance parameter for ``"nb_glm"``
        and the positive component of ``"hurdle_glm"``/``"hurdle_ztnb"``. It is not used by
        other methods and must remain at its default there; ``zinb_glm``
        estimates its own dispersion.
    alpha
        FDR threshold used to populate the ``significant`` column.
    min_group_size
        Minimum samples per group required to run a test at all.
    key_added
        Key in ``tdata.uns`` for the result table.
    inplace
        Store the table on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        One row per feature, sorted by adjusted p-value, with columns
        ``feature``, ``statistic``, ``pvalue``, ``qvalue``, ``significant``,
        ``mean_<group_a>``, ``mean_<group_b>``, ``log2_fold_change``,
        ``cohens_d``, ``prevalence_<group_a>`` and ``prevalence_<group_b>``.
        CLR methods also include ``clr_mean_difference``; ``clr_ols`` adds the
        covariate-adjusted ``clr_group_coefficient``. ``nb_glm`` and ``zinb_glm``
        add the count-model ``group_coefficient``, ``model_log2_fold_change`` and
        ``incidence_rate_ratio`` plus a ``fit_status`` audit column. ``zinb_glm``
        additionally reports inflation-component coefficient/statistic/p-value.
        ``hurdle_glm`` reports presence and positive-count component
        coefficients/statistics/p-values; its main p-value is their Fisher
        combination and ``fit_status`` records untestable features.
        ``hurdle_ztnb`` has the same evidence columns but uses a formal
        fixed-dispersion zero-truncated Negative-Binomial positive component.
        For ``kruskal``,
        group-specific columns are replaced by a per-level mean for each level.

    Raises
    ------
    ValidationError
        If ``group_key`` is absent, the method is unknown, or a group is too
        small.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.differential import differential_abundance
    >>> X = pd.DataFrame({"up": [1, 1, 1, 9, 9, 9], "flat": [5] * 6},
    ...                  index=[f"s{i}" for i in range(6)])
    >>> obs = pd.DataFrame({"g": ["a"] * 3 + ["b"] * 3}, index=X.index)
    >>> result = differential_abundance(ThetaData(X, obs=obs), group_key="g",
    ...                                 inplace=False)
    >>> result.iloc[0]["feature"]
    'up'
    """
    from scipy import stats

    validate_sample_observations(tdata)
    if method not in DA_METHODS:
        raise ValidationError(f"Unknown method {method!r}. Available: {list(DA_METHODS)}")
    if method not in {"clr_welch", "clr_ols"} and pseudocount != "auto":
        raise ValidationError("pseudocount is only valid with method='clr_welch' or 'clr_ols'")
    if covariates is None:
        covariate_names: tuple[str, ...] = ()
    elif isinstance(covariates, str):
        covariate_names = (covariates.strip(),)
    else:
        covariate_names = tuple(str(name).strip() for name in covariates)
    if any(not name for name in covariate_names):
        raise ValidationError("covariates must contain non-empty column names")
    if len(set(covariate_names)) != len(covariate_names):
        raise ValidationError("covariates must not contain duplicate column names")
    if (
        method
        not in {
            "clr_ols",
            "nb_glm",
            "zinb_glm",
            "hurdle_glm",
            "hurdle_ztnb",
        }
        and covariate_names
    ):
        raise ValidationError(
            "covariates is only valid with method='clr_ols', 'nb_glm', 'zinb_glm' or "
            "'hurdle_glm' or 'hurdle_ztnb'"
        )
    if method not in {"nb_glm", "hurdle_glm", "hurdle_ztnb"} and dispersion != 1.0:
        raise ValidationError(
            "dispersion is only valid with method='nb_glm', 'hurdle_glm' or 'hurdle_ztnb'"
        )
    if method in {"nb_glm", "hurdle_glm", "hurdle_ztnb"}:
        if isinstance(dispersion, bool):
            raise ValidationError("dispersion must be a positive finite number")
        try:
            dispersion = float(dispersion)
        except (TypeError, ValueError) as exc:
            raise ValidationError("dispersion must be a positive finite number") from exc
        if not np.isfinite(dispersion) or dispersion <= 0:
            raise ValidationError("dispersion must be a positive finite number")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        chunked_methods = {"wilcoxon", "ttest", "welch", "kruskal"}
        if method not in chunked_methods:
            raise ValidationError(
                f"chunk_size is currently supported only for methods: {sorted(chunked_methods)}"
            )
        groups = tdata.obs[group_key]
        levels = groups.dropna().unique().tolist()
        basic_method = cast(Literal["wilcoxon", "ttest", "welch", "kruskal"], method)
        return _differential_abundance_chunked_basic(
            tdata,
            group_key=group_key,
            groups=groups,
            levels=levels,
            group_a=group_a,
            group_b=group_b,
            method=basic_method,
            layer=layer,
            alpha=alpha,
            min_group_size=min_group_size,
            key_added=key_added,
            inplace=inplace,
            chunk_size=size,
        )

    sparse_matrix = None
    frame = None
    raw_values: np.ndarray | None = None
    abundance_values: np.ndarray | None = None
    feature_index: pd.Index
    if isinstance(tdata, SparseThetaData) and method not in {"clr_welch", "clr_ols"}:
        sparse_matrix = tdata.to_scipy(layer)
        feature_index = tdata.var_names
    else:
        frame = tdata.get_matrix(layer)
        raw_values = frame.to_numpy(dtype=float)
        abundance_values = raw_values
        feature_index = frame.columns
    offset: float | None = None
    if method in {"clr_welch", "clr_ols"}:
        assert raw_values is not None and frame is not None
        if not np.isfinite(raw_values).all():
            raise ValidationError("CLR-based differential abundance requires finite abundances")
        if (raw_values < 0).any():
            raise ValidationError(
                "CLR-based differential abundance requires non-negative abundances"
            )
        if pseudocount == "auto":
            positive = raw_values[raw_values > 0]
            offset = float(positive.min() / 2.0) if positive.size else 1e-6
        else:
            try:
                offset = float(pseudocount)
            except (TypeError, ValueError) as exc:
                raise ValidationError(
                    f"pseudocount must be a non-negative number or 'auto', got {pseudocount!r}"
                ) from exc
            if not np.isfinite(offset) or offset < 0:
                raise ValidationError(
                    f"pseudocount must be a non-negative finite number, got {pseudocount!r}"
                )
        from .._accel import clr_rows

        try:
            transformed = clr_rows(raw_values, pseudocount=offset)
        except ValueError as exc:
            raise ValidationError(
                f"CLR-based differential abundance could not compute CLR values: {exc}"
            ) from exc
        frame = pd.DataFrame(transformed, index=frame.index, columns=frame.columns)
        # Downstream feature-wise tests and effect columns must use the CLR
        # values, not the original abundance table retained for validation.
        raw_values = transformed
    elif method in {"nb_glm", "zinb_glm", "hurdle_glm", "hurdle_ztnb"}:
        if sparse_matrix is not None:
            raw_data = sparse_matrix.data
            finite = np.isfinite(raw_data).all()
            non_negative = not raw_data.size or bool((raw_data >= 0).all())
            integer_like = np.allclose(raw_data, np.round(raw_data))
        else:
            assert raw_values is not None
            finite = np.isfinite(raw_values).all()
            non_negative = not (raw_values < 0).any()
            integer_like = np.allclose(raw_values, np.round(raw_values))
        if not finite:
            raise ValidationError(f"{method} requires finite counts")
        if not non_negative:
            raise ValidationError(f"{method} requires non-negative counts")
        if not integer_like:
            raise ValidationError(
                f"{method} requires integer-like counts; use the raw count layer instead of "
                "relative or CLR values"
            )
    groups = tdata.obs[group_key]
    levels = groups.dropna().unique().tolist()

    if method == "kruskal":
        if sparse_matrix is not None:
            assert isinstance(tdata, SparseThetaData)
            return _kruskal_sparse(
                tdata,
                sparse_matrix,
                groups,
                levels,
                alpha,
                min_group_size,
                key_added,
                inplace,
                layer,
            )
        assert frame is not None
        return _kruskal_all(
            tdata, frame, groups, levels, alpha, min_group_size, key_added, inplace, layer
        )

    if group_a is None or group_b is None:
        counts = groups.value_counts()
        if len(counts) < 2:
            raise ValidationError(
                f"Column {group_key!r} has fewer than two levels; nothing to compare"
            )
        # Fill in only the missing side, and never pick the level the caller
        # already named — otherwise supplying just group_a can select it again
        # as group_b and silently produce a self-comparison.
        ranked = counts.index.tolist()
        if group_a is None and group_b is None:
            group_a, group_b = ranked[0], ranked[1]
        elif group_a is None:
            remaining = [lvl for lvl in ranked if lvl != group_b]
            if not remaining:
                raise ValidationError(
                    f"Column {group_key!r} has no level other than {group_b!r} to compare against"
                )
            group_a = remaining[0]
        else:
            remaining = [lvl for lvl in ranked if lvl != group_a]
            if not remaining:
                raise ValidationError(
                    f"Column {group_key!r} has no level other than {group_a!r} to compare against"
                )
            group_b = remaining[0]
        _logger.info("differential_abundance: comparing %r vs %r", group_a, group_b)

    if group_a == group_b:
        raise ValidationError(
            f"group_a and group_b are both {group_a!r}; a group cannot be compared with itself"
        )

    for level in (group_a, group_b):
        if level not in levels:
            raise ValidationError(
                f"Level {level!r} not found in obs[{group_key!r}]. Available: {levels}"
            )

    mask_a = (groups == group_a).to_numpy()
    mask_b = (groups == group_b).to_numpy()
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if n_a < min_group_size or n_b < min_group_size:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); {group_a!r} has {n_a} "
            f"and {group_b!r} has {n_b}. Lower min_group_size to test anyway."
        )

    ols_positions: np.ndarray | None = None
    ols_design: np.ndarray | None = None
    ols_xtx_inv: np.ndarray | None = None
    if method in {"clr_ols", "nb_glm", "zinb_glm", "hurdle_glm", "hurdle_ztnb"}:
        ols_positions, ols_design = _build_two_group_design(
            tdata, groups, group_a, group_b, covariate_names
        )
    if method == "clr_ols":
        assert ols_design is not None
        ols_xtx_inv = np.linalg.inv(ols_design.T @ ols_design)
    nb_backend: Any | None = None
    nb_offset: np.ndarray | None = None
    if method in {"nb_glm", "zinb_glm", "hurdle_glm", "hurdle_ztnb"}:
        assert ols_positions is not None and ols_design is not None
        if method in {"nb_glm", "hurdle_glm", "hurdle_ztnb"}:
            nb_backend = require(
                "statsmodels.api",
                purpose=(
                    "to fit two-part hurdle differential-abundance GLMs"
                    if method in {"hurdle_glm", "hurdle_ztnb"}
                    else "to fit Negative-Binomial differential-abundance GLMs"
                ),
            )
        else:
            nb_backend = require(
                "statsmodels.discrete.count_model",
                purpose="to fit zero-inflated Negative-Binomial differential-abundance GLMs",
            )
        if sparse_matrix is not None:
            depths = np.asarray(sparse_matrix.sum(axis=1)).ravel()[ols_positions]
        else:
            assert raw_values is not None
            depths = raw_values.sum(axis=1)[ols_positions]
        if (depths <= 0).any() or not np.isfinite(depths).all():
            raise ValidationError(
                f"{method} requires positive finite library sizes in selected groups"
            )
        nb_offset = np.log(depths)

    rows = []
    for index, feature in enumerate(feature_index):
        if sparse_matrix is not None:
            feature_values = np.asarray(sparse_matrix.getcol(index).toarray()).ravel()
        else:
            assert raw_values is not None
            feature_values = raw_values[:, index]
        a_values = feature_values[mask_a]
        b_values = feature_values[mask_b]
        group_coefficient = float("nan")
        model_log2fc = float("nan")
        incidence_rate_ratio = float("nan")
        inflation_coefficient = float("nan")
        inflation_statistic = float("nan")
        inflation_pvalue = float("nan")
        presence_coefficient = float("nan")
        presence_statistic = float("nan")
        presence_pvalue = float("nan")
        positive_coefficient = float("nan")
        positive_statistic = float("nan")
        positive_pvalue = float("nan")
        fit_status = "not_fitted"

        # A feature that is constant everywhere carries no signal, and both
        # scipy tests would either warn or return a meaningless statistic.
        if method in {"hurdle_glm", "hurdle_ztnb"}:
            assert ols_positions is not None and ols_design is not None
            assert nb_backend is not None and nb_offset is not None
            (
                statistic,
                pvalue,
                presence_coefficient,
                presence_statistic,
                presence_pvalue,
                positive_coefficient,
                positive_statistic,
                positive_pvalue,
                fit_status,
            ) = _fit_hurdle_feature(
                feature_values[ols_positions],
                ols_design,
                nb_offset,
                dispersion,
                nb_backend,
                stats,
                truncate_positive=method == "hurdle_ztnb",
            )
            group_coefficient = positive_coefficient
            if np.isfinite(group_coefficient):
                model_log2fc = float(group_coefficient / np.log(2.0))
                incidence_rate_ratio = float(np.exp(group_coefficient))
        elif (
            np.allclose(a_values, a_values[0])
            and np.allclose(b_values, b_values[0])
            and np.isclose(a_values[0], b_values[0])
        ):
            statistic, pvalue = np.nan, np.nan
        elif method == "wilcoxon":
            statistic, pvalue = stats.mannwhitneyu(a_values, b_values, alternative="two-sided")
        elif method == "ttest":
            statistic, pvalue = stats.ttest_ind(a_values, b_values, equal_var=True)
        elif method in {"welch", "clr_welch"}:
            statistic, pvalue = stats.ttest_ind(a_values, b_values, equal_var=False)
        elif method == "clr_ols":
            assert ols_positions is not None and ols_design is not None and ols_xtx_inv is not None
            response = feature_values[ols_positions]
            coefficients, _, _, _ = np.linalg.lstsq(ols_design, response, rcond=None)
            group_coefficient = float(coefficients[1])
            residuals = response - ols_design @ coefficients
            degrees_of_freedom = ols_design.shape[0] - ols_design.shape[1]
            residual_variance = float(np.dot(residuals, residuals) / degrees_of_freedom)
            standard_error = float(np.sqrt(max(0.0, residual_variance * ols_xtx_inv[1, 1])))
            if standard_error == 0.0:
                statistic, pvalue = np.nan, np.nan
            else:
                statistic = float(coefficients[1] / standard_error)
                pvalue = float(2.0 * stats.t.sf(abs(statistic), degrees_of_freedom))
        elif method == "nb_glm":
            assert ols_positions is not None and ols_design is not None
            assert nb_backend is not None and nb_offset is not None
            response = feature_values[ols_positions]
            group_coefficient, statistic, pvalue, fit_status = _fit_nb_feature(
                response, ols_design, nb_offset, dispersion, nb_backend
            )
            if np.isfinite(group_coefficient):
                model_log2fc = float(group_coefficient / np.log(2.0))
                incidence_rate_ratio = float(np.exp(group_coefficient))
        else:  # zinb_glm
            assert ols_positions is not None and ols_design is not None
            assert nb_backend is not None and nb_offset is not None
            (
                group_coefficient,
                statistic,
                pvalue,
                inflation_coefficient,
                inflation_statistic,
                inflation_pvalue,
                fit_status,
            ) = _fit_zinb_feature(feature_values[ols_positions], ols_design, nb_offset, nb_backend)
            if np.isfinite(group_coefficient):
                model_log2fc = float(group_coefficient / np.log(2.0))
                incidence_rate_ratio = float(np.exp(group_coefficient))

        mean_a, mean_b, log2fc, cohens_d = _effect_sizes(a_values, b_values)
        # Prevalence is a detection property of the original abundance table,
        # not of the centred CLR coordinates (which are routinely negative).
        prevalence_values = feature_values
        if method in {"clr_welch", "clr_ols"}:
            assert abundance_values is not None
            prevalence_values = abundance_values[:, index]
        row = {
            "feature": str(feature),
            "statistic": float(statistic),
            "pvalue": float(pvalue),
            f"mean_{group_a}": mean_a,
            f"mean_{group_b}": mean_b,
            "log2_fold_change": log2fc,
            "cohens_d": cohens_d,
            f"prevalence_{group_a}": float((prevalence_values[mask_a] > 0).mean()),
            f"prevalence_{group_b}": float((prevalence_values[mask_b] > 0).mean()),
        }
        if method in {"clr_welch", "clr_ols"}:
            row["clr_mean_difference"] = float(mean_a - mean_b)
        row.update(_mean_difference_interval(a_values, b_values, method=method, alpha=alpha))
        if method == "clr_ols":
            row["clr_group_coefficient"] = group_coefficient
        if method == "nb_glm":
            row["group_coefficient"] = group_coefficient
            row["model_log2_fold_change"] = model_log2fc
            row["incidence_rate_ratio"] = incidence_rate_ratio
            row["fit_status"] = fit_status
        if method == "zinb_glm":
            row["group_coefficient"] = group_coefficient
            row["model_log2_fold_change"] = model_log2fc
            row["incidence_rate_ratio"] = incidence_rate_ratio
            row["inflation_coefficient"] = inflation_coefficient
            row["inflation_statistic"] = inflation_statistic
            row["inflation_pvalue"] = inflation_pvalue
            row["fit_status"] = fit_status
        if method in {"hurdle_glm", "hurdle_ztnb"}:
            row["group_coefficient"] = group_coefficient
            row["model_log2_fold_change"] = model_log2fc
            row["incidence_rate_ratio"] = incidence_rate_ratio
            row["presence_coefficient"] = presence_coefficient
            row["presence_statistic"] = presence_statistic
            row["presence_pvalue"] = presence_pvalue
            row["positive_coefficient"] = positive_coefficient
            row["positive_statistic"] = positive_statistic
            row["positive_pvalue"] = positive_pvalue
            row["positive_model"] = (
                "zero_truncated_negative_binomial"
                if method == "hurdle_ztnb"
                else "conditional_negative_binomial"
            )
            row["fit_status"] = fit_status
        rows.append(row)

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable", na_position="last")
    result = result.reset_index(drop=True)

    # Put the inference columns first; effect sizes read as supporting detail.
    lead = ["feature", "statistic", "pvalue", "qvalue", "significant"]
    result = result[lead + [c for c in result.columns if c not in lead]]

    n_significant = int(result["significant"].sum())
    _logger.info(
        "differential_abundance: %d/%d feature(s) significant at FDR < %g",
        n_significant,
        len(result),
        alpha,
    )

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.differential_abundance",
            group_key=group_key,
            group_a=group_a,
            group_b=group_b,
            method=method,
            layer=layer,
            pseudocount=offset,
            covariates=list(covariate_names),
            dispersion=dispersion if method in {"nb_glm", "hurdle_glm", "hurdle_ztnb"} else None,
            alpha=alpha,
            notes=(
                f"{n_significant}/{len(result)} significant at FDR < {alpha}"
                + (
                    f"; {int((result['fit_status'] != 'ok').sum())} model fit issue(s)"
                    if method in {"nb_glm", "zinb_glm", "hurdle_glm", "hurdle_ztnb"}
                    else ""
                )
            ),
        )
    return result


def _kruskal_sparse(
    tdata: SparseThetaData,
    matrix: Any,
    groups: pd.Series,
    levels: list,
    alpha: float,
    min_group_size: int,
    key_added: str,
    inplace: bool,
    layer: str | None,
) -> pd.DataFrame:
    """Kruskal-Wallis test of sparse features, reading one column at a time."""
    from scipy import stats

    if len(levels) < 2:
        raise ValidationError("Kruskal-Wallis needs at least two groups")

    masks = {level: (groups == level).to_numpy() for level in levels}
    too_small = {str(k): int(m.sum()) for k, m in masks.items() if m.sum() < min_group_size}
    if too_small:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
        )

    rows = []
    for index, feature in enumerate(tdata.var_names):
        values = np.asarray(matrix.getcol(index).toarray()).ravel()
        samples = [values[mask] for mask in masks.values()]
        if all(np.allclose(sample, samples[0][0]) for sample in samples):
            statistic, pvalue = np.nan, np.nan
        else:
            statistic, pvalue = stats.kruskal(*samples)
        row: dict[str, object] = {
            "feature": str(feature),
            "statistic": float(statistic),
            "pvalue": float(pvalue),
        }
        for level, mask in masks.items():
            row[f"mean_{level}"] = float(values[mask].mean())
        rows.append(row)

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable", na_position="last")
    result = result.reset_index(drop=True)
    lead = ["feature", "statistic", "pvalue", "qvalue", "significant"]
    result = result[lead + [c for c in result.columns if c not in lead]]

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.differential_abundance",
            method="kruskal",
            levels=[str(level) for level in levels],
            layer=layer,
            alpha=alpha,
            notes=f"{int(result['significant'].sum())}/{len(result)} significant",
        )
    return result


def _kruskal_all(
    tdata: ThetaData,
    frame: pd.DataFrame,
    groups: pd.Series,
    levels: list,
    alpha: float,
    min_group_size: int,
    key_added: str,
    inplace: bool,
    layer: str | None,
) -> pd.DataFrame:
    """Kruskal-Wallis test of each feature across every group level."""
    from scipy import stats

    if len(levels) < 2:
        raise ValidationError("Kruskal-Wallis needs at least two groups")

    masks = {level: (groups == level).to_numpy() for level in levels}
    too_small = {str(k): int(m.sum()) for k, m in masks.items() if m.sum() < min_group_size}
    if too_small:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
        )

    values = frame.to_numpy(dtype=float)
    rows = []
    for index, feature in enumerate(frame.columns):
        samples = [values[mask, index] for mask in masks.values()]
        if all(np.allclose(s, samples[0][0]) for s in samples):
            statistic, pvalue = np.nan, np.nan
        else:
            statistic, pvalue = stats.kruskal(*samples)
        row: dict[str, object] = {
            "feature": str(feature),
            "statistic": float(statistic),
            "pvalue": float(pvalue),
        }
        for level, mask in masks.items():
            row[f"mean_{level}"] = float(values[mask, index].mean())
        rows.append(row)

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable", na_position="last")
    result = result.reset_index(drop=True)
    lead = ["feature", "statistic", "pvalue", "qvalue", "significant"]
    result = result[lead + [c for c in result.columns if c not in lead]]

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.differential_abundance",
            method="kruskal",
            levels=[str(level) for level in levels],
            layer=layer,
            alpha=alpha,
            notes=f"{int(result['significant'].sum())}/{len(result)} significant",
        )
    return result
