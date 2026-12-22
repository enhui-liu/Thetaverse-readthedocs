"""ANCOM compositional differential-abundance testing.

This module implements the original Analysis of Composition of Microbiomes
(ANCOM) W-statistic boundary. It deliberately exposes the pseudocount and
multiple-testing decisions instead of hiding zero handling behind a generic
differential-abundance switch. The implementation is kept in ThetaVerse so a
result can be replayed and inspected without an external SDK; an optional
independent implementation remains a reference in tests.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ._differential import benjamini_hochberg

__all__ = ["ancom", "ANCOM_P_ADJUST", "ANCOM_SIG_TESTS"]

_logger = get_logger(__name__)

ANCOM_P_ADJUST: tuple[str | None, ...] = ("holm", "bh", None)
ANCOM_SIG_TESTS: tuple[str, ...] = ("f_oneway", "kruskal")


def _validate_probability(value: float, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float)):
        raise ValidationError(f"{name} must be a finite number in (0, 1)")
    result = float(value)
    if not np.isfinite(result) or not 0 < result < 1:
        raise ValidationError(f"{name} must be a finite number in (0, 1)")
    return result


def _holm(values: np.ndarray) -> np.ndarray:
    """Holm-Bonferroni correction for one feature's pairwise tests."""
    result = np.full(values.shape, np.nan, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return result
    subset = values[finite]
    order = np.argsort(subset, kind="stable")
    ranked = subset[order]
    adjusted = np.maximum.accumulate(
        (ranked * (ranked.size - np.arange(ranked.size))).astype(float)
    )
    # The cumulative maximum above is evaluated in ascending order, which is
    # the Holm step-down sequence; clipping keeps round-off at one harmless.
    adjusted = np.clip(adjusted, 0.0, 1.0)
    restored = np.empty_like(subset)
    restored[order] = adjusted
    result[finite] = restored
    return result


def _adjust_row(values: np.ndarray, method: str | None) -> np.ndarray:
    if method is None:
        return values.copy()
    if method == "bh":
        return benjamini_hochberg(values)
    if method == "holm":
        return _holm(values)
    raise ValidationError(
        f"Unknown ANCOM p_adjust method {method!r}; available: {list(ANCOM_P_ADJUST)}"
    )


def _pairwise_pvalues(
    matrix: np.ndarray,
    labels: np.ndarray,
    n_groups: int,
    sig_test: str,
) -> np.ndarray:
    """Return the symmetric raw pairwise log-ratio p-value matrix."""
    from scipy import stats

    log_matrix = np.log(matrix)
    grouped = [log_matrix[labels == index] for index in range(n_groups)]
    n_features = matrix.shape[1]
    pvalues = np.ones((n_features, n_features), dtype=float)
    for left in range(n_features - 1):
        # Compute each feature-vs-right ratio one at a time. This uses bounded
        # temporary memory and makes the degenerate/constant behavior explicit.
        for right in range(left + 1, n_features):
            samples = [group[:, left] - group[:, right] for group in grouped]
            if all(np.allclose(sample, sample[0]) for sample in samples):
                pvalue = 1.0
            elif sig_test == "f_oneway":
                pvalue = float(stats.f_oneway(*samples).pvalue)
            else:
                pvalue = float(stats.kruskal(*samples).pvalue)
            pvalues[left, right] = pvalues[right, left] = pvalue if np.isfinite(pvalue) else 1.0
    return pvalues


def _percentiles(
    matrix: np.ndarray,
    labels: np.ndarray,
    groups: list[object],
    values: Sequence[float],
    features: pd.Index,
) -> pd.DataFrame:
    columns: list[tuple[float, object]] = []
    blocks: list[np.ndarray] = []
    for group_index, group in enumerate(groups):
        subset = matrix[labels == group_index]
        for percentile in values:
            columns.append((float(percentile), group))
            blocks.append(np.percentile(subset, float(percentile), axis=0))
    index = pd.MultiIndex.from_tuples(columns, names=["Percentile", "Group"])
    return pd.DataFrame(np.asarray(blocks).T, index=features, columns=index)


def ancom(
    tdata: ThetaData,
    *,
    group_key: str,
    layer: str | None = None,
    pseudocount: float | Literal["auto"] = "auto",
    alpha: float = 0.05,
    tau: float = 0.02,
    theta: float = 0.1,
    p_adjust: Literal["holm", "bh"] | None = "holm",
    sig_test: Literal["f_oneway", "kruskal"] = "f_oneway",
    percentiles: Sequence[float] = (0.0, 25.0, 50.0, 75.0, 100.0),
    min_group_size: int = 2,
    key_added: str = K.ANCOM,
    inplace: bool = True,
) -> pd.DataFrame:
    """Run the ANCOM W-statistic on a ``ThetaData``.

    ANCOM tests every pairwise log-ratio between features across all groups.
    Each feature's pairwise p-values are corrected within that row, and ``W``
    counts how many ratios are significant. The cutoff follows the published
    tau/theta heuristic. Zero values are replaced by the explicit ``pseudocount``
    (``"auto"`` uses half the smallest positive value) because the log-ratio model
    is defined only on strictly positive values.

    The primary result is stored under ``key_added``. In-place calls also store
    raw and adjusted pairwise p-value matrices under
    ``{key_added}_pairwise_pvalues`` and ``{key_added}_pairwise_qvalues`` and
    transformed group percentiles under ``{key_added}_percentiles``. These
    auxiliary tables make the W decision auditable rather than a black-box flag.

    This is the original ANCOM screening method, not ANCOM-BC: it does not
    estimate sampling-fraction bias or support covariate formulas. Use the
    explicit method label and stored pseudocount when comparing results across
    studies.

    Parameters
    ----------
    tdata
        Source tdata with finite, non-negative abundances.
    group_key
        Column in ``tdata.obs`` holding the grouping; needs at least two
        levels with no missing labels.
    layer
        Matrix to test. Defaults to ``X``.
    pseudocount
        Offset added to zero values before the log transform. ``"auto"``
        uses half the smallest positive value in the matrix.
    alpha
        Significance threshold for the per-ratio tests counted by ``W``.
    tau, theta
        Published heuristic parameters of the scikit-bio W cutoff: ``theta``
        is the minimum starting fraction and ``tau`` the stability tolerance
        used to pick the final cutoff.
    p_adjust
        Within-feature correction applied to each row of pairwise p-values:
        ``"holm"``, ``"bh"`` or ``None`` for raw p-values.
    sig_test
        Per-ratio group test: ``"f_oneway"`` (one-way ANOVA) or
        ``"kruskal"`` (Kruskal-Wallis).
    percentiles
        Percentiles computed per group over the pseudocount-transformed
        matrix and stored under ``{key_added}_percentiles``.
    min_group_size
        Minimum samples per group required to run at all; must be at least 2.
    key_added
        Key in ``tdata.uns`` for the primary result table.
    inplace
        Store the result and auxiliary tables on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        One row per feature, sorted by ``W``, with columns ``feature``,
        ``W``, ``w_fraction``, ``min_pairwise_qvalue``, ``Signif`` and
        ``significant``. Method metadata (alpha, tau, theta, pseudocount,
        W cutoff, ...) is retained in the frame's ``attrs``.

    Raises
    ------
    ValidationError
        If ``group_key`` is absent or has missing labels, the matrix is
        non-numeric, negative or empty, a group is too small, or any method
        parameter is invalid.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"ancom requires ThetaData, got {type(tdata).__name__}")
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if p_adjust not in ANCOM_P_ADJUST:
        raise ValidationError(
            f"Unknown ANCOM p_adjust method {p_adjust!r}; available: {list(ANCOM_P_ADJUST)}"
        )
    if sig_test not in ANCOM_SIG_TESTS:
        raise ValidationError(
            f"Unknown ANCOM significance test {sig_test!r}; available: {list(ANCOM_SIG_TESTS)}"
        )
    alpha_value = _validate_probability(alpha, "alpha")
    tau_value = _validate_probability(tau, "tau")
    theta_value = _validate_probability(theta, "theta")
    if (
        isinstance(min_group_size, (bool, np.bool_))
        or not isinstance(min_group_size, int)
        or min_group_size < 2
    ):
        raise ValidationError("min_group_size must be an integer >= 2")
    if isinstance(percentiles, str):
        raise ValidationError("percentiles must be a sequence of numbers, not a string")
    try:
        percentile_values = tuple(float(value) for value in percentiles)
    except (TypeError, ValueError) as exc:
        raise ValidationError("percentiles must be a sequence of finite numbers") from exc
    if len(set(percentile_values)) != len(percentile_values):
        raise ValidationError("percentiles must contain unique values")
    if any(not np.isfinite(value) or not 0 <= value <= 100 for value in percentile_values):
        raise ValidationError("percentiles must be finite and in [0, 100]")

    try:
        frame = tdata.get_matrix(layer)
        values = frame.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("ancom requires a numeric abundance matrix") from exc
    if values.ndim != 2 or values.shape[1] == 0:
        raise ValidationError("ancom requires at least one feature")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("ancom requires finite, non-negative abundances")
    positive = values[values > 0]
    if pseudocount == "auto":
        offset = float(positive.min() / 2.0) if positive.size else 1e-6
    else:
        if isinstance(pseudocount, (bool, np.bool_)):
            raise ValidationError("pseudocount must be a positive finite number or 'auto'")
        try:
            offset = float(pseudocount)
        except (TypeError, ValueError) as exc:
            raise ValidationError("pseudocount must be a positive finite number or 'auto'") from exc
        if not np.isfinite(offset) or offset <= 0:
            raise ValidationError("pseudocount must be a positive finite number or 'auto'")
    transformed = values + offset if (values == 0).any() else values.copy()
    if not np.isfinite(transformed).all() or (transformed <= 0).any():
        raise ValidationError("ancom requires strictly positive values after pseudocount handling")

    labels_series = tdata.obs[group_key]
    if labels_series.isna().any():
        raise ValidationError(f"obs[{group_key!r}] contains missing group labels")
    labels = labels_series.to_numpy(dtype=object)
    groups = pd.unique(labels).tolist()
    if len(groups) < 2:
        raise ValidationError("ancom needs at least two groups")
    group_sizes = {group: int((labels == group).sum()) for group in groups}
    too_small = {group: size for group, size in group_sizes.items() if size < min_group_size}
    if too_small:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
        )

    label_codes = np.asarray([groups.index(label) for label in labels], dtype=int)
    raw_pairwise = _pairwise_pvalues(transformed, label_codes, len(groups), sig_test)
    adjusted_pairwise = np.ones_like(raw_pairwise)
    for feature_index in range(transformed.shape[1]):
        row = raw_pairwise[feature_index].copy()
        row[feature_index] = np.nan
        adjusted = _adjust_row(row, p_adjust)
        adjusted[feature_index] = 1.0
        adjusted_pairwise[feature_index] = adjusted
    np.fill_diagonal(raw_pairwise, 1.0)
    np.fill_diagonal(adjusted_pairwise, 1.0)
    w = (adjusted_pairwise < alpha_value).sum(axis=1).astype(int)
    n_features = transformed.shape[1]
    c_start = float(w.max() / n_features)
    if c_start < theta_value:
        reject = np.zeros(n_features, dtype=bool)
        cutoff = 0.0
    else:
        cutoffs = c_start - np.linspace(0.05, 0.25, 5)
        proportions = (w[:, None] > n_features * cutoffs).mean(axis=0)
        differences = np.abs(proportions - np.roll(proportions, -1))
        differences[-1] = 0.0
        if differences[0] < tau_value and differences[1] < tau_value and differences[2] < tau_value:
            cutoff = float(cutoffs[1])
        elif (
            differences[0] >= tau_value
            and differences[1] < tau_value
            and differences[2] < tau_value
        ):
            cutoff = float(cutoffs[2])
        elif (
            differences[1] >= tau_value
            and differences[2] < tau_value
            and differences[3] < tau_value
        ):
            cutoff = float(cutoffs[3])
        else:
            cutoff = float(cutoffs[4])
        reject = w >= cutoff * n_features

    features = frame.columns
    if n_features == 1:
        min_qvalue = np.array([np.nan], dtype=float)
    else:
        min_qvalue = np.nanmin(
            np.where(np.eye(n_features, dtype=bool), np.nan, adjusted_pairwise), axis=1
        )
    result = pd.DataFrame(
        {
            "feature": [str(feature) for feature in features],
            "W": w,
            "w_fraction": w / max(n_features - 1, 1),
            "min_pairwise_qvalue": min_qvalue,
            "Signif": reject,
            "significant": reject,
        }
    )
    result = result.sort_values(
        ["W", "min_pairwise_qvalue", "feature"], ascending=[False, True, True], kind="stable"
    )
    result = result.reset_index(drop=True)
    result.attrs.update(
        {
            "method": "ancom",
            "group_key": group_key,
            "alpha": alpha_value,
            "tau": tau_value,
            "theta": theta_value,
            "p_adjust": p_adjust,
            "sig_test": sig_test,
            "pseudocount": offset,
            "w_cutoff": cutoff,
            "n_groups": len(groups),
        }
    )
    percentiles_frame = _percentiles(transformed, label_codes, groups, percentile_values, features)
    raw_frame = pd.DataFrame(raw_pairwise, index=features, columns=features)
    adjusted_frame = pd.DataFrame(adjusted_pairwise, index=features, columns=features)

    if inplace:
        tdata.uns[key_added] = result
        tdata.uns[f"{key_added}_pairwise_pvalues"] = raw_frame
        tdata.uns[f"{key_added}_pairwise_qvalues"] = adjusted_frame
        tdata.uns[f"{key_added}_percentiles"] = percentiles_frame
        n_significant = int(reject.sum())
        tdata.record(
            "tl.ancom",
            group_key=group_key,
            layer=layer,
            pseudocount=offset,
            alpha=alpha_value,
            tau=tau_value,
            theta=theta_value,
            p_adjust=p_adjust,
            sig_test=sig_test,
            min_group_size=min_group_size,
            key_added=key_added,
            auxiliary_keys=[
                f"{key_added}_pairwise_pvalues",
                f"{key_added}_pairwise_qvalues",
                f"{key_added}_percentiles",
            ],
            notes=f"{n_significant}/{n_features} features significant by ANCOM W",
        )
    _logger.info("ancom: %d/%d feature(s) significant by W", int(reject.sum()), n_features)
    return result
