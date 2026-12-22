"""Group significance tests for per-sample alpha-diversity measures."""

from __future__ import annotations

from itertools import combinations
from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.statistics import validate_sample_observations
from ..core.thetadata import ThetaData
from ..differential._differential import benjamini_hochberg
from ._diversity import ALPHA_METRICS, alpha_diversity

__all__ = ["alpha_group_significance", "ALPHA_GROUP_METHODS"]

_logger = get_logger(__name__)

# Kruskal-Wallis is the default for microbiome alpha diversity; one-way ANOVA
# remains available when a normal/equal-variance model is scientifically justified.
ALPHA_GROUP_METHODS: tuple[str, ...] = ("kruskal", "anova")


def _eta_squared(values: np.ndarray, labels: np.ndarray, groups: list[str]) -> float:
    """Return one-way eta-squared, with zero for a degenerate response."""
    grand_mean = float(np.mean(values))
    total = float(np.sum((values - grand_mean) ** 2))
    if total <= 0:
        return 0.0
    between = 0.0
    for group in groups:
        subset = values[labels == group]
        between += subset.size * float((np.mean(subset) - grand_mean) ** 2)
    return float(np.clip(between / total, 0.0, 1.0))


def _rank_biserial(statistic: float, n_a: int, n_b: int) -> float:
    """Convert Mann-Whitney U to a signed rank-biserial effect size."""
    denominator = n_a * n_b
    if denominator <= 0:
        return float("nan")
    return float(2.0 * statistic / denominator - 1.0)


def alpha_group_significance(
    tdata: ThetaData,
    *,
    group_key: str,
    metric: str = "shannon",
    layer: str | None = None,
    method: Literal["kruskal", "anova"] = "kruskal",
    pairwise: bool = True,
    alpha: float = 0.05,
    min_group_size: int = 2,
    key_added: str = K.ALPHA_GROUP_SIGNIFICANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Test whether alpha diversity differs between sample groups.

    The global row uses Kruskal-Wallis by default for a distribution-robust
    group-significance test. With ``pairwise=True`` (the default), every pair is
    also compared using a two-sided Mann-Whitney test and Benjamini-Hochberg
    correction across pairs.
    ``method="anova"`` switches the global test to one-way ANOVA and the
    pairwise test to equal-variance Student t-tests. Pairwise rows carry a
    signed effect size (rank-biserial or mean difference); the global row
    carries eta-squared.

    Parameters
    ----------
    tdata
        Source assay with samples in rows and non-negative abundances.
    group_key
        ``obs`` column containing the groups.
    metric
        Alpha metric from :data:`ALPHA_METRICS` to compute before testing.
    layer
        Matrix used for the alpha metric; ``None`` selects ``X``.
    method
        ``"kruskal"`` (default) or ``"anova"`` for the global test.
    pairwise
        Include all pairwise comparisons in addition to the global row.
    alpha
        FDR threshold for the ``significant`` column.
    min_group_size
        Minimum samples per group.
    key_added
        ``uns`` key receiving the tidy result table.
    inplace
        Store alpha values, the result table and provenance on ``tdata``.

    Returns
    -------
    pandas.DataFrame
        Tidy rows with ``comparison`` (``global`` or ``pairwise``), group
        labels, sample counts, summary statistics, test evidence and effect
        sizes. ``group_key`` and ``metric`` keep the table self-describing.
        Global and pairwise q-values are corrected separately.

    Raises
    ------
    ValidationError
        If group labels, alpha parameters, or matrix values violate the
        contract.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> X = pd.DataFrame([[8, 2], [7, 3], [1, 9], [2, 8]],
    ...                  columns=["a", "b"])
    >>> obs = pd.DataFrame({"group": ["control", "control", "case", "case"]})
    >>> result = alpha_group_significance(
    ...     ThetaData(X, obs=obs), group_key="group", pairwise=False, inplace=False
    ... )
    >>> result.iloc[0]["comparison"]
    'global'
    """
    if method not in ALPHA_GROUP_METHODS:
        raise ValidationError(
            f"Unknown alpha-group method {method!r}. Available: {list(ALPHA_GROUP_METHODS)}"
        )
    if metric not in ALPHA_METRICS:
        raise ValidationError(
            f"Unknown alpha-diversity metric {metric!r}. Available: {list(ALPHA_METRICS)}"
        )
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if not isinstance(pairwise, (bool, np.bool_)):
        raise ValidationError("pairwise must be a boolean")
    if (
        isinstance(min_group_size, bool)
        or not isinstance(min_group_size, int)
        or min_group_size < 2
    ):
        raise ValidationError("min_group_size must be an integer >= 2")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")

    # The alpha-diversity primitive owns non-negative/finite matrix validation
    # and sparse execution. It is deliberately called without mutating here;
    # the in-place branch below writes the same conventional obs column.
    validate_sample_observations(tdata)
    alpha_table = alpha_diversity(tdata, metric=metric, layer=layer, inplace=False)
    values = alpha_table[metric].to_numpy(dtype=float)
    if values.size and not np.isfinite(values).all():
        raise ValidationError("alpha-group significance requires finite alpha-diversity values")

    labels_series = tdata.obs[group_key]
    if labels_series.isna().any():
        missing = labels_series[labels_series.isna()].index.tolist()
        raise ValidationError(
            f"obs[{group_key!r}] is missing for {len(missing)} sample(s); remove or impute them"
        )
    # Keep the original label objects for grouping and result tables. Casting
    # everything to strings would silently merge distinct levels such as the
    # integer ``1`` and the string ``"1"``.
    labels = labels_series.to_numpy(dtype=object)
    groups = pd.unique(labels).tolist()
    if len(groups) < 2:
        raise ValidationError(
            f"alpha-group significance needs at least two groups, found {len(groups)}"
        )
    grouped_values = {group: values[labels == group] for group in groups}
    too_small = {
        group: int(array.size)
        for group, array in grouped_values.items()
        if array.size < min_group_size
    }
    if too_small:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
        )

    from scipy import stats

    constant_response = np.allclose(values, values[0])
    if constant_response:
        global_statistic, global_pvalue = 0.0, 1.0
    elif method == "kruskal":
        global_statistic, global_pvalue = stats.kruskal(
            *(grouped_values[group] for group in groups)
        )
    else:
        global_statistic, global_pvalue = stats.f_oneway(
            *(grouped_values[group] for group in groups)
        )
    global_statistic = float(global_statistic)
    global_pvalue = float(global_pvalue)
    rows: list[dict[str, object]] = []
    total_n = int(values.size)
    overall_mean = float(np.mean(values))
    overall_median = float(np.median(values))
    rows.append(
        {
            "comparison": "global",
            "group_a": None,
            "group_b": None,
            "n_a": total_n,
            "n_b": len(groups),
            "mean_a": overall_mean,
            "mean_b": overall_mean,
            "median_a": overall_median,
            "median_b": overall_median,
            "statistic": global_statistic,
            "pvalue": global_pvalue,
            "qvalue": global_pvalue,
            "significant": bool(global_pvalue < alpha_value),
            "effect_size": 0.0 if constant_response else _eta_squared(values, labels, groups),
            "effect_size_name": "eta_squared",
            "metric": metric,
            "group_key": group_key,
            "method": method,
        }
    )

    pair_rows: list[dict[str, object]] = []
    pair_pvalues: list[float] = []
    if pairwise:
        for group_a, group_b in combinations(groups, 2):
            values_a = grouped_values[group_a]
            values_b = grouped_values[group_b]
            same_constant = (
                np.allclose(values_a, values_a[0])
                and np.allclose(values_b, values_b[0])
                and np.isclose(values_a[0], values_b[0])
            )
            if same_constant:
                statistic, pvalue, effect_size = 0.0, 1.0, 0.0
                effect_name = "rank_biserial" if method == "kruskal" else "mean_difference"
                pair_method = "mannwhitney" if method == "kruskal" else "ttest"
            elif method == "kruskal":
                pair_test = stats.mannwhitneyu(values_a, values_b, alternative="two-sided")
                statistic = float(pair_test.statistic)
                pvalue = float(pair_test.pvalue)
                effect_size = _rank_biserial(statistic, values_a.size, values_b.size)
                effect_name = "rank_biserial"
                pair_method = "mannwhitney"
            else:
                pair_test = stats.ttest_ind(values_a, values_b, equal_var=True)
                statistic = float(pair_test.statistic)
                pvalue = float(pair_test.pvalue)
                effect_size = float(np.mean(values_a) - np.mean(values_b))
                effect_name = "mean_difference"
                pair_method = "ttest"
            pair_pvalues.append(pvalue)
            pair_rows.append(
                {
                    "comparison": "pairwise",
                    "group_a": group_a,
                    "group_b": group_b,
                    "n_a": int(values_a.size),
                    "n_b": int(values_b.size),
                    "mean_a": float(np.mean(values_a)),
                    "mean_b": float(np.mean(values_b)),
                    "median_a": float(np.median(values_a)),
                    "median_b": float(np.median(values_b)),
                    "statistic": statistic,
                    "pvalue": pvalue,
                    "qvalue": np.nan,
                    "significant": False,
                    "effect_size": effect_size,
                    "effect_size_name": effect_name,
                    "metric": metric,
                    "group_key": group_key,
                    "method": pair_method,
                }
            )
    if pair_rows:
        qvalues = benjamini_hochberg(np.asarray(pair_pvalues, dtype=float))
        for row, qvalue in zip(pair_rows, qvalues, strict=True):
            row["qvalue"] = float(qvalue)
            row["significant"] = bool(float(qvalue) < alpha_value)
    rows.extend(pair_rows)

    result = pd.DataFrame(rows)
    if inplace:
        tdata.obs[f"{K.ALPHA_DIVERSITY}_{metric}"] = alpha_table[metric]
        tdata.uns[K.ALPHA_DIVERSITY] = alpha_table
        tdata.uns[key_added] = result
        tdata.record(
            "tl.alpha_group_significance",
            group_key=group_key,
            metric=metric,
            layer=layer,
            method=method,
            pairwise=bool(pairwise),
            alpha=alpha_value,
            min_group_size=min_group_size,
            key_added=key_added,
            notes=(
                f"{len(groups)} groups, {total_n} samples; "
                f"global p={global_pvalue:.4g}; {len(pair_rows)} pairwise comparison(s)"
            ),
        )
    _logger.info(
        "alpha_group_significance: %s over %d group(s), global p=%.4g",
        metric,
        len(groups),
        global_pvalue,
    )
    return result
