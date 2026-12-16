"""Per-group feature ranking for ThetaVerse assays."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData
from ..differential._differential import benjamini_hochberg

__all__ = ["rank_features_groups", "RANK_FEATURES_METHODS"]

_logger = get_logger(__name__)

# Pairwise tests with a meaningful signed statistic are deliberately kept
# explicit.  Compositional and count-model methods belong to
# ``differential_abundance`` where their additional contracts are visible.
RANK_FEATURES_METHODS: tuple[str, ...] = ("wilcoxon", "ttest", "welch")


def _feature_values(tdata: ThetaData, layer: str | None) -> tuple[pd.Index, np.ndarray | Any]:
    """Return feature labels and a dense frame or sparse matrix."""
    if isinstance(tdata, SparseThetaData):
        try:
            matrix = tdata.to_scipy(layer)
        except (TypeError, ValueError) as exc:
            raise ValidationError("rank_features_groups requires a numeric matrix") from exc
        if matrix.data.size and not np.isfinite(matrix.data).all():
            raise ValidationError("rank_features_groups requires finite values")
        return tdata.var_names, matrix

    try:
        frame = tdata.get_matrix(layer)
        values = frame.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("rank_features_groups requires a numeric matrix") from exc
    if not np.isfinite(values).all():
        raise ValidationError("rank_features_groups requires finite values")
    return frame.columns, values


def _feature_blocks(
    tdata: ThetaData,
    layer: str | None,
    chunk_size: int,
) -> Iterator[tuple[pd.Index, np.ndarray | Any]]:
    """Yield validated feature blocks for bounded rank-statistic execution."""
    for block, _, _ in tdata.chunked_vars(chunk_size, layer=layer):
        if isinstance(tdata, SparseThetaData):
            values = block.to_scipy()
            if values.data.size and not np.isfinite(values.data).all():
                raise ValidationError("rank_features_groups requires finite values")
            yield block.columns, values
            continue
        try:
            values = block.to_numpy(dtype=float, copy=False)
        except (TypeError, ValueError) as exc:
            raise ValidationError("rank_features_groups requires a numeric matrix") from exc
        if not np.isfinite(values).all():
            raise ValidationError("rank_features_groups requires finite values")
        yield block.columns, values


def _test_feature(
    group_values: np.ndarray,
    reference_values: np.ndarray,
    *,
    method: str,
) -> tuple[float, float, float]:
    """Return a signed score, raw statistic and two-sided p-value."""
    from scipy import stats

    if (
        np.allclose(group_values, group_values[0])
        and np.allclose(reference_values, reference_values[0])
        and np.isclose(group_values[0], reference_values[0])
    ):
        return float("nan"), float("nan"), float("nan")

    if method == "wilcoxon":
        # Mann-Whitney's U is non-negative.  Standardising around its null
        # expectation gives a comparable signed rank score across groups with
        # different numbers of ``rest`` samples.
        test = stats.mannwhitneyu(group_values, reference_values, alternative="two-sided")
        n_group, n_reference = group_values.size, reference_values.size
        expected = n_group * n_reference / 2.0
        variance = n_group * n_reference * (n_group + n_reference + 1) / 12.0
        score = (float(test.statistic) - expected) / np.sqrt(variance)
        return score, float(test.statistic), float(test.pvalue)
    if method == "ttest":
        test = stats.ttest_ind(group_values, reference_values, equal_var=True)
    else:
        test = stats.ttest_ind(group_values, reference_values, equal_var=False)
    statistic = float(test.statistic)
    return statistic, statistic, float(test.pvalue)


def rank_features_groups(
    tdata: ThetaData,
    *,
    group_key: str,
    groups: Sequence[str] | None = None,
    reference: str | Literal["rest"] = "rest",
    method: Literal["wilcoxon", "ttest", "welch"] = "wilcoxon",
    layer: str | None = None,
    chunk_size: int | None = None,
    alpha: float = 0.05,
    min_group_size: int = 3,
    n_top_features: int | None = None,
    key_added: str = K.RANK_FEATURES_GROUPS,
    inplace: bool = True,
) -> pd.DataFrame:
    """Rank features for each sample group against a reference set.

    Every selected group is compared independently with either all other groups
    (``reference="rest"``) or one named reference group. Benjamini-Hochberg
    correction is performed within each group, so a table can be filtered without
    the number of groups changing its FDR.

    Parameters
    ----------
    tdata
        Source assay with samples as rows and features as columns.
    group_key
        ``obs`` column containing group labels.
    groups
        Groups to rank. By default all non-missing levels are used. With an
        explicit ``reference`` the reference level is excluded automatically.
    reference
        ``"rest"`` (default) compares each group with all other levels. A
        concrete level compares every selected group with that level.
    method
        ``"wilcoxon"`` uses a two-sided Mann-Whitney rank-sum test and reports
        its signed, null-standardised score. ``"ttest"`` and ``"welch"`` use
        equal- and unequal-variance two-sample t-tests respectively.
    layer
        Matrix to rank; ``None`` selects ``X``.
    chunk_size
        Optional maximum number of features processed per block. ``None``
        retains the whole-matrix path; a positive value keeps dense and CSR
        feature-wise statistics bounded while preserving feature order.
    alpha
        FDR threshold used for the ``significant`` flag.
    min_group_size
        Minimum samples in both the selected group and its comparator.
    n_top_features
        Optional number of rows retained per group after ranking by q-value,
        p-value and score. ``None`` retains every feature.
    key_added
        ``uns`` key for the tidy result table.
    inplace
        Store the table and provenance on ``tdata`` when true.

    Returns
    -------
    pandas.DataFrame
        One row per selected group and feature, with ``group``, ``reference``,
        ``score``, ``statistic``, ``pvalue``, ``qvalue``, effect sizes and
        prevalence columns. Positive scores and log fold changes indicate
        enrichment in ``group`` relative to its reference.

    Raises
    ------
    ValidationError
        If labels, matrix values or size/FDR arguments violate the contract.
    """
    if method not in RANK_FEATURES_METHODS:
        raise ValidationError(
            f"Unknown method {method!r}. Available: {list(RANK_FEATURES_METHODS)}"
        )
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if (
        isinstance(min_group_size, bool)
        or not isinstance(min_group_size, int)
        or min_group_size < 2
    ):
        raise ValidationError("min_group_size must be an integer >= 2")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)) or not 0 < float(alpha) <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if not np.isfinite(float(alpha)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if n_top_features is not None and (
        isinstance(n_top_features, bool)
        or not isinstance(n_top_features, int)
        or n_top_features < 1
    ):
        raise ValidationError("n_top_features must be a positive integer or None")

    labels = tdata.obs[group_key]
    available = pd.unique(labels.dropna()).tolist()
    if len(available) < 2:
        raise ValidationError(f"Column {group_key!r} has fewer than two non-missing levels")

    if isinstance(reference, str) and reference == "rest":
        reference_level: str | None = None
    else:
        reference_level = str(reference)
        if reference_level not in {str(level) for level in available}:
            raise ValidationError(
                f"Reference level {reference!r} not found in obs[{group_key!r}]. "
                f"Available: {available}"
            )

    if groups is None:
        selected = [str(level) for level in available]
    elif isinstance(groups, str):
        selected = [groups]
    else:
        selected = [str(level) for level in groups]
    if not selected:
        raise ValidationError("groups must contain at least one level")
    if len(set(selected)) != len(selected):
        raise ValidationError("groups must not contain duplicate levels")
    available_as_str = {str(level): level for level in available}
    unknown = [level for level in selected if level not in available_as_str]
    if unknown:
        raise ValidationError(f"Unknown group level(s): {unknown}; available: {available}")
    if reference_level is not None:
        if reference_level in selected:
            raise ValidationError("groups cannot include the explicit reference level")
    elif len(selected) < 2:
        raise ValidationError("reference='rest' needs at least two selected group levels")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if tdata.n_vars == 0:
        raise ValidationError("rank_features_groups requires at least one feature")
    if size is None:
        feature_index, matrix = _feature_values(tdata, layer)

    label_strings = labels.astype(object).map(lambda value: str(value) if pd.notna(value) else None)
    rows_by_group: list[pd.DataFrame] = []
    for group in selected:
        group_mask = (label_strings == group).to_numpy()
        if reference_level is None:
            reference_mask = label_strings.notna().to_numpy() & ~group_mask
            reference_name = "rest"
        else:
            reference_mask = (label_strings == reference_level).to_numpy()
            reference_name = reference_level
        n_group, n_reference = int(group_mask.sum()), int(reference_mask.sum())
        if n_group < min_group_size or n_reference < min_group_size:
            raise ValidationError(
                f"Group {group!r} has {n_group} sample(s) and reference {reference_name!r} "
                f"has {n_reference}; each needs at least {min_group_size}"
            )

        rows: list[dict[str, object]] = []
        blocks = ((feature_index, matrix),) if size is None else _feature_blocks(tdata, layer, size)
        for block_features, block_matrix in blocks:
            for index, feature in enumerate(block_features):
                if isinstance(block_matrix, np.ndarray):
                    values = block_matrix[:, index]
                else:
                    values = np.asarray(block_matrix.getcol(index).toarray()).ravel()
                group_values = values[group_mask]
                reference_values = values[reference_mask]
                score, statistic, pvalue = _test_feature(
                    group_values, reference_values, method=method
                )
                mean_group = float(np.mean(group_values))
                mean_reference = float(np.mean(reference_values))
                if mean_group < 0 or mean_reference < 0:
                    log2fc = float("nan")
                else:
                    positive = values[values > 0]
                    epsilon = float(positive.min() / 2.0) if positive.size else 1e-9
                    log2fc = float(np.log2((mean_group + epsilon) / (mean_reference + epsilon)))
                var_group = float(np.var(group_values, ddof=1)) if n_group > 1 else 0.0
                var_reference = float(np.var(reference_values, ddof=1)) if n_reference > 1 else 0.0
                pooled_dof = n_group + n_reference - 2
                pooled = (
                    np.sqrt(
                        ((n_group - 1) * var_group + (n_reference - 1) * var_reference) / pooled_dof
                    )
                    if pooled_dof > 0
                    else 0.0
                )
                cohens_d = float((mean_group - mean_reference) / pooled) if pooled > 0 else 0.0
                rows.append(
                    {
                        "group": group,
                        "reference": reference_name,
                        "feature": str(feature),
                        "score": float(score),
                        "statistic": float(statistic),
                        "pvalue": float(pvalue),
                        "mean_group": mean_group,
                        "mean_reference": mean_reference,
                        "log2_fold_change": log2fc,
                        "cohens_d": cohens_d,
                        "prevalence_group": float((group_values > 0).mean()),
                        "prevalence_reference": float((reference_values > 0).mean()),
                    }
                )
        result = pd.DataFrame(rows)
        result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
        result["significant"] = result["qvalue"] < float(alpha)
        result = result.sort_values(
            ["qvalue", "pvalue", "score"],
            ascending=[True, True, False],
            kind="stable",
            na_position="last",
        ).reset_index(drop=True)
        if n_top_features is not None:
            result = result.head(n_top_features).copy()
        rows_by_group.append(result)

    result = pd.concat(rows_by_group, ignore_index=True)
    result["group"] = pd.Categorical(result["group"], categories=selected, ordered=True)
    result = result.sort_values(["group"], kind="stable").reset_index(drop=True)
    result["group"] = result["group"].astype(str)
    result = result[
        [
            "group",
            "reference",
            "feature",
            "score",
            "statistic",
            "pvalue",
            "qvalue",
            "significant",
            "mean_group",
            "mean_reference",
            "log2_fold_change",
            "cohens_d",
            "prevalence_group",
            "prevalence_reference",
        ]
    ]
    _logger.info(
        "rank_features_groups: ranked %d feature/group rows across %d group(s)",
        len(result),
        len(selected),
    )
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.rank_features_groups",
            group_key=group_key,
            groups=selected,
            reference=reference,
            method=method,
            layer=layer,
            alpha=float(alpha),
            min_group_size=min_group_size,
            n_top_features=n_top_features,
            chunk_size=int(size) if size is not None else None,
        )
    return result
