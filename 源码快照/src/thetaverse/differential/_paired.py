"""Paired differential-abundance testing for repeated-measures assays."""

from __future__ import annotations

import warnings
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.thetadata import SparseThetaData, ThetaData
from ._differential import _effect_sizes, benjamini_hochberg

__all__ = ["paired_differential_abundance", "PAIRED_DA_METHODS"]

# Paired rank testing is always available; the count-aware GEE branch is
# imported lazily from the optional ``longitudinal`` extra.
PAIRED_DA_METHODS: tuple[str, ...] = ("wilcoxon", "nb_gee")


def _resolve_groups(
    groups: pd.Series,
    group_a: str | None,
    group_b: str | None,
) -> tuple[Any, Any]:
    """Resolve two groups without allowing a supplied level to self-pair."""
    counts = groups.value_counts(dropna=True)
    levels = counts.index.tolist()
    if len(levels) < 2:
        raise ValidationError("Paired differential abundance needs at least two group levels")
    if group_a is None and group_b is None:
        return levels[0], levels[1]
    if group_a is None:
        remaining = [level for level in levels if level != group_b]
        if not remaining:
            raise ValidationError(f"No group other than {group_b!r} is available for comparison")
        return remaining[0], group_b
    if group_b is None:
        remaining = [level for level in levels if level != group_a]
        if not remaining:
            raise ValidationError(f"No group other than {group_a!r} is available for comparison")
        return group_a, remaining[0]
    if group_a == group_b:
        raise ValidationError(f"group_a and group_b are both {group_a!r}; a pair needs two groups")
    return group_a, group_b


def _paired_positions(
    groups: pd.Series,
    subjects: pd.Series,
    group_a: Any,
    group_b: Any,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Return aligned positions for subjects observed exactly once per group."""
    if subjects.isna().any():
        missing = subjects[subjects.isna()].index.tolist()
        raise ValidationError(
            f"obs subject identifiers contain missing values for {len(missing)} sample(s): "
            f"{missing[:5]}"
        )
    subject_labels = subjects.astype(str)
    order: list[str] = []
    positions: dict[str, dict[Any, list[int]]] = {}
    for position, (subject, group) in enumerate(zip(subject_labels, groups, strict=True)):
        if pd.isna(group):
            continue
        if subject not in positions:
            positions[subject] = {}
            order.append(subject)
        positions[subject].setdefault(group, []).append(position)

    duplicate_pairs = [
        (subject, group)
        for subject in order
        for group in (group_a, group_b)
        if len(positions[subject].get(group, [])) > 1
    ]
    if duplicate_pairs:
        raise ValidationError(
            "Each subject must have at most one sample per selected group; duplicate "
            f"subject/group observations: {duplicate_pairs[:5]}"
        )

    paired_subjects = [
        subject
        for subject in order
        if positions[subject].get(group_a) and positions[subject].get(group_b)
    ]
    if not paired_subjects:
        raise ValidationError(
            f"No subjects have observations in both groups {group_a!r} and {group_b!r}"
        )
    first = np.asarray([positions[subject][group_a][0] for subject in paired_subjects], dtype=int)
    second = np.asarray([positions[subject][group_b][0] for subject in paired_subjects], dtype=int)
    return first, second, paired_subjects


def _fit_nb_gee(
    response: np.ndarray,
    design: np.ndarray,
    subjects: np.ndarray,
    offset: np.ndarray,
    dispersion: float,
    statsmodels: Any,
    exchangeable: Any,
) -> tuple[float, float, float, str, float]:
    """Fit one count feature with a subject-clustered NB GEE.

    Returns the group-B coefficient, its robust z statistic and p-value, a
    status string, and the incidence-rate ratio. A feature-level failure is
    retained in the result table rather than turning a valid multi-feature
    screen into an uninterpretable all-or-nothing operation.
    """
    try:
        model = statsmodels.GEE(
            response,
            design,
            groups=subjects,
            offset=offset,
            family=statsmodels.families.NegativeBinomial(alpha=dispersion),
            cov_struct=exchangeable(),
        )
        fit = model.fit()
        params = np.asarray(fit.params, dtype=float)
        z_values = np.asarray(fit.tvalues, dtype=float)
        pvalues = np.asarray(fit.pvalues, dtype=float)
        coefficient = float(params[1])
        statistic = float(z_values[1])
        pvalue = float(pvalues[1])
        if not np.isfinite([coefficient, statistic, pvalue]).all():
            return float("nan"), float("nan"), float("nan"), "non_finite_fit", float("nan")
        converged = bool(getattr(fit, "converged", True))
        if not converged:
            return float("nan"), float("nan"), float("nan"), "not_converged", float("nan")
        return coefficient, statistic, pvalue, "ok", float(np.exp(coefficient))
    except (FloatingPointError, np.linalg.LinAlgError, TypeError, ValueError, RuntimeError) as exc:
        return (
            float("nan"),
            float("nan"),
            float("nan"),
            f"failed:{type(exc).__name__}",
            float("nan"),
        )


def paired_differential_abundance(
    tdata: ThetaData,
    *,
    group_key: str,
    subject_key: str,
    group_a: str | None = None,
    group_b: str | None = None,
    method: Literal["wilcoxon", "nb_gee"] = "wilcoxon",
    layer: str | None = None,
    alpha: float = 0.05,
    min_pairs: int = 3,
    dispersion: float = 1.0,
    key_added: str = K.PAIRED_DIFFERENTIAL_ABUNDANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Test feature changes between two paired sample groups.

    By default the function uses a two-sided Wilcoxon signed-rank test
    independently for each feature. The optional ``method="nb_gee"`` branch
    instead fits a count-aware subject-clustered Negative-Binomial GEE. A
    subject contributes only when it has exactly one sample in each selected
    group; duplicate subject/group observations are rejected so repeated
    measurements cannot be silently treated as pairs. Missing subject
    identifiers are rejected, while subjects missing one selected group are
    excluded and reported through the retained pair count and provenance. CSR
    inputs are read one feature column at a time.

    Parameters
    ----------
    tdata
        Source :class:`~thetaverse.core.ThetaData` or AnnData.
    group_key
        ``obs`` column containing the two conditions to compare.
    subject_key
        ``obs`` column identifying the repeated-measures subject.
    group_a, group_b
        Group levels. If omitted, the two most frequent levels are used.
    method
        ``"wilcoxon"`` performs the dependency-free paired signed-rank
        screen. ``"nb_gee"`` fits a count-aware Negative-Binomial GEE with an
        exchangeable subject correlation and robust standard errors; it
        requires the optional ``longitudinal`` extra.
    layer
        Matrix to test instead of ``X``.
    alpha
        FDR threshold used for ``significant``.
    min_pairs
        Minimum number of complete subject pairs required.
    dispersion
        Positive fixed Negative-Binomial variance parameter for ``method="nb_gee"``.
        It is rejected for the Wilcoxon branch rather than silently ignored.
    key_added
        Key in ``uns`` for the result table.
    inplace
        Store the result on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        One row per feature with test statistics, FDR, paired means,
        prevalence, fold change and paired effect-size columns. Signed effects
        describe group A minus (or over) group B, matching
        :func:`differential_abundance`. ``paired_cohens_d`` is undefined when
        every non-zero pair difference is identical because its denominator
        has zero variance. The ``nb_gee`` branch additionally returns
        ``group_coefficient``, ``incidence_rate_ratio`` and ``fit_status``.

    Raises
    ------
    ValidationError
        If grouping/subject columns are absent, pairing is ambiguous, there
        are too few complete pairs, or the matrix is non-numeric/non-finite.
    """
    if method not in PAIRED_DA_METHODS:
        raise ValidationError(
            f"Unknown paired method {method!r}. Available: {list(PAIRED_DA_METHODS)}"
        )
    if method != "nb_gee" and dispersion != 1.0:
        raise ValidationError("dispersion is only valid with method='nb_gee'")
    if method == "nb_gee":
        if isinstance(dispersion, (bool, np.bool_)):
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
    if subject_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {subject_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if isinstance(min_pairs, (bool, np.bool_)) or not isinstance(min_pairs, (int, np.integer)):
        raise ValidationError("min_pairs must be a positive integer")
    if int(min_pairs) < 1:
        raise ValidationError("min_pairs must be a positive integer")
    if isinstance(alpha, (bool, np.bool_)) or not isinstance(alpha, (int, float, np.number)):
        raise ValidationError("alpha must be a finite number in (0, 1)")
    alpha = float(alpha)
    if not np.isfinite(alpha) or not 0.0 < alpha < 1.0:
        raise ValidationError("alpha must be a finite number in (0, 1)")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    if tdata.n_obs < 1 or tdata.n_vars < 1:
        raise ValidationError(
            "paired differential abundance requires a non-empty sample-by-feature matrix"
        )

    groups = tdata.obs[group_key]
    group_a, group_b = _resolve_groups(groups, group_a, group_b)
    first, second, paired_subjects = _paired_positions(
        groups, tdata.obs[subject_key], group_a, group_b
    )
    if len(paired_subjects) < int(min_pairs):
        raise ValidationError(
            f"Need at least {int(min_pairs)} complete subject pairs; found {len(paired_subjects)}"
        )

    sparse_matrix: Any | None = None
    frame: pd.DataFrame | None = None
    dense_values: np.ndarray | None = None
    library_sizes: np.ndarray | None = None
    if isinstance(tdata, SparseThetaData):
        sparse_matrix = tdata.to_scipy(layer)
        if sparse_matrix.data.size and not np.isfinite(sparse_matrix.data).all():
            raise ValidationError("Paired differential abundance requires finite matrix values")
        feature_names = tdata.var_names
        if method == "nb_gee":
            if sparse_matrix.data.size and (
                (sparse_matrix.data < 0).any()
                or not np.allclose(sparse_matrix.data, np.round(sparse_matrix.data))
            ):
                raise ValidationError("method='nb_gee' requires non-negative integer-like counts")
            library_sizes = np.asarray(sparse_matrix.sum(axis=1), dtype=float).ravel()
    else:
        try:
            frame = tdata.get_matrix(layer)
            dense_values = frame.to_numpy(dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                "Paired differential abundance requires a numeric matrix"
            ) from exc
        if not np.isfinite(dense_values).all():
            raise ValidationError("Paired differential abundance requires finite matrix values")
        if method == "nb_gee":
            if (dense_values < 0).any() or not np.allclose(dense_values, np.round(dense_values)):
                raise ValidationError("method='nb_gee' requires non-negative integer-like counts")
            library_sizes = dense_values.sum(axis=1)
        feature_names = frame.columns

    gee_design: np.ndarray | None = None
    gee_subjects: np.ndarray | None = None
    gee_offset: np.ndarray | None = None
    gee_backend: Any | None = None
    gee_exchangeable: Any | None = None
    if method == "nb_gee":
        assert library_sizes is not None
        selected_positions = np.concatenate([first, second])
        selected_library_sizes = library_sizes[selected_positions]
        if not np.isfinite(selected_library_sizes).all() or (selected_library_sizes <= 0).any():
            raise ValidationError("method='nb_gee' requires positive finite library sizes")
        n_pairs = len(paired_subjects)
        gee_design = np.column_stack(
            [
                np.ones(2 * n_pairs, dtype=float),
                np.concatenate([np.zeros(n_pairs), np.ones(n_pairs)]),
            ]
        )
        gee_subjects = np.asarray([*paired_subjects, *paired_subjects], dtype=object)
        gee_offset = np.log(selected_library_sizes)
        gee_backend = require(
            "statsmodels.api", purpose="to fit paired count differential abundance"
        )
        cov_struct = require(
            "statsmodels.genmod.cov_struct",
            purpose="to fit subject-correlated paired count models",
        )
        gee_exchangeable = cov_struct.Exchangeable

    from scipy import stats

    selected_positions = np.concatenate([first, second])
    rows: list[dict[str, object]] = []
    for index, feature in enumerate(feature_names):
        if sparse_matrix is not None:
            feature_values = np.asarray(sparse_matrix.getcol(index).toarray()).ravel()
        else:
            assert frame is not None
            assert dense_values is not None
            feature_values = dense_values[:, index]
        a_values = feature_values[first]
        b_values = feature_values[second]
        # Keep the sign convention identical to ``differential_abundance``:
        # signed effects describe group A relative to group B.
        differences = a_values - b_values
        extra: dict[str, object] = {}
        if method == "wilcoxon" and np.allclose(differences, 0.0):
            statistic, pvalue = 0.0, 1.0
        elif method == "wilcoxon":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                statistic, pvalue = stats.wilcoxon(
                    a_values,
                    b_values,
                    zero_method="wilcox",
                    alternative="two-sided",
                    method="auto",
                )
        else:
            assert gee_design is not None and gee_subjects is not None and gee_offset is not None
            assert gee_backend is not None and gee_exchangeable is not None
            coefficient, statistic, pvalue, fit_status, incidence_rate_ratio = _fit_nb_gee(
                feature_values[selected_positions],
                gee_design,
                gee_subjects,
                gee_offset,
                float(dispersion),
                gee_backend,
                gee_exchangeable,
            )
            extra = {
                "group_coefficient": coefficient,
                "incidence_rate_ratio": incidence_rate_ratio,
                "fit_status": fit_status,
            }
        mean_a, mean_b, log2fc, cohens_d = _effect_sizes(a_values, b_values)
        difference_sd = float(np.std(differences, ddof=1)) if len(differences) > 1 else 0.0
        mean_difference = float(np.mean(differences))
        if difference_sd > 0:
            paired_cohens_d = float(mean_difference / difference_sd)
        elif np.isclose(mean_difference, 0.0):
            paired_cohens_d = 0.0
        else:
            # A non-zero constant pair difference has no finite standardised
            # effect: report it as undefined instead of disguising it as zero.
            paired_cohens_d = float("nan")
        rows.append(
            {
                "feature": str(feature),
                "statistic": float(statistic),
                "pvalue": float(pvalue),
                f"mean_{group_a}": mean_a,
                f"mean_{group_b}": mean_b,
                "paired_mean_difference": mean_difference,
                "log2_fold_change": log2fc,
                "cohens_d": cohens_d,
                "paired_cohens_d": paired_cohens_d,
                f"prevalence_{group_a}": float((a_values > 0).mean()),
                f"prevalence_{group_b}": float((b_values > 0).mean()),
                "n_pairs": len(paired_subjects),
                **extra,
            }
        )

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable", na_position="last")
    result = result.reset_index(drop=True)
    lead = ["feature", "statistic", "pvalue", "qvalue", "significant"]
    result = result[lead + [column for column in result.columns if column not in lead]]

    if inplace:
        selected_mask = (groups == group_a) | (groups == group_b)
        selected_subjects = set(tdata.obs.loc[selected_mask, subject_key].astype(str))
        tdata.uns[key_added] = result
        tdata.record(
            "tl.paired_differential_abundance",
            group_key=group_key,
            subject_key=subject_key,
            group_a=group_a,
            group_b=group_b,
            layer=layer,
            alpha=alpha,
            min_pairs=int(min_pairs),
            method=method,
            dispersion=float(dispersion) if method == "nb_gee" else None,
            n_pairs=len(paired_subjects),
            n_unpaired_subjects=int(len(selected_subjects) - len(paired_subjects)),
            n_fit_ok=(int((result["fit_status"] == "ok").sum()) if method == "nb_gee" else None),
            n_fit_failed=(
                int((result["fit_status"] != "ok").sum()) if method == "nb_gee" else None
            ),
            notes=(
                f"Wilcoxon signed-rank across {len(paired_subjects)} complete pairs"
                if method == "wilcoxon"
                else f"Negative-Binomial GEE across {len(paired_subjects)} complete pairs"
            ),
        )
    return result
