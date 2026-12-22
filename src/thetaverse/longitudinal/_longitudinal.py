"""Strict repeated-measures transformations for longitudinal microbiome data."""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.thetadata import ThetaData

__all__ = [
    "LinearMixedEffectsResult",
    "TimeVaryingExposureResult",
    "first_differences",
    "linear_mixed_effects",
    "time_varying_exposure_effects",
]


@dataclass(frozen=True)
class LinearMixedEffectsResult:
    """Auditable outputs from one Gaussian linear mixed-effects model.

    ``coefficients`` contains fixed effects only. ``variance_components``
    exposes the fitted random-effect covariance and residual variance, while
    ``observations`` keeps both population-level and subject-conditional fits.
    The serialisable ``diagnostics`` mapping records convergence, design rank,
    backend version, warnings and the human-readable model specification.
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


@dataclass(frozen=True)
class TimeVaryingExposureResult:
    """Auditable within--between model for an observed longitudinal exposure.

    ``coefficients`` contains the fixed-effect estimates from a Gaussian
    random-intercept model.  The exposure is represented by two explicit
    terms: ``exposure_within`` (the observation's deviation from its
    subject-level mean) and ``exposure_between`` (that subject mean).  This
    decomposition prevents a between-subject association from being silently
    interpreted as a within-subject exposure effect.  The observation table
    retains the raw and decomposed exposure values alongside model fits.
    The result is associational; no causal or missing-data claim is implied.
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


def _column_name(value: str, *, role: str) -> str:
    name = str(value).strip()
    if not name:
        raise ValidationError(f"{role} column name cannot be empty")
    return name


def _longitudinal_observations(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    metric: str | None,
    feature: str | None,
    layer: str | None,
    group: str | None,
) -> tuple[pd.DataFrame, str, Literal["obs", "feature"]]:
    """Return validated sample-level observations shared by analysis and plotting."""
    if not isinstance(tdata, ThetaData):
        raise ValidationError("longitudinal analysis requires a ThetaData or AnnData")
    subject_key = _column_name(subject, role="subject")
    time_key = _column_name(time, role="time")
    if (metric is None) == (feature is None):
        raise ValidationError("provide exactly one of metric or feature")
    required = [subject_key, time_key]
    group_key = None if group is None else _column_name(group, role="group")
    if group_key is not None:
        required.append(group_key)
    missing = [column for column in required if column not in tdata.obs.columns]
    if missing:
        raise ValidationError(
            f"longitudinal obs is missing column(s) {missing}; available: {list(tdata.obs.columns)}"
        )

    observations = pd.DataFrame(index=tdata.obs_names.copy())
    observations.index.name = "sample"
    subjects = tdata.obs[subject_key]
    if subjects.isna().any():
        raise ValidationError(f"obs[{subject_key!r}] cannot contain missing subject IDs")
    observations["subject"] = subjects.astype(str).str.strip()
    if observations["subject"].eq("").any():
        raise ValidationError(f"obs[{subject_key!r}] cannot contain empty subject IDs")

    observations["time"] = pd.to_numeric(tdata.obs[time_key], errors="coerce")
    time_values = observations["time"].to_numpy(dtype=float)
    if not np.isfinite(time_values).all():
        raise ValidationError(f"obs[{time_key!r}] must contain finite numeric states")

    if metric is not None:
        value_label = _column_name(metric, role="metric")
        if value_label not in tdata.obs.columns:
            raise ValidationError(
                f"obs has no metric {value_label!r}; available: {list(tdata.obs.columns)}"
            )
        observations["value"] = pd.to_numeric(tdata.obs[value_label], errors="coerce")
        source: Literal["obs", "feature"] = "obs"
    else:
        value_label = _column_name(str(feature), role="feature")
        matrix = tdata.get_matrix(layer)
        if value_label not in matrix.columns:
            raise ValidationError(
                f"feature {value_label!r} is absent from layer {layer!r}; "
                f"available examples: {list(matrix.columns[:5])}"
            )
        observations["value"] = pd.to_numeric(matrix[value_label], errors="coerce")
        source = "feature"
    value_array = observations["value"].to_numpy(dtype=float)
    if not np.isfinite(value_array).all():
        raise ValidationError(f"longitudinal {source} value {value_label!r} must be finite numeric")

    if group_key is not None:
        groups = tdata.obs[group_key]
        if groups.isna().any():
            raise ValidationError(f"obs[{group_key!r}] cannot contain missing groups")
        observations["group"] = groups.astype(str).str.strip()
        if observations["group"].eq("").any():
            raise ValidationError(f"obs[{group_key!r}] cannot contain empty groups")
        subject_groups = observations.groupby("subject", sort=False)["group"].nunique()
        if (subject_groups > 1).any():
            changed = subject_groups.index[subject_groups > 1].tolist()[:5]
            raise ValidationError(
                f"group must be stable within each subject; changing subject(s): {changed}"
            )

    duplicates = observations.duplicated(["subject", "time"], keep=False)
    if duplicates.any():
        examples = (
            observations.loc[duplicates, ["subject", "time"]]
            .drop_duplicates()
            .head(5)
            .to_dict("records")
        )
        raise ValidationError(
            "each subject/time state must identify exactly one sample; "
            f"replicate state(s): {examples}"
        )
    counts = observations.groupby("subject", sort=False).size()
    if (counts < 2).any():
        singletons = counts.index[counts < 2].tolist()[:5]
        raise ValidationError(
            f"every longitudinal subject needs at least two states; singleton(s): {singletons}"
        )
    observations = observations.assign(_sample_order=np.arange(len(observations))).sort_values(
        ["subject", "time", "_sample_order"], kind="stable"
    )
    return observations.drop(columns="_sample_order"), value_label, source


def first_differences(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    metric: str | None = None,
    feature: str | None = None,
    layer: str | None = None,
    group: str | None = None,
    baseline: float | None = None,
    key_added: str = K.LONGITUDINAL_DIFFERENCES,
    inplace: bool = True,
) -> pd.DataFrame:
    """Compute within-subject sequential or baseline differences.

    Exactly one of ``metric`` (a numeric ``obs`` column) or ``feature`` (one
    column of ``X`` or ``layer``) is required. With no baseline, the row named
    by the later sample stores ``value(t) - value(t-1)``. With ``baseline``,
    every non-baseline row is compared with that subject's sample at the exact
    baseline state. Duplicate subject/state observations fail rather than being
    selected at random.

    The result preserves both raw ``difference`` and ``rate`` (difference per
    state interval), so irregular sampling intervals remain explicit. A
    negative interval is valid in baseline mode when a sample predates the
    selected baseline.

    Parameters
    ----------
    tdata
        Repeated-measures table with one row per subject/state sample.
    subject
        ``obs`` column with the subject ID; every subject needs at least two
        states.
    time
        ``obs`` column with finite numeric state values (for example days).
    metric
        Numeric ``obs`` column to difference. Exactly one of ``metric`` or
        ``feature`` is required.
    feature
        Feature column of ``X``/``layer`` to difference. Exactly one of
        ``metric`` or ``feature`` is required.
    layer
        Matrix to read ``feature`` from. Defaults to ``X``.
    group
        Optional ``obs`` column with a group label that must be stable within
        each subject.
    baseline
        Optional exact state value compared against; ``None`` computes
        sequential differences.
    key_added
        ``uns`` key under which the result table is stored.
    inplace
        Store the result in ``tdata.uns`` and append provenance when true.

    Returns
    -------
    pandas.DataFrame
        Indexed by the later sample of each comparison, with subject, state,
        interval, raw ``difference``, ``rate`` and comparison ``mode``
        columns.

    Raises
    ------
    ValidationError
        If the columns are missing or non-finite, subjects have replicate or
        singleton states, or no subject has exactly one baseline sample.
    """
    if not str(key_added).strip():
        raise ValidationError("key_added cannot be empty")
    if baseline is not None:
        if isinstance(baseline, bool):
            raise ValidationError("baseline must be a finite numeric state or None")
        try:
            baseline_value = float(baseline)
        except (TypeError, ValueError) as exc:
            raise ValidationError("baseline must be a finite numeric state or None") from exc
        if not math.isfinite(baseline_value):
            raise ValidationError("baseline must be a finite numeric state or None")
    else:
        baseline_value = None

    observations, value_label, source = _longitudinal_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        group=group,
    )
    records: list[dict[str, object]] = []
    for subject_id, block in observations.groupby("subject", sort=False):
        block = block.copy()
        comparisons: list[tuple[tuple[object, pd.Series], tuple[object, pd.Series]]] = []
        if baseline_value is None:
            comparisons.extend(zip(block.iloc[1:].iterrows(), block.iloc[:-1].iterrows()))
        else:
            baseline_rows = block.loc[block["time"] == baseline_value]
            if baseline_rows.shape[0] != 1:
                raise ValidationError(
                    f"subject {subject_id!r} needs exactly one sample at baseline {baseline_value:g}"
                )
            baseline_row = next(baseline_rows.iterrows())
            comparisons.extend(
                (current, baseline_row)
                for current in block.loc[block["time"] != baseline_value].iterrows()
            )
        for (sample_id, current), (previous_id, previous) in comparisons:
            interval = float(current["time"] - previous["time"])
            if interval == 0:  # duplicates are rejected above; defensive for float edge cases
                raise ValidationError("longitudinal state interval cannot be zero")
            difference = float(current["value"] - previous["value"])
            record: dict[str, object] = {
                "sample": str(sample_id),
                "subject": str(subject_id),
                "time": float(current["time"]),
                "previous_sample": str(previous_id),
                "previous_time": float(previous["time"]),
                "interval": interval,
                "value": float(current["value"]),
                "previous_value": float(previous["value"]),
                "difference": difference,
                "rate": difference / interval,
                "mode": "sequential" if baseline_value is None else "baseline",
                "value_name": value_label,
                "source": source,
            }
            if "group" in observations:
                record["group"] = str(current["group"])
            records.append(record)

    result = pd.DataFrame.from_records(records).set_index("sample")
    result.index.name = "sample"
    numeric = result.select_dtypes(include=[np.number]).to_numpy(dtype=float)
    if result.empty or not np.isfinite(numeric).all():
        raise ValidationError("longitudinal differences produced empty or non-finite evidence")
    if inplace:
        tdata.uns[str(key_added)] = result.copy()
        tdata.record(
            "tl.first_differences",
            subject=subject,
            time=time,
            metric=metric,
            feature=feature,
            layer=layer,
            group=group,
            baseline=baseline_value,
            key_added=str(key_added),
            n_differences=int(result.shape[0]),
            n_subjects=int(result["subject"].nunique()),
        )
    return result


def _name_sequence(values: Sequence[str], *, role: str) -> tuple[str, ...]:
    if isinstance(values, (str, bytes)):
        raise ValidationError(f"{role} must be a sequence of column names, not a string")
    names = tuple(_column_name(value, role=role) for value in values)
    if len(set(names)) != len(names):
        raise ValidationError(f"{role} contains duplicate column names: {list(names)}")
    return names


def _mixed_model_observations(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    metric: str | None,
    feature: str | None,
    layer: str | None,
    covariates: tuple[str, ...],
    categorical: tuple[str, ...],
    reference_levels: Mapping[str, str],
    random_slope: bool,
) -> tuple[pd.DataFrame, str, Literal["obs", "feature"], tuple[str, ...]]:
    """Build a trusted model frame without evaluating user-supplied formulae."""
    if not isinstance(tdata, ThetaData):
        raise ValidationError("linear mixed-effects analysis requires a ThetaData or AnnData")
    subject_key = _column_name(subject, role="subject")
    time_key = _column_name(time, role="time")
    if (metric is None) == (feature is None):
        raise ValidationError("provide exactly one of metric or feature")
    if subject_key == time_key:
        raise ValidationError("subject and time must name different obs columns")
    if subject_key in covariates or time_key in covariates:
        raise ValidationError("covariates must not repeat the subject or time column")
    unknown_categorical = sorted(set(categorical) - set(covariates))
    if unknown_categorical:
        raise ValidationError(
            f"categorical contains columns absent from covariates: {unknown_categorical}"
        )
    unknown_references = sorted(set(reference_levels) - set(covariates))
    if unknown_references:
        raise ValidationError(
            f"reference_levels contains columns absent from covariates: {unknown_references}"
        )

    required = (subject_key, time_key, *covariates)
    missing = [column for column in required if column not in tdata.obs.columns]
    if missing:
        raise ValidationError(
            f"longitudinal obs is missing column(s) {missing}; available: {list(tdata.obs.columns)}"
        )

    frame = pd.DataFrame(index=tdata.obs_names.copy())
    frame.index.name = "sample"
    subject_values = tdata.obs[subject_key]
    if subject_values.isna().any():
        raise ValidationError(f"obs[{subject_key!r}] cannot contain missing subject IDs")
    frame["_tv_subject"] = subject_values.astype(str).str.strip()
    if frame["_tv_subject"].eq("").any():
        raise ValidationError(f"obs[{subject_key!r}] cannot contain empty subject IDs")

    frame["_tv_time"] = pd.to_numeric(tdata.obs[time_key], errors="coerce")
    time_values = frame["_tv_time"].to_numpy(dtype=float)
    if not np.isfinite(time_values).all():
        raise ValidationError(f"obs[{time_key!r}] must contain finite numeric states")
    if np.unique(time_values).size < 2:
        raise ValidationError("time must contain at least two distinct numeric states")

    if metric is not None:
        value_label = _column_name(metric, role="metric")
        if value_label not in tdata.obs.columns:
            raise ValidationError(
                f"obs has no metric {value_label!r}; available: {list(tdata.obs.columns)}"
            )
        frame["_tv_value"] = pd.to_numeric(tdata.obs[value_label], errors="coerce")
        source: Literal["obs", "feature"] = "obs"
    else:
        value_label = _column_name(str(feature), role="feature")
        matrix = tdata.get_matrix(layer)
        if value_label not in matrix.columns:
            raise ValidationError(
                f"feature {value_label!r} is absent from layer {layer!r}; "
                f"available examples: {list(matrix.columns[:5])}"
            )
        frame["_tv_value"] = pd.to_numeric(matrix[value_label], errors="coerce")
        source = "feature"
    response = frame["_tv_value"].to_numpy(dtype=float)
    if not np.isfinite(response).all():
        raise ValidationError(f"longitudinal {source} value {value_label!r} must be finite numeric")
    if np.unique(response).size < 2:
        raise ValidationError("linear mixed-effects response must contain non-zero variation")

    counts = frame.groupby("_tv_subject", sort=False).size()
    if counts.size < 2:
        raise ValidationError("linear mixed-effects analysis requires at least two subjects")
    if (counts < 2).any():
        singletons = counts.index[counts < 2].tolist()[:5]
        raise ValidationError(
            f"every modelled subject needs at least two observations; singleton(s): {singletons}"
        )
    if random_slope:
        distinct_times = frame.groupby("_tv_subject", sort=False)["_tv_time"].nunique()
        if (distinct_times < 2).any():
            invalid = distinct_times.index[distinct_times < 2].tolist()[:5]
            raise ValidationError(
                "a time random slope requires at least two distinct states per subject; "
                f"invalid subject(s): {invalid}"
            )

    categorical_names: list[str] = []
    for position, column in enumerate(covariates):
        source_values = tdata.obs[column]
        if source_values.isna().any():
            raise ValidationError(f"obs[{column!r}] cannot contain missing covariate values")
        alias = f"_tv_cov_{position}"
        force_categorical = column in categorical
        is_continuous = (
            pd.api.types.is_numeric_dtype(source_values)
            and not pd.api.types.is_bool_dtype(source_values)
            and not force_categorical
        )
        if is_continuous:
            numeric = pd.to_numeric(source_values, errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(numeric).all():
                raise ValidationError(f"obs[{column!r}] must contain finite covariate values")
            if np.unique(numeric).size < 2:
                raise ValidationError(f"continuous covariate {column!r} has no variation")
            frame[alias] = numeric
            if column in reference_levels:
                raise ValidationError(
                    f"reference_levels[{column!r}] is invalid for a continuous covariate"
                )
            continue

        categorical_names.append(column)
        strings = source_values.astype(str).str.strip()
        if strings.eq("").any():
            raise ValidationError(f"obs[{column!r}] cannot contain empty covariate values")
        levels = sorted(strings.unique().tolist())
        if len(levels) < 2:
            raise ValidationError(f"categorical covariate {column!r} has fewer than two levels")
        if column in reference_levels:
            reference = str(reference_levels[column])
            if reference not in levels:
                raise ValidationError(
                    f"reference level {reference!r} is absent from covariate {column!r}; "
                    f"available: {levels}"
                )
            levels = [reference, *(level for level in levels if level != reference)]
        frame[alias] = pd.Categorical(strings, categories=levels, ordered=True)

    return frame, value_label, source, tuple(categorical_names)


def _mixed_rhs(aliases: tuple[str, ...], interaction: Literal["none", "time", "all"]) -> str:
    time_alias = "_tv_time"
    if not aliases:
        return time_alias
    if interaction == "all":
        return " * ".join((time_alias, *aliases))
    if interaction == "time":
        return f"{time_alias} * ({' + '.join(aliases)})"
    return " + ".join((time_alias, *aliases))


def _display_term(term: str, aliases: Mapping[str, str]) -> str:
    display = str(term)
    for alias, original in sorted(aliases.items(), key=lambda item: len(item[0]), reverse=True):
        display = display.replace(alias, original)
    return display


def _finite_table(frame: pd.DataFrame, *, role: str) -> None:
    numeric = frame.select_dtypes(include=[np.number]).to_numpy(dtype=float)
    if numeric.size and not np.isfinite(numeric).all():
        raise ValidationError(f"linear mixed-effects {role} contains non-finite values")


def linear_mixed_effects(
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
    interaction: Literal["none", "time", "all"] = "time",
    random_slope: bool = False,
    reml: bool = True,
    optimizer: Literal["bfgs", "cg", "powell"] = "bfgs",
    confidence: float = 0.95,
    require_convergence: bool = True,
    key_added: str = K.LONGITUDINAL_MIXED_EFFECTS,
    inplace: bool = True,
) -> LinearMixedEffectsResult:
    """Fit a Gaussian linear mixed-effects model with trusted structure.

    A random intercept is always fitted for ``subject``. Set ``random_slope``
    to add a correlated subject-specific slope for numeric ``time``. Fixed
    covariates are inferred as continuous when their dtype is numeric and as
    categorical otherwise; numeric columns listed in ``categorical`` are
    treated as factors. Categorical levels are sorted deterministically unless
    ``reference_levels`` explicitly chooses the reference.

    The function intentionally accepts structured columns and interaction
    modes instead of a Patsy formula. This prevents metadata strings from
    becoming executable model syntax. ``interaction='all'`` matches the full
    factorial fixed-effect construction used by q2-longitudinal, while
    ``'time'`` includes only time-by-covariate interactions and ``'none'`` is
    additive.

    Requires the optional ``thetaverse[longitudinal]`` extra. Missing values,
    rank-deficient fixed designs, non-finite fits and failed convergence are
    rejected rather than silently reported as scientific results.

    Parameters
    ----------
    tdata
        Repeated-measures table with one row per subject/state sample.
    subject
        ``obs`` column with the subject ID; a random intercept is fitted per
        subject and every subject needs at least two observations.
    time
        ``obs`` column with finite numeric state values.
    metric
        Numeric ``obs`` column used as the response. Exactly one of
        ``metric`` or ``feature`` is required.
    feature
        Feature column of ``X``/``layer`` used as the response. Exactly one
        of ``metric`` or ``feature`` is required.
    layer
        Matrix to read ``feature`` from. Defaults to ``X``.
    covariates
        ``obs`` columns added as fixed effects.
    categorical
        Subset of ``covariates`` forced to factor encoding.
    reference_levels
        Optional mapping from a categorical covariate to its reference level.
    interaction
        ``'none'`` for additive effects, ``'time'`` for time-by-covariate
        interactions, or ``'all'`` for the full factorial construction.
    random_slope
        Add a subject-specific random slope for ``time``.
    reml
        Use restricted maximum likelihood when true, ML otherwise.
    optimizer
        Backend optimizer: ``'bfgs'``, ``'cg'`` or ``'powell'``.
    confidence
        Two-sided confidence level for coefficient intervals, strictly
        between zero and one.
    require_convergence
        Raise instead of returning a result when the optimizer fails to
        converge.
    key_added
        ``uns`` key under which the result mapping is stored.
    inplace
        Store the result in ``tdata.uns`` and append provenance when true.

    Returns
    -------
    LinearMixedEffectsResult
        Fixed-effect ``coefficients`` with confidence intervals,
        ``variance_components`` for the random effects and residual,
        per-observation fits, and the serialisable ``diagnostics`` mapping.

    Raises
    ------
    ValidationError
        If the design is invalid or rank deficient, the response has no
        variation, or the fit is non-finite or fails to converge while
        ``require_convergence`` is set.
    """
    covariate_names = _name_sequence(covariates, role="covariates")
    categorical_names = _name_sequence(categorical, role="categorical")
    references = {
        _column_name(str(column), role="reference_levels key"): str(level)
        for column, level in dict(reference_levels or {}).items()
    }
    if interaction not in {"none", "time", "all"}:
        raise ValidationError("interaction must be one of 'none', 'time', or 'all'")
    if optimizer not in {"bfgs", "cg", "powell"}:
        raise ValidationError("optimizer must be one of 'bfgs', 'cg', or 'powell'")
    if isinstance(random_slope, np.bool_):
        random_slope = bool(random_slope)
    if not isinstance(random_slope, bool):
        raise ValidationError("random_slope must be a boolean")
    if isinstance(reml, np.bool_):
        reml = bool(reml)
    if not isinstance(reml, bool):
        raise ValidationError("reml must be a boolean")
    if isinstance(require_convergence, np.bool_):
        require_convergence = bool(require_convergence)
    if not isinstance(require_convergence, bool):
        raise ValidationError("require_convergence must be a boolean")
    if isinstance(confidence, bool) or not math.isfinite(float(confidence)):
        raise ValidationError("confidence must be finite and strictly between zero and one")
    confidence_value = float(confidence)
    if not 0 < confidence_value < 1:
        raise ValidationError("confidence must be finite and strictly between zero and one")
    key = str(key_added).strip()
    if not key:
        raise ValidationError("key_added cannot be empty")

    frame, value_label, source, inferred_categorical = _mixed_model_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        covariates=covariate_names,
        categorical=categorical_names,
        reference_levels=references,
        random_slope=random_slope,
    )
    aliases = tuple(f"_tv_cov_{position}" for position in range(len(covariate_names)))
    alias_to_display = {
        "_tv_value": value_label,
        "_tv_time": _column_name(time, role="time"),
        **dict(zip(aliases, covariate_names)),
    }
    rhs = _mixed_rhs(aliases, interaction)
    backend_formula = f"_tv_value ~ {rhs}"
    display_formula = _display_term(backend_formula, alias_to_display)
    random_formula = "~_tv_time" if random_slope else "1"

    statsmodels = require("statsmodels", purpose="to fit longitudinal linear mixed-effects models")
    formula_api = require(
        "statsmodels.formula.api",
        purpose="to fit longitudinal linear mixed-effects models",
    )
    captured: list[str] = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = formula_api.mixedlm(
                backend_formula,
                frame,
                groups=frame["_tv_subject"],
                re_formula=random_formula,
                missing="raise",
            )
            design = np.asarray(model.exog, dtype=float)
            design_rank = int(np.linalg.matrix_rank(design))
            if design_rank != design.shape[1]:
                raise ValidationError(
                    "linear mixed-effects fixed design is rank deficient: "
                    f"rank {design_rank} for {design.shape[1]} columns"
                )
            fit = model.fit(reml=reml, method=optimizer)
        captured = list(dict.fromkeys(str(item.message) for item in caught))
    except ValidationError:
        raise
    except (np.linalg.LinAlgError, ValueError) as exc:
        raise ValidationError(
            "linear mixed-effects model could not be fitted; check collinearity, "
            f"within-subject replication, and random effects ({exc})"
        ) from exc

    converged = bool(fit.converged)
    if require_convergence and not converged:
        detail = f"; backend warnings: {' | '.join(captured)}" if captured else ""
        raise ValidationError(f"linear mixed-effects optimizer did not converge{detail}")
    log_likelihood = float(fit.llf)
    residual_variance = float(fit.scale)
    if not math.isfinite(log_likelihood) or not math.isfinite(residual_variance):
        raise ValidationError("linear mixed-effects fit has non-finite likelihood or variance")
    if residual_variance <= 0:
        raise ValidationError("linear mixed-effects residual variance must be positive")

    fixed_names = list(model.exog_names)
    interval = fit.conf_int(alpha=1.0 - confidence_value).loc[fixed_names]
    coefficients = pd.DataFrame(
        {
            "estimate": fit.fe_params.loc[fixed_names].to_numpy(dtype=float),
            "std_error": fit.bse_fe.loc[fixed_names].to_numpy(dtype=float),
            "z_value": fit.tvalues.loc[fixed_names].to_numpy(dtype=float),
            "p_value": fit.pvalues.loc[fixed_names].to_numpy(dtype=float),
            "ci_lower": interval.iloc[:, 0].to_numpy(dtype=float),
            "ci_upper": interval.iloc[:, 1].to_numpy(dtype=float),
        },
        index=pd.Index(
            [_display_term(name, alias_to_display) for name in fixed_names], name="term"
        ),
    )
    _finite_table(coefficients, role="coefficient table")

    covariance = pd.DataFrame(fit.cov_re)
    covariance_names = [
        _display_term("random_intercept" if str(name) == "Group" else str(name), alias_to_display)
        for name in covariance.index
    ]
    variance_records: list[dict[str, Any]] = []
    standard_errors = np.asarray(fit.bse_re, dtype=float)
    error_position = 0
    for row in range(covariance.shape[0]):
        for covariance_column in range(row + 1):
            first = covariance_names[row]
            second = covariance_names[covariance_column]
            suffix = "variance" if row == covariance_column else "covariance"
            component = first if row == covariance_column else f"{second}__{first}"
            variance_records.append(
                {
                    "component": f"{component}_{suffix}",
                    "estimate": float(covariance.iloc[row, covariance_column]),
                    "std_error": float(standard_errors[error_position]),
                    "kind": "random_effect",
                }
            )
            error_position += 1
    variance_records.append(
        {
            "component": "residual_variance",
            "estimate": residual_variance,
            "std_error": 0.0,
            "kind": "residual",
        }
    )
    variance_components = pd.DataFrame.from_records(variance_records).set_index("component")
    _finite_table(variance_components, role="variance table")
    random_diagonal = [
        float(covariance.iloc[position, position]) for position in range(covariance.shape[0])
    ]
    if any(value < -1e-10 for value in random_diagonal):
        raise ValidationError("linear mixed-effects random-effect variance is negative")

    fixed_fitted = np.asarray(fit.predict(), dtype=float)
    try:
        conditional_fitted = np.asarray(fit.fittedvalues, dtype=float)
    except ValueError as exc:
        conditional_fitted = fixed_fitted.copy()
        captured.append(
            "subject-conditional random effects were unavailable; population fits were used "
            f"({exc})"
        )
    observed = frame["_tv_value"].to_numpy(dtype=float)
    observation_table = pd.DataFrame(
        {
            "subject": frame["_tv_subject"].astype(str).to_numpy(),
            "time": frame["_tv_time"].to_numpy(dtype=float),
            "observed": observed,
            "population_fitted": fixed_fitted,
            "conditional_fitted": conditional_fitted,
            "residual": observed - conditional_fitted,
            "value_name": value_label,
            "source": source,
        },
        index=pd.Index(frame.index.astype(str), name="sample"),
    )
    for position, column in enumerate(covariate_names):
        values = frame[f"_tv_cov_{position}"]
        observation_table[column] = (
            values.astype(object).astype(str).to_numpy()
            if column in inferred_categorical
            else values.to_numpy(dtype=float)
        )
    _finite_table(observation_table, role="observation table")

    diagnostics: dict[str, Any] = {
        "backend": "statsmodels",
        "backend_version": str(statsmodels.__version__),
        "formula": display_formula,
        "formula_interface": "trusted-structured-v1",
        "interaction": interaction,
        "optimizer": optimizer,
        "reml": reml,
        "random_intercept": True,
        "random_slope": random_slope,
        "converged": converged,
        "n_observations": int(fit.nobs),
        "n_subjects": int(frame["_tv_subject"].nunique()),
        "n_fixed_coefficients": int(coefficients.shape[0]),
        "fixed_design_rank": design_rank,
        "log_likelihood": log_likelihood,
        "residual_variance": residual_variance,
        "confidence": confidence_value,
        "categorical_covariates": list(inferred_categorical),
        "reference_levels": references,
        "warnings": list(dict.fromkeys(captured)),
    }
    for name in ("aic", "bic"):
        value = float(getattr(fit, name))
        if math.isfinite(value):
            diagnostics[name] = value

    result = LinearMixedEffectsResult(
        coefficients=coefficients,
        variance_components=variance_components,
        observations=observation_table,
        diagnostics=diagnostics,
    )
    if inplace:
        tdata.uns[key] = result.to_dict()
        tdata.record(
            "tl.linear_mixed_effects",
            subject=subject,
            time=time,
            metric=metric,
            feature=feature,
            layer=layer,
            covariates=list(covariate_names),
            categorical=list(categorical_names),
            reference_levels=references,
            interaction=interaction,
            random_slope=random_slope,
            reml=reml,
            optimizer=optimizer,
            confidence=confidence_value,
            require_convergence=require_convergence,
            key_added=key,
            converged=converged,
            n_observations=int(fit.nobs),
            n_subjects=int(frame["_tv_subject"].nunique()),
        )
    return result


def time_varying_exposure_effects(
    tdata: ThetaData,
    *,
    subject: str,
    time: str,
    exposure: str,
    metric: str | None = None,
    feature: str | None = None,
    layer: str | None = None,
    covariates: Sequence[str] = (),
    categorical: Sequence[str] = (),
    reference_levels: Mapping[str, str] | None = None,
    random_slope: bool = False,
    reml: bool = True,
    optimizer: Literal["bfgs", "cg", "powell"] = "bfgs",
    confidence: float = 0.95,
    require_convergence: bool = True,
    allow_time_invariant: bool = False,
    key_added: str = K.TIME_VARYING_EXPOSURE,
    inplace: bool = True,
) -> TimeVaryingExposureResult:
    """Fit an explicit within--between model for a time-varying exposure.

    ``exposure`` must be a finite numeric ``obs`` column observed at every
    subject/state.  The model includes ``exposure_within`` (the deviation from
    each subject's mean exposure) and ``exposure_between`` (the subject mean),
    in addition to time and any structured covariates.  Subjects with no
    exposure change are rejected by default; set ``allow_time_invariant=True``
    only when that population is scientifically intended.  A random intercept
    is always fitted, with an optional time random slope.

    This is an associational model, not causal inference. Missing exposure
    values, duplicated subject/time states, rank-deficient designs and failed
    convergence are rejected rather than imputed or presented as evidence.
    The statsmodels backend is installed with ``thetaverse[longitudinal]``.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError("time-varying exposure analysis requires a ThetaData or AnnData")
    exposure_key = _column_name(exposure, role="exposure")
    subject_key = _column_name(subject, role="subject")
    time_key = _column_name(time, role="time")
    if exposure_key in {subject_key, time_key}:
        raise ValidationError("exposure must be a distinct obs column from subject and time")
    if metric is not None and exposure_key == _column_name(metric, role="metric"):
        raise ValidationError("exposure must be distinct from the model response metric")
    if exposure_key not in tdata.obs.columns:
        raise ValidationError(
            f"obs has no exposure {exposure_key!r}; available: {list(tdata.obs.columns)}"
        )
    if isinstance(allow_time_invariant, np.bool_):
        allow_time_invariant = bool(allow_time_invariant)
    if not isinstance(allow_time_invariant, bool):
        raise ValidationError("allow_time_invariant must be a boolean")
    key = str(key_added).strip()
    if not key:
        raise ValidationError("key_added cannot be empty")

    exposure_values = pd.to_numeric(tdata.obs[exposure_key], errors="coerce")
    values = exposure_values.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValidationError(f"obs[{exposure_key!r}] must contain finite numeric exposure values")
    if np.unique(values).size < 2:
        raise ValidationError("time-varying exposure must contain at least two distinct values")

    # Validate the full longitudinal response/design once, then derive the
    # decomposition using the same subject labels that the model backend sees.
    base, _value_label, _source, _ = _mixed_model_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        covariates=(),
        categorical=(),
        reference_levels={},
        random_slope=random_slope,
    )
    subject_values = base["_tv_subject"]
    aligned_exposure = exposure_values.reindex(base.index)
    if aligned_exposure.isna().any():
        raise ValidationError("exposure values could not be aligned to longitudinal samples")
    exposure_between = aligned_exposure.groupby(subject_values, sort=False).transform("mean")
    exposure_within = aligned_exposure - exposure_between
    subject_within = exposure_within.groupby(subject_values, sort=False).transform(
        lambda series: np.any(np.abs(series.to_numpy(dtype=float)) > 1e-12)
    )
    changed_subjects = int(subject_within.groupby(subject_values, sort=False).first().sum())
    if not allow_time_invariant and changed_subjects < int(subject_values.nunique()):
        invariant = (
            subject_within.groupby(subject_values, sort=False)
            .first()
            .loc[lambda series: ~series]
            .index.tolist()[:5]
        )
        raise ValidationError(
            "exposure must vary within every subject; time-invariant subject(s): "
            f"{invariant}. Set allow_time_invariant=True to retain them explicitly."
        )
    if np.unique(exposure_between.to_numpy(dtype=float)).size < 2:
        raise ValidationError("exposure_between has no between-subject variation")

    # Work on a deep copy so generated decomposition columns never leak into
    # the user's metadata. The existing trusted mixed-effects implementation
    # performs all backend fitting, convergence and finite-result checks.
    work = tdata.copy()
    # Series assignment is label-aligned because ``base`` is sorted by
    # subject/time while the input metadata may use an arbitrary row order.
    work.obs["__tv_exposure_within"] = exposure_within.astype(float)
    work.obs["__tv_exposure_between"] = exposure_between.astype(float)
    user_covariates = _name_sequence(covariates, role="covariates")
    user_categorical = _name_sequence(categorical, role="categorical")
    reserved = {
        "__tv_exposure_within",
        "__tv_exposure_between",
        "exposure_within",
        "exposure_between",
    }
    if reserved.intersection(user_covariates):
        raise ValidationError("covariates cannot use reserved exposure decomposition names")
    if reserved.intersection(user_categorical):
        raise ValidationError("categorical cannot use reserved exposure decomposition names")
    model = linear_mixed_effects(
        work,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        covariates=("__tv_exposure_within", "__tv_exposure_between", *user_covariates),
        categorical=user_categorical,
        reference_levels=reference_levels,
        interaction="none",
        random_slope=random_slope,
        reml=reml,
        optimizer=optimizer,
        confidence=confidence,
        require_convergence=require_convergence,
        key_added=key,
        inplace=False,
    )
    coefficients = model.coefficients.copy(deep=True)
    coefficients.index = pd.Index(
        [
            str(term)
            .replace("__tv_exposure_within", "exposure_within")
            .replace("__tv_exposure_between", "exposure_between")
            for term in coefficients.index
        ],
        name=coefficients.index.name,
    )
    observations = model.observations.copy(deep=True)
    observations["exposure"] = exposure_values.reindex(observations.index).to_numpy(dtype=float)
    observations = observations.rename(
        columns={
            "__tv_exposure_within": "exposure_within",
            "__tv_exposure_between": "exposure_between",
        }
    )
    diagnostics = dict(model.diagnostics)
    if "formula" in diagnostics:
        diagnostics["formula"] = (
            str(diagnostics["formula"])
            .replace("__tv_exposure_within", "exposure_within")
            .replace("__tv_exposure_between", "exposure_between")
        )
    diagnostics.update(
        {
            "model": "time_varying_exposure_within_between",
            "exposure": exposure_key,
            "exposure_transform": "subject_mean_decomposition",
            "allow_time_invariant": allow_time_invariant,
            "n_subjects_within_variation": changed_subjects,
            "n_subjects_time_invariant": int(subject_values.nunique()) - changed_subjects,
            "causal_interpretation": "associational_only",
            "missingness": "rejected_not_imputed",
        }
    )
    result = TimeVaryingExposureResult(
        coefficients=coefficients,
        variance_components=model.variance_components,
        observations=observations,
        diagnostics=diagnostics,
    )
    if inplace:
        tdata.uns[key] = result.to_dict()
        tdata.record(
            "tl.time_varying_exposure_effects",
            subject=subject,
            time=time,
            exposure=exposure_key,
            metric=metric,
            feature=feature,
            layer=layer,
            covariates=list(user_covariates),
            categorical=list(user_categorical),
            random_slope=random_slope,
            reml=reml,
            optimizer=optimizer,
            confidence=float(confidence),
            require_convergence=require_convergence,
            allow_time_invariant=allow_time_invariant,
            key_added=key,
            converged=bool(diagnostics.get("converged", False)),
            n_observations=int(diagnostics.get("n_observations", observations.shape[0])),
            n_subjects=int(diagnostics.get("n_subjects", subject_values.nunique())),
        )
    return result
