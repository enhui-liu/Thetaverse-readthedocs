"""Dirichlet-multinomial composition diagnostics.

The implementations in this module are explicit adapters around the
scikit-bio 0.7.1+ composition API.  They complement the original ANCOM and
ANCOM-BC boundaries: ``structural_zeros`` diagnoses group-specific absence on
the original zero pattern, while ``dirmult_ttest`` provides a posterior-draw
two-group contrast similar in spirit to ALDEx2.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.thetadata import ThetaData

__all__ = ["structural_zeros", "dirmult_ttest", "DIRMULT_P_ADJUST"]

_logger = get_logger(__name__)

DIRMULT_P_ADJUST: tuple[str | None, ...] = (
    "holm",
    "holm-bonferroni",
    "bh",
    "fdr_bh",
    "benjamini-hochberg",
    None,
)


def _positive(value: float, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float)):
        raise ValidationError(f"{name} must be a finite positive number")
    result = float(value)
    if not np.isfinite(result) or result <= 0:
        raise ValidationError(f"{name} must be a finite positive number")
    return result


def _matrix(tdata: ThetaData, layer: str | None, method: str) -> tuple[pd.DataFrame, np.ndarray]:
    try:
        frame = tdata.get_matrix(layer)
        values = frame.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"{method} requires a numeric abundance matrix") from exc
    if values.ndim != 2 or values.shape[1] == 0:
        raise ValidationError(f"{method} requires at least one feature")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError(f"{method} requires finite, non-negative abundances")
    return frame, values


def _backend(name: str):
    module = require(
        "skbio.stats.composition",
        purpose=f"to run {name} (install thetaverse[composition])",
    )
    function = getattr(module, name, None)
    if not callable(function):
        raise ValidationError(
            f"installed scikit-bio does not expose {name}; install scikit-bio>=0.7.1"
        )
    return function


def structural_zeros(
    tdata: ThetaData,
    *,
    group_key: str,
    layer: str | None = None,
    neg_lb: bool = False,
    key_added: str = K.STRUCTURAL_ZEROS,
    inplace: bool = True,
) -> pd.DataFrame:
    """Identify features that are structurally absent in sample groups.

    The test is applied to the original abundance matrix, before any
    pseudocount.  A ``True`` cell means that the feature is a structural zero
    for that group.  This is a diagnostic, not an automatic filter: callers
    should decide whether a feature should be removed from downstream models.
    The operation is backed by :func:`skbio.stats.composition.struc_zero` and
    requires scikit-bio >=0.7.1.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"structural_zeros requires ThetaData, got {type(tdata).__name__}")
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if not isinstance(neg_lb, (bool, np.bool_)):
        raise ValidationError("neg_lb must be a boolean")
    frame, values = _matrix(tdata, layer, "structural_zeros")
    labels = tdata.obs[group_key]
    if labels.isna().any():
        raise ValidationError(f"obs[{group_key!r}] contains missing group labels")
    groups = pd.unique(labels).tolist()
    if len(groups) < 2:
        raise ValidationError("structural_zeros needs at least two groups")
    if (values.sum(axis=1) <= 0).any():
        raise ValidationError("structural_zeros requires every sample to have positive depth")
    backend = _backend("struc_zero")
    metadata = labels.to_frame(name=group_key)
    backend_frame = (
        frame
        if isinstance(frame, pd.DataFrame)
        else pd.DataFrame(values, index=tdata.obs_names, columns=tdata.var_names)
    )
    try:
        raw = backend(backend_frame, metadata, group_key, neg_lb=bool(neg_lb))
    except Exception as exc:
        raise ValidationError(f"scikit-bio struc_zero failed for {group_key!r}: {exc}") from exc
    if not isinstance(raw, pd.DataFrame):
        raise ValidationError("scikit-bio struc_zero returned an unexpected object")
    result = raw.copy()
    # scikit-bio returns an unnamed feature-by-group frame; preserve that
    # shape so callers can compare the diagnostic directly with the backend.
    result.index = pd.Index([str(feature) for feature in result.index])
    result.columns = pd.Index([str(group) for group in result.columns])
    result = result.astype(bool)
    result.attrs.update(
        {
            "method": "structural_zeros",
            "backend": "scikit-bio",
            "group_key": group_key,
            "layer": layer,
            "neg_lb": bool(neg_lb),
            "n_structural_zero_cells": int(result.to_numpy(dtype=bool).sum()),
        }
    )
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.structural_zeros",
            group_key=group_key,
            layer=layer,
            neg_lb=bool(neg_lb),
            key_added=key_added,
            backend="scikit-bio",
            notes=(
                f"{int(result.to_numpy(dtype=bool).sum())} structural-zero cells across "
                f"{result.shape[0]} features and {result.shape[1]} groups"
            ),
        )
    _logger.info(
        "structural_zeros: %d cell(s) across %d features and %d groups",
        int(result.to_numpy(dtype=bool).sum()),
        result.shape[0],
        result.shape[1],
    )
    return result


def _normalise_dirmult(result: object, *, alpha: float) -> pd.DataFrame:
    if not isinstance(result, pd.DataFrame):
        raise ValidationError(
            "scikit-bio dirmult_ttest returned an unexpected object; expected a DataFrame"
        )
    frame = result.copy()
    if frame.index.name is not None and frame.index.name not in frame.columns:
        frame = frame.reset_index()
    frame = frame.rename(
        columns={
            "FeatureID": "feature",
            "Covariate": "covariate",
            "Reps": "draws_supported",
            "T-statistic": "statistic",
            "Log2(FC)": "log2_fold_change",
            "CI(2.5)": "ci_low",
            "CI(97.5)": "ci_high",
        }
    )
    if "feature" not in frame.columns:
        if frame.index.name is None and not isinstance(frame.index, pd.RangeIndex):
            frame = frame.reset_index(names="feature")
        else:
            raise ValidationError("scikit-bio dirmult_ttest result has no feature identifier")
    required = {"log2_fold_change", "ci_low", "ci_high", "pvalue", "qvalue"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValidationError(f"scikit-bio dirmult_ttest result is missing columns: {missing}")
    if "Signif" not in frame.columns:
        frame["Signif"] = (pd.to_numeric(frame["qvalue"], errors="coerce") <= alpha) & (
            (pd.to_numeric(frame["ci_low"], errors="coerce") > 0)
            | (pd.to_numeric(frame["ci_high"], errors="coerce") < 0)
        )
    frame["feature"] = frame["feature"].astype(str)
    for column in ("statistic", "log2_fold_change", "ci_low", "ci_high", "pvalue", "qvalue"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame["Signif"] = frame["Signif"].fillna(False).astype(bool)
    frame["significant"] = frame["Signif"]
    leading = [
        "feature",
        "covariate",
        "draws_supported",
        "statistic",
        "log2_fold_change",
        "ci_low",
        "ci_high",
        "pvalue",
        "qvalue",
        "Signif",
        "significant",
    ]
    ordered = [column for column in leading if column in frame.columns]
    ordered.extend(column for column in frame.columns if column not in ordered)
    return frame.loc[:, ordered].reset_index(drop=True)


def dirmult_ttest(
    tdata: ThetaData,
    *,
    group_key: str,
    treatment: object | None = None,
    reference: object | None = None,
    layer: str | None = None,
    pseudocount: float | Literal["auto"] = 0.5,
    draws: int = 128,
    p_adjust: str | None = "holm",
    seed: int | None = None,
    key_added: str = K.DIRMULT_TTEST,
    inplace: bool = True,
) -> pd.DataFrame:
    """Run a scikit-bio Dirichlet-multinomial two-group composition test.

    ``treatment`` is compared with ``reference``; when ``reference`` is
    omitted, all non-treatment groups are combined. If treatment is omitted,
    the first group in deterministic string order is used. The backend draws
    posterior compositions and reports CLR log2 fold changes, confidence
    intervals, Welch statistics and corrected q-values. This is an explicit
    ALDEx2-like boundary, not a claim of R/ALDEx2 bitwise equivalence.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"dirmult_ttest requires ThetaData, got {type(tdata).__name__}")
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if p_adjust is not None and (not isinstance(p_adjust, str) or not p_adjust.strip()):
        raise ValidationError("p_adjust must be a non-empty method name or None")
    if isinstance(draws, (bool, np.bool_)) or not isinstance(draws, int) or draws < 2:
        raise ValidationError("draws must be an integer >= 2")
    if seed is not None and (
        isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
    ):
        raise ValidationError("seed must be an integer or None")
    frame, values = _matrix(tdata, layer, "dirmult_ttest")
    if (values.sum(axis=1) <= 0).any():
        raise ValidationError("dirmult_ttest requires every sample to have positive depth")
    labels = tdata.obs[group_key]
    if labels.isna().any():
        raise ValidationError(f"obs[{group_key!r}] contains missing group labels")
    groups = pd.unique(labels).tolist()
    if len(groups) < 2:
        raise ValidationError("dirmult_ttest needs at least two groups")
    by_text = sorted(groups, key=lambda value: str(value))
    effective_treatment = by_text[0] if treatment is None else treatment
    if effective_treatment not in groups:
        raise ValidationError(
            f"treatment group {effective_treatment!r} is not present; available: {groups}"
        )
    if reference is not None and reference not in groups:
        raise ValidationError(f"reference group {reference!r} is not present; available: {groups}")
    if reference is not None and effective_treatment == reference:
        raise ValidationError("treatment and reference groups must differ")
    treatment_size = int((labels == effective_treatment).sum())
    if treatment_size < 2:
        raise ValidationError("treatment group needs at least two samples")
    if reference is None:
        reference_size = int((labels != effective_treatment).sum())
    else:
        reference_size = int((labels == reference).sum())
    if reference_size < 2:
        raise ValidationError("reference group needs at least two samples")
    if pseudocount == "auto":
        positive = values[values > 0]
        offset = float(positive.min() / 2.0) if positive.size else 0.5
    else:
        offset = _positive(pseudocount, "pseudocount")
    backend = _backend("dirmult_ttest")
    grouping = labels.copy()
    backend_frame = (
        frame
        if isinstance(frame, pd.DataFrame)
        else pd.DataFrame(values, index=tdata.obs_names, columns=tdata.var_names)
    )
    try:
        raw = backend(
            backend_frame,
            grouping,
            treatment=effective_treatment,
            reference=reference,
            pseudocount=offset,
            draws=draws,
            p_adjust=p_adjust,
            seed=None if seed is None else int(seed),
        )
    except Exception as exc:
        raise ValidationError(
            f"scikit-bio dirmult_ttest failed for group {group_key!r}: {exc}"
        ) from exc
    result = _normalise_dirmult(raw, alpha=0.05)
    result.insert(1, "treatment", str(effective_treatment))
    result.insert(2, "reference", "rest" if reference is None else str(reference))
    result.attrs.update(
        {
            "method": "dirmult_ttest",
            "backend": "scikit-bio",
            "group_key": group_key,
            "treatment": effective_treatment,
            "reference": reference,
            "layer": layer,
            "pseudocount": offset,
            "draws": draws,
            "p_adjust": p_adjust,
            "seed": None if seed is None else int(seed),
            "n_treatment": treatment_size,
            "n_reference": reference_size,
        }
    )
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.dirmult_ttest",
            group_key=group_key,
            treatment=effective_treatment,
            reference=reference,
            layer=layer,
            pseudocount=offset,
            draws=draws,
            p_adjust=p_adjust,
            seed=None if seed is None else int(seed),
            key_added=key_added,
            backend="scikit-bio",
            notes=(
                f"{treatment_size} treatment and {reference_size} reference samples; "
                f"{int(result['significant'].sum())}/{len(result)} features significant"
            ),
        )
    _logger.info("dirmult_ttest: %d feature result(s)", len(result))
    return result
