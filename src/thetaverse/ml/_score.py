"""Transparent feature-set scores for metagenomic samples."""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["score_features", "FEATURE_SCORE_NORMALIZATIONS", "FEATURE_SCORE_MISSING"]

_logger = get_logger(__name__)

FEATURE_SCORE_NORMALIZATIONS: tuple[str, ...] = ("none", "relative_abundance", "log1p")
FEATURE_SCORE_MISSING: tuple[str, ...] = ("error", "drop")
_NAME_PATTERN = r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$"


def _feature_names(tdata: ThetaData, layer: str | None) -> tuple[list[str], Any]:
    """Return feature labels and a dense frame or sparse CSR matrix."""
    if isinstance(tdata, SparseThetaData):
        try:
            matrix = tdata.to_scipy(layer)
        except (TypeError, ValueError) as exc:
            raise ValidationError("score_features requires a numeric matrix") from exc
        if matrix.data.size and not np.isfinite(matrix.data).all():
            raise ValidationError("score_features requires finite matrix values")
        return [str(value) for value in tdata.var_names], matrix
    try:
        frame = tdata.get_matrix(layer)
        values = frame.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("score_features requires a numeric matrix") from exc
    if not np.isfinite(values).all():
        raise ValidationError("score_features requires finite matrix values")
    return [str(value) for value in frame.columns], values


def _normalise_feature_sets(
    feature_sets: Mapping[str, Sequence[str] | str],
    *,
    feature_names: Sequence[str],
    missing: str,
    label: str,
) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    """Validate one named target/control-set mapping and retain omissions."""
    if not isinstance(feature_sets, Mapping) or not feature_sets:
        raise ValidationError(f"{label} must be a non-empty mapping of names to features")
    known = set(feature_names)
    normalised: dict[str, list[str]] = {}
    missing_by_set: dict[str, list[str]] = {}
    for raw_name, raw_features in feature_sets.items():
        if not isinstance(raw_name, str) or not raw_name:
            raise ValidationError(f"{label} names must be non-empty strings")
        if not re.fullmatch(_NAME_PATTERN, raw_name):
            raise ValidationError(
                f"{label} name {raw_name!r} must match [A-Za-z0-9][A-Za-z0-9_.-]{{0,127}}"
            )
        if isinstance(raw_features, str):
            values = [raw_features]
        elif isinstance(raw_features, Sequence) and not isinstance(raw_features, (bytes, str)):
            values = list(raw_features)
        else:
            raise ValidationError(f"{label}[{raw_name!r}] must be a sequence of feature names")
        if not values:
            raise ValidationError(f"{label}[{raw_name!r}] must contain at least one feature")
        if any(not isinstance(value, str) or not value for value in values):
            raise ValidationError(f"{label}[{raw_name!r}] must contain non-empty strings")
        if len(set(values)) != len(values):
            raise ValidationError(f"{label}[{raw_name!r}] contains duplicate features")
        missing_values = [value for value in values if value not in known]
        if missing_values and missing == "error":
            raise ValidationError(
                f"{label}[{raw_name!r}] contains unknown feature(s): {missing_values[:5]}"
            )
        kept = [value for value in values if value in known]
        if not kept:
            raise ValidationError(
                f"{label}[{raw_name!r}] has no features present in the assay after missing='drop'"
            )
        normalised[raw_name] = kept
        missing_by_set[raw_name] = missing_values
    return normalised, missing_by_set


def _mean_selected(matrix: Any, indices: Sequence[int], *, sparse: bool) -> np.ndarray:
    """Return the per-sample mean across the selected feature columns."""
    if sparse:
        return np.asarray(matrix[:, list(indices)].mean(axis=1)).ravel()
    return np.asarray(matrix[:, list(indices)].mean(axis=1), dtype=float).ravel()


def score_features(
    tdata: ThetaData,
    feature_sets: Mapping[str, Sequence[str] | str],
    *,
    control_sets: Mapping[str, Sequence[str] | str] | None = None,
    layer: str | None = None,
    normalization: Literal["none", "relative_abundance", "log1p"] = "relative_abundance",
    missing: Literal["error", "drop"] = "error",
    key_added: str = K.FEATURE_SCORES,
    inplace: bool = True,
) -> pd.DataFrame:
    """Score named feature sets for every sample.

    Each score is the mean transformed abundance of a target feature set. If a
    matching entry is supplied in ``control_sets``, the mean of that control
    set is subtracted. No control set is silently sampled, and all
    target/control membership and missing IDs are retained in metadata.

    Parameters
    ----------
    tdata
        Samples-by-features assay. Dense and :class:`SparseThetaData` inputs
        use the same calculations.
    feature_sets
        Mapping from a stable score name to one or more feature IDs. Names are
        also used as the returned table columns and must match the portable
        ``[A-Za-z0-9][A-Za-z0-9_.-]{0,127}`` contract.
    control_sets
        Optional mapping from score name to explicit background features. A
        missing entry means an un-centred target mean; an empty explicit set is
        rejected. Control and target features may not overlap.
    layer
        Matrix layer to score; ``None`` selects ``X``.
    normalization
        ``"relative_abundance"`` (default) divides each sample by its total;
        ``"log1p"`` applies ``log1p`` to non-negative values; ``"none"`` uses
        the selected values as supplied.
    missing
        ``"error"`` (default) rejects absent feature IDs. ``"drop"`` records
        and excludes absent IDs, while still requiring each set to retain one
        feature.
    key_added
        ``uns`` key for the score table. In-place calls also write
        ``{key_added}_{name}`` columns to ``obs`` and a
        ``{key_added}_metadata`` contract to ``uns``.
    inplace
        Store scores, metadata and provenance on ``tdata`` when true.

    Returns
    -------
    pandas.DataFrame
        Sample-indexed score columns. With controls, each value is
        ``mean(target) - mean(control)``; without controls it is ``mean(target)``.

    Raises
    ------
    ValidationError
        If feature-set names/memberships, matrix values or normalization
        assumptions violate the explicit scoring contract.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError("score_features requires a ThetaData")
    if normalization not in FEATURE_SCORE_NORMALIZATIONS:
        raise ValidationError(
            f"Unknown normalization {normalization!r}; available: {list(FEATURE_SCORE_NORMALIZATIONS)}"
        )
    if missing not in FEATURE_SCORE_MISSING:
        raise ValidationError(
            f"Unknown missing policy {missing!r}; available: {list(FEATURE_SCORE_MISSING)}"
        )
    if not isinstance(key_added, str) or not re.fullmatch(_NAME_PATTERN, key_added):
        raise ValidationError("key_added must match [A-Za-z0-9][A-Za-z0-9_.-]{0,127}")
    names, raw_matrix = _feature_names(tdata, layer)
    if len(set(names)) != len(names):
        raise ValidationError("score_features requires unique feature names")
    targets, missing_targets = _normalise_feature_sets(
        feature_sets,
        feature_names=names,
        missing=missing,
        label="feature_sets",
    )
    if control_sets is not None and not isinstance(control_sets, Mapping):
        raise ValidationError("control_sets must be a mapping when supplied")
    controls: dict[str, list[str]] = {}
    missing_controls: dict[str, list[str]] = {name: [] for name in targets}
    if control_sets is not None:
        unknown_control_names = sorted(set(control_sets).difference(targets))
        if unknown_control_names:
            raise ValidationError(
                f"control_sets contains names absent from feature_sets: {unknown_control_names[:5]}"
            )
        controls, missing_controls = _normalise_feature_sets(
            control_sets,
            feature_names=names,
            missing=missing,
            label="control_sets",
        )
        for name, selected in controls.items():
            overlap = sorted(set(selected).intersection(targets[name]))
            if overlap:
                raise ValidationError(
                    f"control_sets[{name!r}] overlaps feature_sets[{name!r}]: {overlap[:5]}"
                )

    sparse = hasattr(raw_matrix, "tocsr")
    matrix = raw_matrix
    if normalization == "relative_abundance":
        if sparse:
            if matrix.data.size and np.any(matrix.data < 0):
                raise ValidationError("relative_abundance scoring requires non-negative values")
            totals = np.asarray(matrix.sum(axis=1)).ravel()
            if np.any(totals <= 0):
                raise ValidationError("relative_abundance scoring requires positive sample totals")
            matrix = matrix.multiply((1.0 / totals)[:, None]).tocsr()
        else:
            dense = np.asarray(matrix, dtype=float)
            if np.any(dense < 0):
                raise ValidationError("relative_abundance scoring requires non-negative values")
            totals = dense.sum(axis=1)
            if np.any(totals <= 0):
                raise ValidationError("relative_abundance scoring requires positive sample totals")
            matrix = dense / totals[:, None]
    elif normalization == "log1p":
        if sparse:
            if matrix.data.size and np.any(matrix.data < 0):
                raise ValidationError("log1p scoring requires non-negative values")
            matrix = matrix.copy()
            matrix.data = np.log1p(matrix.data)
        else:
            dense = np.asarray(matrix, dtype=float)
            if np.any(dense < 0):
                raise ValidationError("log1p scoring requires non-negative values")
            matrix = np.log1p(dense)

    positions = {name: index for index, name in enumerate(names)}
    scores: dict[str, np.ndarray] = {}
    metadata_sets: dict[str, dict[str, Any]] = {}
    for name, selected in targets.items():
        target_indices = [positions[value] for value in selected]
        score = _mean_selected(matrix, target_indices, sparse=sparse)
        control_selected = controls.get(name)
        if control_selected is not None:
            control_indices = [positions[value] for value in control_selected]
            score = score - _mean_selected(matrix, control_indices, sparse=sparse)
        scores[name] = score
        metadata_sets[name] = {
            "features": list(selected),
            "missing_features": list(missing_targets[name]),
            "control_features": list(control_selected or []),
            "missing_control_features": list(missing_controls.get(name, [])),
            "n_features": len(selected),
            "n_control_features": len(control_selected or []),
            "formula": "mean(target) - mean(control)"
            if control_selected is not None
            else "mean(target)",
        }
    table = pd.DataFrame(scores, index=tdata.obs_names)
    table.index = pd.Index([str(value) for value in table.index])
    metadata: dict[str, Any] = {
        "schema": "thetaverse.feature-scores/v1",
        "method": "mean_minus_control",
        "layer": layer,
        "normalization": normalization,
        "missing": missing,
        "key_added": key_added,
        "score_sets": metadata_sets,
        "n_samples": tdata.n_obs,
        "score_columns": list(targets),
    }
    if inplace:
        for name in targets:
            obs_key = f"{key_added}_{name}"
            tdata.obs[obs_key] = table[name].to_numpy()
        tdata.uns[key_added] = table
        tdata.uns[f"{key_added}_metadata"] = metadata
        tdata.record(
            "tl.score_features",
            layer=layer,
            normalization=normalization,
            missing=missing,
            key_added=key_added,
            feature_sets=list(targets),
            n_samples=tdata.n_obs,
        )
    _logger.info(
        "score_features: scored %d feature set(s) across %d sample(s)",
        len(targets),
        tdata.n_obs,
    )
    return table
