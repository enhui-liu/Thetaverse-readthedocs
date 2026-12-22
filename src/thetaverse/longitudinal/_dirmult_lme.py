"""Dirichlet-multinomial mixed-effects composition diagnostics.

This module is an explicit adapter around scikit-bio's ``dirmult_lme``
implementation.  The backend performs posterior-draw Dirichlet-multinomial
fits followed by statsmodels mixed-effects tests; ThetaVerse is responsible
for stable metadata alignment, validation, result storage and provenance.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..differential._dirmult import _backend, _matrix, _normalise_dirmult

__all__ = ["dirmult_lme"]

_logger = get_logger(__name__)


def _optional_formula(value: str | None, name: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValidationError(f"{name} must be a non-empty formula or None")
    return value


def _fit_methods(value: str | Sequence[str] | None) -> str | list[str] | None:
    if value is None:
        return None
    if isinstance(value, str):
        if not value.strip():
            raise ValidationError("fit_method must be a non-empty method name or sequence")
        return value
    if isinstance(value, (bytes, bytearray)) or not isinstance(value, Sequence):
        raise ValidationError("fit_method must be a method name, sequence, or None")
    methods = [str(method).strip() for method in value]
    if not methods or any(not method for method in methods):
        raise ValidationError("fit_method must contain non-empty method names")
    return methods


def _mapping(value: Mapping[str, object] | None, name: str) -> dict[str, object]:
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValidationError(f"{name} must be a mapping or None")
    return dict(value)


def dirmult_lme(
    tdata: ThetaData,
    *,
    formula: str,
    group_key: str,
    layer: str | None = None,
    pseudocount: float | Literal["auto"] = 0.5,
    draws: int = 128,
    p_adjust: str | None = "holm",
    seed: int | None = None,
    re_formula: str | None = None,
    vc_formula: str | None = None,
    model_kwargs: Mapping[str, object] | None = None,
    fit_method: str | Sequence[str] | None = None,
    fit_converge: bool = False,
    fit_warnings: bool = False,
    fit_kwargs: Mapping[str, object] | None = None,
    key_added: str = K.DIRMULT_LME,
    inplace: bool = True,
) -> pd.DataFrame:
    """Fit a posterior-draw Dirichlet-multinomial mixed-effects model.

    ``formula`` is a Patsy-style fixed-effects formula over columns in
    ``tdata.obs``. ``group_key`` identifies the random-effects grouping (for
    example a subject or donor ID). The calculation is delegated to
    :func:`skbio.stats.composition.dirmult_lme`, which uses statsmodels
    ``MixedLM`` and returns feature/covariate effects with conservative
    posterior confidence intervals and corrected q-values.

    This is an explicit optional-backend boundary. It does not silently fall
    back to a fixed-effects model, ``dirmult_ttest`` or an R implementation.

    Parameters
    ----------
    tdata
        Source count table; every sample must have positive depth and at
        least two features must be present.
    formula
        Non-empty Patsy fixed-effects expression over ``tdata.obs`` columns.
    group_key
        ``obs`` column with the random-effects grouping (subject or donor
        ID); at least two groups without missing labels are required.
    layer
        Matrix to model. Defaults to ``X``.
    pseudocount
        Positive offset added before the log-ratio transform, or ``"auto"``
        for half the smallest positive value.
    draws
        Number of posterior draws (at least 2).
    p_adjust
        Multiple-testing correction method name, or ``None``.
    seed
        Optional random seed for the posterior draws.
    re_formula
        Optional Patsy random-effects formula forwarded to the backend.
    vc_formula
        Optional variance-component formula forwarded to the backend.
    model_kwargs
        Extra keyword arguments for the backend model constructor.
    fit_method
        Optimizer method name or sequence of names forwarded to the backend.
    fit_converge
        Keep only converged draws in the backend summary.
    fit_warnings
        Surface backend convergence warnings instead of suppressing them.
    fit_kwargs
        Extra keyword arguments for the backend fit call.
    key_added
        ``uns`` key under which the result table is stored.
    inplace
        Store the result in ``tdata.uns`` and append provenance when true.

    Returns
    -------
    pandas.DataFrame
        One row per feature/covariate effect with posterior estimates,
        confidence intervals, corrected q-values and a ``significant`` flag;
        fit metadata is attached to ``attrs``.

    Raises
    ------
    ValidationError
        If the inputs, grouping, pseudocount or draw settings are invalid,
        or the scikit-bio backend fit fails.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"dirmult_lme requires ThetaData, got {type(tdata).__name__}")
    if not isinstance(formula, str) or not formula.strip():
        raise ValidationError("formula must be a non-empty Patsy model expression")
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    re_formula = _optional_formula(re_formula, "re_formula")
    vc_formula = _optional_formula(vc_formula, "vc_formula")
    model_options = _mapping(model_kwargs, "model_kwargs")
    fit_options = _mapping(fit_kwargs, "fit_kwargs")
    fit_method = _fit_methods(fit_method)
    if not isinstance(fit_converge, (bool, np.bool_)):
        raise ValidationError("fit_converge must be a boolean")
    if not isinstance(fit_warnings, (bool, np.bool_)):
        raise ValidationError("fit_warnings must be a boolean")
    if p_adjust is not None and (not isinstance(p_adjust, str) or not p_adjust.strip()):
        raise ValidationError("p_adjust must be a non-empty method name or None")
    if isinstance(draws, (bool, np.bool_)) or not isinstance(draws, int) or draws < 2:
        raise ValidationError("draws must be an integer >= 2")
    if seed is not None and (
        isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
    ):
        raise ValidationError("seed must be an integer or None")

    frame, values = _matrix(tdata, layer, "dirmult_lme")
    if values.shape[1] < 2:
        raise ValidationError("dirmult_lme requires at least two features")
    if (values.sum(axis=1) <= 0).any():
        raise ValidationError("dirmult_lme requires every sample to have positive depth")
    labels = tdata.obs[group_key]
    if labels.isna().any():
        raise ValidationError(f"obs[{group_key!r}] contains missing random-effects labels")
    n_groups = int(labels.nunique(dropna=True))
    if n_groups < 2:
        raise ValidationError("dirmult_lme needs at least two random-effects groups")
    if pseudocount == "auto":
        positive = values[values > 0]
        offset = float(positive.min() / 2.0) if positive.size else 0.5
    else:
        if isinstance(pseudocount, (bool, np.bool_)):
            raise ValidationError("pseudocount must be a positive finite number or 'auto'")
        try:
            offset = float(pseudocount)
        except (TypeError, ValueError) as exc:
            raise ValidationError("pseudocount must be a positive finite number or 'auto'") from exc
        if not np.isfinite(offset) or offset <= 0:
            raise ValidationError("pseudocount must be a positive finite number or 'auto'")

    backend = _backend("dirmult_lme")
    metadata = tdata.obs.copy(deep=True)
    backend_frame = (
        frame
        if isinstance(frame, pd.DataFrame)
        else pd.DataFrame(values, index=tdata.obs_names, columns=tdata.var_names)
    )
    try:
        raw = backend(
            backend_frame,
            metadata,
            formula,
            grouping=group_key,
            pseudocount=offset,
            draws=draws,
            p_adjust=p_adjust,
            seed=None if seed is None else int(seed),
            re_formula=re_formula,
            vc_formula=vc_formula,
            model_kwargs=model_options,
            fit_method=fit_method,
            fit_converge=bool(fit_converge),
            fit_warnings=bool(fit_warnings),
            fit_kwargs=fit_options,
        )
    except Exception as exc:
        raise ValidationError(
            f"scikit-bio dirmult_lme failed for grouping {group_key!r}: {exc}"
        ) from exc
    result = _normalise_dirmult(raw, alpha=0.05)
    if "covariate" not in result.columns:
        raise ValidationError("scikit-bio dirmult_lme result has no covariate column")
    result.attrs.update(
        {
            "method": "dirmult_lme",
            "backend": "scikit-bio",
            "group_key": group_key,
            "formula": formula,
            "layer": layer,
            "pseudocount": offset,
            "draws": draws,
            "p_adjust": p_adjust,
            "seed": None if seed is None else int(seed),
            "re_formula": re_formula,
            "vc_formula": vc_formula,
            "model_kwargs": model_options,
            "fit_method": fit_method,
            "fit_converge": bool(fit_converge),
            "fit_warnings": bool(fit_warnings),
            "fit_kwargs": fit_options,
            "n_groups": n_groups,
        }
    )
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.dirmult_lme",
            group_key=group_key,
            formula=formula,
            layer=layer,
            pseudocount=offset,
            draws=draws,
            p_adjust=p_adjust,
            seed=None if seed is None else int(seed),
            re_formula=re_formula,
            vc_formula=vc_formula,
            model_kwargs=model_options,
            fit_method=fit_method,
            fit_converge=bool(fit_converge),
            fit_warnings=bool(fit_warnings),
            fit_kwargs=fit_options,
            key_added=key_added,
            backend="scikit-bio",
            notes=(
                f"{n_groups} random-effects groups; {len(result)} feature/covariate rows; "
                f"{int(result['significant'].sum())} significant"
            ),
        )
    _logger.info(
        "dirmult_lme: %d feature/covariate result(s) across %d groups",
        len(result),
        n_groups,
    )
    return result
