"""ANCOM-BC bias-corrected compositional differential abundance.

This module is an explicit boundary around scikit-bio's implementation of
ANCOM-BC.  The dependency is optional and imported only when the function is
called.  Keeping the backend boundary visible is important: ANCOM-BC is a
different model from the dependency-free original ANCOM W-statistic exposed by
``differential.ancom``.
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

__all__ = ["ancombc", "ANCOMBC_P_ADJUST"]

_logger = get_logger(__name__)

# scikit-bio accepts these aliases and forwards arbitrary statsmodels methods;
# the public constant documents the common, portable choices without
# pretending that every installed statsmodels release exposes the same set.
ANCOMBC_P_ADJUST: tuple[str | None, ...] = (
    "holm",
    "holm-bonferroni",
    "bh",
    "fdr_bh",
    "benjamini-hochberg",
    None,
)


def _positive_probability(value: float, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float)):
        raise ValidationError(f"{name} must be a finite number in (0, 1)")
    result = float(value)
    if not np.isfinite(result) or not 0 < result < 1:
        raise ValidationError(f"{name} must be a finite number in (0, 1)")
    return result


def _normalise_main(result: object, *, alpha: float) -> pd.DataFrame:
    """Normalise scikit-bio's MultiIndex result to a tidy stable table."""
    if not isinstance(result, pd.DataFrame):
        raise ValidationError(
            "scikit-bio ancombc returned an unexpected object; expected a DataFrame"
        )
    frame = result.copy()
    # scikit-bio 0.7 returns FeatureID/Covariate as a two-level index.  Future
    # versions may materialise them as columns, so handle both forms.
    if isinstance(frame.index, pd.MultiIndex) or (
        frame.index.name is not None and frame.index.name not in frame.columns
    ):
        frame = frame.reset_index()
    rename = {
        "FeatureID": "feature",
        "Covariate": "covariate",
        "Log2(FC)": "log2_fold_change",
        "Log(FC)": "log2_fold_change",
        "SE": "standard_error",
        "Signif": "Signif",
    }
    frame = frame.rename(columns={key: value for key, value in rename.items() if key in frame})
    # A defensive fallback for an unnamed index in older releases.  It is
    # deliberately strict: silently inventing feature IDs would make a result
    # impossible to align back to the assay.
    if "feature" not in frame.columns:
        raise ValidationError(
            "scikit-bio ancombc result has no FeatureID column/index; cannot align features"
        )
    if "covariate" not in frame.columns:
        frame["covariate"] = "global"
    if "Signif" not in frame.columns:
        if "qvalue" not in frame.columns:
            raise ValidationError("scikit-bio ancombc result has no qvalue/Signif evidence")
        frame["Signif"] = frame["qvalue"].to_numpy(dtype=float) <= alpha
    if "significant" not in frame.columns:
        frame["significant"] = frame["Signif"].fillna(False).astype(bool)
    else:
        frame["significant"] = frame["significant"].fillna(False).astype(bool)
    required = {"log2_fold_change", "pvalue", "qvalue"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValidationError(f"scikit-bio ancombc result is missing columns: {missing}")
    frame["feature"] = frame["feature"].astype(str)
    frame["covariate"] = frame["covariate"].astype(str)
    for column in ("log2_fold_change", "standard_error", "W", "pvalue", "qvalue"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    # Keep backend ordering (feature/covariate order is meaningful for formula
    # terms) while giving callers a predictable leading set of columns.
    leading = [
        "feature",
        "covariate",
        "log2_fold_change",
        "standard_error",
        "W",
        "pvalue",
        "qvalue",
        "Signif",
        "significant",
    ]
    ordered = [column for column in leading if column in frame.columns]
    ordered.extend(column for column in frame.columns if column not in ordered)
    return frame.loc[:, ordered].reset_index(drop=True)


def _normalise_global(result: object) -> pd.DataFrame:
    """Normalise the optional global-test result from scikit-bio."""
    if not isinstance(result, pd.DataFrame):
        raise ValidationError(
            "scikit-bio ancombc global result has an unexpected type; expected a DataFrame"
        )
    frame = result.copy()
    if frame.index.name is not None and frame.index.name not in frame.columns:
        frame = frame.reset_index()
    frame = frame.rename(columns={"FeatureID": "feature", "Signif": "Signif"})
    if "feature" not in frame.columns:
        raise ValidationError("scikit-bio ancombc global result has no FeatureID column/index")
    required = {"W", "pvalue", "qvalue"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValidationError(f"scikit-bio ancombc global result is missing columns: {missing}")
    frame["feature"] = frame["feature"].astype(str)
    for column in ("W", "pvalue", "qvalue"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    if "Signif" in frame.columns and "significant" not in frame.columns:
        frame["significant"] = frame["Signif"].fillna(False).astype(bool)
    return frame.reset_index(drop=True)


def ancombc(
    tdata: ThetaData,
    *,
    formula: str,
    grouping: str | None = None,
    layer: str | None = None,
    pseudocount: float | Literal["auto"] = "auto",
    max_iter: int = 100,
    tol: float = 1e-5,
    alpha: float = 0.05,
    p_adjust: str | None = "holm",
    key_added: str = K.ANCOMBC,
    inplace: bool = True,
) -> pd.DataFrame:
    """Run scikit-bio's bias-corrected ANCOM-BC model.

    ``formula`` is a Patsy-style model using columns in ``tdata.obs`` (for
    example ``"group + age"``).  ``grouping`` optionally requests the global
    test and therefore needs at least three levels.  The official scikit-bio
    backend requires strictly positive abundances; zero values are replaced by
    an explicit ``pseudocount`` and that decision is retained in result attrs,
    ``uns`` and provenance.

    Unlike :func:`~thetaverse.differential.ancom`, this function does not provide a
    dependency-free fallback: install ``thetaverse[composition]`` (which
    provides scikit-bio >= 0.7.1) to use the ANCOM-BC model.

    Parameters
    ----------
    tdata
        Source tdata with finite, non-negative abundances and at least one
        positive value.
    formula
        Patsy-style model expression over columns of ``tdata.obs``, for
        example ``"group + age"``.
    grouping
        Optional ``obs`` column requesting the scikit-bio global test. When
        given it needs at least three levels, and its result is stored under
        ``{key_added}_global``.
    layer
        Matrix to test. Defaults to ``X``.
    pseudocount
        Offset added to zero values before calling the backend. ``"auto"``
        uses half the smallest positive value in the matrix.
    max_iter
        Maximum iterations of the backend's bias-correction loop.
    tol
        Convergence tolerance of the bias-correction loop.
    alpha
        Significance threshold forwarded to the backend.
    p_adjust
        Multiple-testing correction method name understood by the backend,
        or ``None`` for raw p-values. See :data:`ANCOMBC_P_ADJUST`.
    key_added
        Key in ``tdata.uns`` for the result table.
    inplace
        Store the result on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        The backend result normalised to a tidy table with leading columns
        ``feature``, ``covariate``, ``log2_fold_change``, ``standard_error``,
        ``W``, ``pvalue``, ``qvalue``, ``Signif`` and ``significant``.
        Method metadata (formula, grouping, pseudocount, ...) is retained in
        the frame's ``attrs``.

    Raises
    ------
    ValidationError
        If the formula or grouping is invalid, the matrix is
        non-numeric/negative, the installed scikit-bio does not expose
        ``ancombc``, or the backend fit fails.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"ancombc requires ThetaData, got {type(tdata).__name__}")
    if not isinstance(formula, str) or not formula.strip():
        raise ValidationError("formula must be a non-empty Patsy model expression")
    if grouping is not None and (not isinstance(grouping, str) or not grouping.strip()):
        raise ValidationError("grouping must be a non-empty obs column name or None")
    if grouping is not None and grouping not in tdata.obs.columns:
        raise ValidationError(
            f"No grouping column {grouping!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if p_adjust is not None and (not isinstance(p_adjust, str) or not p_adjust.strip()):
        raise ValidationError("p_adjust must be a non-empty method name or None")
    alpha_value = _positive_probability(alpha, "alpha")
    if isinstance(max_iter, (bool, np.bool_)) or not isinstance(max_iter, int) or max_iter < 1:
        raise ValidationError("max_iter must be an integer >= 1")
    if isinstance(tol, (bool, np.bool_)) or not isinstance(tol, (int, float)):
        raise ValidationError("tol must be a finite positive number")
    tol_value = float(tol)
    if not np.isfinite(tol_value) or tol_value <= 0:
        raise ValidationError("tol must be a finite positive number")

    try:
        values = tdata.get_matrix(layer).to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("ancombc requires a numeric abundance matrix") from exc
    if values.ndim != 2 or values.shape[1] == 0:
        raise ValidationError("ancombc requires at least one feature")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("ancombc requires finite, non-negative abundances")
    positive = values[values > 0]
    if not positive.size:
        raise ValidationError("ancombc requires at least one positive abundance")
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
        raise ValidationError(
            "ancombc requires strictly positive values after pseudocount handling"
        )

    metadata = tdata.obs.copy(deep=True)
    if grouping is not None:
        labels = metadata[grouping]
        if labels.isna().any():
            raise ValidationError(f"obs[{grouping!r}] contains missing grouping labels")
        if labels.nunique(dropna=True) < 3:
            raise ValidationError("ancombc global grouping requires at least three levels")

    backend_module = require(
        "skbio.stats.composition",
        purpose="to run ANCOM-BC (install thetaverse[composition])",
    )
    backend = getattr(backend_module, "ancombc", None)
    if not callable(backend):
        raise ValidationError(
            "installed scikit-bio does not expose ancombc; install scikit-bio>=0.7.1 "
            "or use differential.ancom for the original W-statistic"
        )
    try:
        raw = backend(
            pd.DataFrame(transformed, index=tdata.obs_names, columns=tdata.var_names),
            metadata,
            formula,
            grouping=grouping,
            max_iter=max_iter,
            tol=tol_value,
            alpha=alpha_value,
            p_adjust=p_adjust,
        )
    except Exception as exc:
        # Patsy/model errors are user-facing validation failures; retain the
        # backend class in the message while avoiding a dependency traceback.
        raise ValidationError(f"scikit-bio ancombc failed for formula {formula!r}: {exc}") from exc

    global_raw: object | None = None
    if isinstance(raw, tuple):
        if not raw:
            raise ValidationError("scikit-bio ancombc returned an empty tuple")
        main_raw = raw[0]
        global_raw = raw[1] if len(raw) > 1 else None
    elif isinstance(getattr(raw, "result", None), pd.DataFrame):
        # scikit-bio >= 0.7.4 returns an ANCOMBCResult container and defers
        # the global test to a post-hoc method on it.
        main_raw = raw.result
        if grouping is not None:
            global_test = getattr(raw, "global_test", None)
            if callable(global_test):
                global_raw = global_test()
    else:
        main_raw = raw
    result = _normalise_main(main_raw, alpha=alpha_value)
    global_result = _normalise_global(global_raw) if global_raw is not None else None
    result.attrs.update(
        {
            "method": "ancombc",
            "backend": "scikit-bio",
            "formula": formula,
            "grouping": grouping,
            "layer": layer,
            "alpha": alpha_value,
            "p_adjust": p_adjust,
            "pseudocount": offset,
            "max_iter": max_iter,
            "tol": tol_value,
            "n_features": int(values.shape[1]),
        }
    )
    if inplace:
        tdata.uns[key_added] = result
        if global_result is not None:
            tdata.uns[f"{key_added}_global"] = global_result
        tdata.record(
            "tl.ancombc",
            formula=formula,
            grouping=grouping,
            layer=layer,
            alpha=alpha_value,
            p_adjust=p_adjust,
            pseudocount=offset,
            max_iter=max_iter,
            tol=tol_value,
            key_added=key_added,
            auxiliary_keys=[f"{key_added}_global"] if global_result is not None else [],
            backend="scikit-bio",
            notes=f"{int(result['significant'].sum())}/{len(result)} feature-covariate rows significant",
        )
    _logger.info("ancombc: %d result row(s)", len(result))
    return result
