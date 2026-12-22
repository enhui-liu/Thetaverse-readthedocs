"""Cross-assay association over a shared sample space.

Annotation studies routinely produce several feature tables for the same
samples — taxonomy, ARGs, CAZymes, virulence factors. These operators ask
whether the *sample relationships* implied by two tables agree (Mantel) or
whether their ordinations can be superimposed (Procrustes).
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy import stats

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.muthetadata import MuThetaData
from ..core.statistics import (
    permutation_pvalue,
    validate_permutations,
    validate_sample_observations,
)
from ..core.thetadata import ThetaData
from ..diversity._diversity import beta_diversity
from ..ordination._ordination import pcoa

__all__ = ["mantel", "procrustes", "correlate_tdata"]

_logger = get_logger(__name__)

_MIN_SAMPLES = 3


def _is_mudata(obj: Any) -> bool:
    module = getattr(type(obj), "__module__", "") or ""
    return type(obj).__name__ == "MuData" and module.startswith("mudata")


def _coerce_mtdata(obj: Any) -> tuple[MuThetaData, Any | None]:
    """Return ``(mtdata, original_mudata_or_None)``."""
    if isinstance(obj, MuThetaData):
        return obj, None
    if _is_mudata(obj):
        from ..io._anndata import from_mudata

        return from_mudata(obj), obj
    raise ValidationError(f"Expected a MuThetaData or MuData, got {type(obj).__name__}")


def _coerce_tdata(obj: Any) -> ThetaData:
    from ..core._bridge import coerce_tdata

    return coerce_tdata(obj)


def _resolve_pair(
    a: Any,
    b: Any | None = None,
    *,
    left: str | None = None,
    right: str | None = None,
) -> tuple[ThetaData, ThetaData, MuThetaData | None, Any | None]:
    """Normalise the two calling conventions into a pair of assays.

    Conventions
    -----------
    * ``mantel(assay_a, assay_b)``
    * ``mantel(mtdata, left="taxonomy", right="arg")``
    * ``mantel(mdata, left=..., right=...)``
    """
    if b is not None and left is None and right is None:
        return _coerce_tdata(a), _coerce_tdata(b), None, None

    mtdata, original = _coerce_mtdata(a)
    if left is None or right is None:
        raise ValidationError(
            "When the first argument is a MuThetaData or MuData, both "
            "'left' and 'right' tdata/modality names are required"
        )
    return mtdata.get_tdata(left), mtdata.get_tdata(right), mtdata, original


def _shared_samples(a: ThetaData, b: ThetaData) -> list[str]:
    validate_sample_observations(a)
    validate_sample_observations(b)
    shared = [s for s in a.obs_names if s in set(b.obs_names)]
    if len(shared) < _MIN_SAMPLES:
        raise ValidationError(
            f"Need at least {_MIN_SAMPLES} shared samples for a cross-assay test; "
            f"found {len(shared)}"
        )
    return shared


def _distance_matrix(
    tdata: ThetaData,
    samples: list[str],
    *,
    metric: str,
    key: str | None,
    layer: str | None,
    compute: bool,
) -> pd.DataFrame:
    """Return a samples-by-samples distance frame aligned to ``samples``."""
    if key is not None and key in tdata.obsp:
        from ..diversity._stats import _distance_matrix as validated_distance

        return validated_distance(tdata, key).loc[samples, samples].astype(float)

    if not compute and key is not None:
        raise KeyError(
            f"No distance matrix in obsp[{key!r}]. "
            "Run diversity.beta_diversity first, or pass compute=True."
        )

    # Compute on the fly without mutating the caller's tdata unless empty key.
    # Keep the feature axis sparse for all built-in metrics. The result
    # is necessarily an n_samples x n_samples distance frame, but the large
    # sample-by-feature table no longer crosses an implicit dense boundary.
    subset = tdata.subset(obs=samples)
    return beta_diversity(subset, metric=metric, layer=layer, inplace=False)


def _mantel_statistic(x: np.ndarray, y: np.ndarray, method: str) -> float:
    """Pearson/Spearman correlation of the upper triangles."""
    n = x.shape[0]
    iu = np.triu_indices(n, k=1)
    xv = x[iu]
    yv = y[iu]
    if method == "pearson":
        corr, _ = stats.pearsonr(xv, yv)
    elif method == "spearman":
        corr, _ = stats.spearmanr(xv, yv)
    else:
        raise ValidationError(f"method must be 'pearson' or 'spearman', got {method!r}")
    return float(corr)


def mantel(
    a: Any,
    b: Any | None = None,
    *,
    left: str | None = None,
    right: str | None = None,
    metric: str = "braycurtis",
    right_metric: str | None = None,
    method: Literal["pearson", "spearman"] = "pearson",
    permutations: int = 999,
    seed: int | None = 0,
    key: str | None = None,
    layer: str | None = None,
    compute: bool = True,
) -> pd.Series:
    """Mantel test between the sample-distance structures of two assays.

    Parameters
    ----------
    a, b
        Two assays (``ThetaData`` or AnnData), **or** ``a`` is a
        ``MuThetaData`` / MuData and ``left`` / ``right`` name the assays.
    left, right
        Assay names when ``a`` is a MuThetaData.
    metric, right_metric
        Beta-diversity metrics used for the left and right assays when
        distances are computed on the fly. ``right_metric=None`` uses
        ``metric`` for both, preserving the traditional shared-metric call.
    method
        Correlation on the upper triangles: ``"pearson"`` or ``"spearman"``.
    permutations
        Number of random permutations of one matrix's sample order. ``0``
        skips the p-value.
    seed
        RNG seed for the permutations.
    key
        Prefer ``obsp[key]`` when present (defaults to ``metric``).
    layer
        Matrix used when computing distances.
    compute
        If true (default), compute distances when ``obsp`` lacks them.

    Returns
    -------
    pandas.Series
        ``statistic``, ``pvalue``, ``n_samples``, ``method``, ``metric``.
    """
    permutations = validate_permutations(permutations)
    assay_a, assay_b, _, _ = _resolve_pair(a, b, left=left, right=right)
    samples = _shared_samples(assay_a, assay_b)
    distance_key = key or metric
    metric_b = right_metric or metric
    right_distance_key = key or metric_b

    da = _distance_matrix(
        assay_a, samples, metric=metric, key=distance_key, layer=layer, compute=compute
    )
    db = _distance_matrix(
        assay_b,
        samples,
        metric=metric_b,
        key=right_distance_key,
        layer=layer,
        compute=compute,
    )

    xa = da.to_numpy(dtype=float)
    xb = db.to_numpy(dtype=float)
    observed = _mantel_statistic(xa, xb, method)

    pvalue = np.nan
    if permutations > 0:
        rng = np.random.default_rng(seed)
        null = np.empty(permutations, dtype=float)
        n = xa.shape[0]
        for i in range(permutations):
            order = rng.permutation(n)
            null[i] = _mantel_statistic(xa[np.ix_(order, order)], xb, method)
        pvalue = permutation_pvalue(abs(observed), np.abs(null))

    return pd.Series(
        {
            "statistic": observed,
            "pvalue": pvalue,
            "n_samples": len(samples),
            "method": method,
            "metric": metric,
            "right_metric": metric_b,
            "permutations": permutations,
        }
    )


def _procrustes_fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float, np.ndarray, np.ndarray]:
    """Symmetric Procrustes. Returns disparity, correlation, X_matched, Y_matched."""
    if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValidationError("Procrustes requires finite matrices with matching shapes")
    # Centre
    x_c = x - x.mean(axis=0, keepdims=True)
    y_c = y - y.mean(axis=0, keepdims=True)

    # Scale to unit Frobenius norm
    x_norm = np.linalg.norm(x_c, "fro")
    y_norm = np.linalg.norm(y_c, "fro")
    if x_norm == 0 or y_norm == 0:
        raise ValidationError("Procrustes requires non-degenerate ordinate matrices")
    x_s = x_c / x_norm
    y_s = y_c / y_norm

    # Orthogonal rotation aligning Y onto X: SVD of X'Y
    u, singular_values, vt = np.linalg.svd(x_s.T @ y_s, full_matrices=False)
    rotation = u @ vt
    y_rot = y_s @ rotation.T

    residual = x_s - y_rot
    disparity = float(np.sum(residual**2))
    # Correlation after optimal orthogonal rotation. Symmetric residual SS is
    # 2*(1-r), whereas scipy.spatial.procrustes rescales Y and reports 1-r**2.
    corr = float(np.clip(singular_values.sum(), 0.0, 1.0))
    return disparity, corr, x_s, y_rot


def procrustes(
    a: Any,
    b: Any | None = None,
    *,
    left: str | None = None,
    right: str | None = None,
    key: str = "pcoa",
    n_components: int = 2,
    layer: str | None = None,
    metric: str = "braycurtis",
    right_metric: str | None = None,
    permutations: int = 999,
    seed: int | None = 0,
    compute: bool = True,
) -> pd.Series:
    """Procrustes test between two sample ordinations.

    Parameters
    ----------
    a, b
        Two assays, or a mtdata / MuData with ``left`` / ``right`` names.
    key
        ``obsm`` key holding coordinates (default ``"pcoa"``).
    n_components
        Leading axes used for the comparison.
    layer, metric, right_metric
        Used when coordinates are computed on the fly via beta diversity +
        PCoA. ``right_metric=None`` uses ``metric`` for both assays.
    permutations
        Permutation count for the p-value on the Procrustes correlation.
    compute
        Compute missing ordinations when ``obsm[key]`` is absent.

    Returns
    -------
    pandas.Series
        ``disparity``, ``statistic`` (correlation), ``pvalue``, ``n_samples``.
    """
    permutations = validate_permutations(permutations)
    if (
        isinstance(n_components, bool)
        or not isinstance(n_components, (int, np.integer))
        or n_components < 1
    ):
        raise ValidationError("n_components must be a positive integer")
    assay_a, assay_b, _, _ = _resolve_pair(a, b, left=left, right=right)
    samples = _shared_samples(assay_a, assay_b)
    metric_b = right_metric or metric

    def _coords(tdata: ThetaData, distance_metric: str) -> np.ndarray:
        if key in tdata.obsm:
            frame = tdata.obsm[key].loc[samples]
            cols = list(frame.columns)[:n_components]
            return frame[cols].to_numpy(dtype=float)
        if not compute:
            raise KeyError(
                f"No ordination in obsm[{key!r}]. Run ordination.pcoa first, or pass compute=True."
            )
        working = tdata.subset(obs=samples)
        if distance_metric not in working.obsp:
            beta_diversity(working, metric=distance_metric, layer=layer, inplace=True)
        pcoa(
            working,
            distance_key=distance_metric,
            n_components=n_components,
            key_added=key,
            inplace=True,
        )
        frame = working.obsm[key]
        cols = list(frame.columns)[:n_components]
        return frame[cols].to_numpy(dtype=float)

    xa = _coords(assay_a, metric)
    xb = _coords(assay_b, metric_b)
    if xa.shape[1] != xb.shape[1]:
        k = min(xa.shape[1], xb.shape[1], n_components)
        xa = xa[:, :k]
        xb = xb[:, :k]

    disparity, observed, _, _ = _procrustes_fit(xa, xb)

    pvalue = np.nan
    if permutations > 0:
        rng = np.random.default_rng(seed)
        null = np.empty(permutations, dtype=float)
        for i in range(permutations):
            order = rng.permutation(xb.shape[0])
            _, corr, _, _ = _procrustes_fit(xa, xb[order])
            null[i] = corr
        # Larger correlation is stronger agreement.
        pvalue = permutation_pvalue(observed, null)

    return pd.Series(
        {
            "disparity": disparity,
            "statistic": observed,
            "pvalue": pvalue,
            "n_samples": len(samples),
            "n_components": int(min(xa.shape[1], n_components)),
            "key": key,
            "metric": metric,
            "right_metric": metric_b,
            "permutations": permutations,
        }
    )


def correlate_tdata(
    mtdata: Any,
    left: str,
    right: str,
    *,
    method: Literal["mantel", "procrustes"] = "mantel",
    metric: str = "braycurtis",
    right_metric: str | None = None,
    layer: str | None = None,
    permutations: int = 999,
    seed: int | None = 0,
    key_added: str = K.ASSAY_ASSOCIATION,
    inplace: bool = True,
) -> pd.Series:
    """Associate two tables of a MuThetaData (or MuData modalities).

    Convenience wrapper around :func:`mantel` (default) or :func:`procrustes`.
    When ``inplace`` is true the result is stored in ``mtdata.uns[key_added]``
    (and synced onto a MuData input). ``right_metric`` permits each assay to
    use its domain-appropriate distance while retaining ``metric`` as the
    left/shared default.
    """
    mtdata, original = _coerce_mtdata(mtdata)
    if left not in mtdata.assays:
        raise KeyError(f"No tdata {left!r}. Available: {sorted(mtdata.assays)}")
    if right not in mtdata.assays:
        raise KeyError(f"No tdata {right!r}. Available: {sorted(mtdata.assays)}")

    if method == "mantel":
        result = mantel(
            mtdata,
            left=left,
            right=right,
            metric=metric,
            right_metric=right_metric,
            layer=layer,
            permutations=permutations,
            seed=seed,
        )
    elif method == "procrustes":
        result = procrustes(
            mtdata,
            left=left,
            right=right,
            metric=metric,
            right_metric=right_metric,
            layer=layer,
            permutations=permutations,
            seed=seed,
        )
    else:
        raise ValidationError(f"method must be 'mantel' or 'procrustes', got {method!r}")

    result = result.copy()
    result["left"] = left
    result["right"] = right
    result["test"] = method

    if inplace:
        table = result.to_frame().T
        # Append to a running table when the key already holds one.
        existing = mtdata.uns.get(key_added)
        if isinstance(existing, pd.DataFrame):
            mtdata.uns[key_added] = pd.concat([existing, table], ignore_index=True)
        else:
            mtdata.uns[key_added] = table
        mtdata.provenance.record(
            "tl.correlate_tdata",
            left=left,
            right=right,
            method=method,
            metric=metric,
            right_metric=right_metric or metric,
            key_added=key_added,
            statistic=float(result["statistic"]),
            pvalue=float(result["pvalue"]) if pd.notna(result["pvalue"]) else None,
        )
        if original is not None:
            import json

            from ..io._anndata import THETAVERSE_UNS_KEY, _encode_provenance

            # Sync mtdata-level uns / provenance back onto the MuData.
            payload = dict(original.uns.get(THETAVERSE_UNS_KEY) or {})
            payload["provenance"] = _encode_provenance(mtdata.provenance)
            payload["name"] = mtdata.name
            # Drop non-HDF5-friendly frames from the nested blob; the live
            # association table is mirrored at the top level below.
            nested_uns = {
                k: v for k, v in mtdata.uns.items() if not isinstance(v, (pd.DataFrame, pd.Series))
            }
            payload["uns"] = nested_uns
            if "artifacts" in payload and isinstance(payload["artifacts"], dict):
                payload["artifacts"] = json.dumps(payload["artifacts"])
            original.uns[THETAVERSE_UNS_KEY] = payload
            # Also mirror the association table at the top level for convenience.
            original.uns[key_added] = mtdata.uns[key_added]

    return result
