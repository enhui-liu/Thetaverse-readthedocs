"""Compositional-data preprocessing helpers.

Microbiome counts are compositional; after relative abundance, zeros and the
simplex constraint still break ordinary Euclidean methods. These helpers
implement the light steps used before CLR / Aitchison analyses. The robust CLR
adapter is imported lazily from the optional scikit-bio composition extra.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData
from ._transform import _preserve_raw

__all__ = [
    "multiplicative_replacement",
    "rclr",
    "closure",
    "ilr",
]

_logger = get_logger("pp")


def closure(matrix: pd.DataFrame) -> pd.DataFrame:
    """Row-wise total-sum scaling (compositional closure)."""
    values = matrix.to_numpy(dtype=float)
    totals = values.sum(axis=1, keepdims=True)
    if np.any(totals <= 0):
        raise ValidationError("Cannot close rows with non-positive totals")
    return pd.DataFrame(values / totals, index=matrix.index, columns=matrix.columns)


def multiplicative_replacement(
    tdata: ThetaData,
    *,
    delta: float | None = None,
    layer: str | None = None,
    copy: bool = True,
) -> ThetaData:
    """Martin-Fernández multiplicative zero replacement, then re-close.

    Zeros are replaced by a small positive ``delta`` (default: half the
    smallest positive entry per sample, floored at ``1e-6`` of the sample
    total) and non-zero parts are scaled so each row still sums to one.

    Parameters
    ----------
    tdata
        Source tdata (preferably counts or relative abundances ≥ 0).
    delta
        Absolute replacement value when provided; otherwise adaptive.
    layer
        Matrix to transform. Defaults to ``X``.
    copy
        Return a new ThetaData when true (default).
    """
    out = tdata.copy() if copy else tdata
    matrix = out.get_matrix(layer)
    values = matrix.to_numpy(dtype=float, copy=True)
    if np.isnan(values).any():
        raise ValidationError("multiplicative_replacement does not accept NaNs")
    if (values < 0).any():
        raise ValidationError("multiplicative_replacement requires non-negative values")

    from .._accel import multiplicative_replacement_rows

    try:
        values = multiplicative_replacement_rows(values, delta=delta)
    except ValueError as exc:
        raise ValidationError(str(exc)) from exc

    _preserve_raw(out)
    frame = pd.DataFrame(values, index=matrix.index, columns=matrix.columns)
    if layer is None:
        out.X = frame
    else:
        out.layers[layer] = frame
    out.layers[K.LAYER_RELATIVE] = frame.copy()
    out.record(
        "pp.multiplicative_replacement",
        delta=delta,
        layer=layer,
        n_obs=out.n_obs,
        n_vars=out.n_vars,
    )
    return out


def rclr(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = K.LAYER_RCLR,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Apply scikit-bio's robust centred log-ratio transform.

    Unlike :func:`~thetaverse.pp.clr`, rCLR computes each sample's geometric
    mean from its observed (strictly positive) components only.  Structural
    zeros therefore become ``NaN`` in the result and input ``NaN`` values are
    retained as missing entries; no pseudocount is introduced.  This is the
    appropriate boundary for sparse microbiome tables before matrix-completion
    or other methods that explicitly model missing/structural-zero values.

    The implementation is an explicit adapter around
    :func:`skbio.stats.composition.rclr` and requires the ``composition``
    extra.  A sparse input is materialised to a dense :class:`ThetaData` when
    ``copy=True`` because CSR's implicit zeros cannot represent rCLR's
    ``NaN`` zero mask without allocating a dense payload.  In-place sparse
    mutation is rejected rather than silently changing the representation.

    Parameters
    ----------
    tdata
        Source feature table (samples by features).
    layer
        Matrix to transform. Defaults to ``X``.
    out_layer
        Layer receiving the rCLR values (default: ``"rclr"``).
    chunk_size
        Optional maximum number of features read per block. For dense/backed
        tables, observed masks and log sums are accumulated over feature
        windows before the NaN-preserving result is written block by block.
        Sparse inputs still materialise to dense because rCLR represents
        structural zeros as NaN.
    copy
        Return a copied result (default). Set ``False`` for in-place mutation
        of a dense :class:`ThetaData` only.

    Returns
    -------
    ThetaData
        The transformed table with ``X`` and ``layers[out_layer]`` set to the
        rCLR matrix. Call ``pp.validate(..., allow_negative=True,
        allow_nan=True)`` before consumers that require explicit validation.

    Raises
    ------
    MissingDependencyError
        If scikit-bio is not installed.
    ValidationError
        If values are negative/non-finite, a sparse in-place transform is
        requested, or the backend rejects an all-zero composition.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)

    if not isinstance(out_layer, str) or not out_layer.strip():
        raise ValidationError("out_layer must be a non-empty string")

    if isinstance(tdata, SparseThetaData):
        if not copy:
            raise ValidationError(
                "pp.rclr cannot mutate SparseThetaData in place because rCLR "
                "encodes zeros as NaN; use copy=True to materialise a dense ThetaData"
            )
        target = tdata.to_tdata()
        storage_note = "sparse input materialised to dense to preserve rCLR NaN zero mask"
    else:
        target = tdata.copy() if copy else tdata
        storage_note = None

    backend = require("skbio.stats.composition", purpose="to run robust CLR")
    function = getattr(backend, "rclr", None)
    if not callable(function):  # pragma: no cover - guards old scikit-bio releases
        raise ValidationError(
            "installed scikit-bio does not expose rclr; install a current "
            "scikit-bio release via the composition extra"
        )

    if size is not None:
        if target.n_vars < 1:
            raise ValidationError("rclr requires at least one feature")
        observed_counts = np.zeros(target.n_obs, dtype=float)
        missing_counts = np.zeros(target.n_obs, dtype=float)
        log_sums = np.zeros(target.n_obs, dtype=float)
        for block, _start, _end in target.chunked_vars(size, layer=layer):
            try:
                values = block.to_numpy(dtype=float, copy=False)
            except (KeyError, TypeError, ValueError) as exc:
                raise ValidationError(
                    f"rclr requires a numeric matrix for layer {layer!r}"
                ) from exc
            if values.ndim != 2:
                raise ValidationError("rclr requires a two-dimensional samples-by-features matrix")
            finite_mask = ~np.isnan(values)
            if np.any(~np.isfinite(values[finite_mask])):
                raise ValidationError(
                    "rclr requires finite values; use NaN only for missing entries"
                )
            if np.any(values[finite_mask] < 0):
                raise ValidationError("rclr requires non-negative values")
            observed = (values != 0) & finite_mask
            observed_counts += observed.sum(axis=1)
            missing_counts += np.isnan(values).sum(axis=1)
            safe_values = np.where(observed, values, 1.0)
            log_sums += np.log(safe_values).sum(axis=1)

        if np.any((observed_counts == 0) & (missing_counts == 0)):
            raise ValidationError(
                "scikit-bio rclr failed: Input matrix cannot have compositions with all zeros."
            )
        geo_mean_log = np.divide(
            log_sums,
            observed_counts,
            out=np.full_like(log_sums, np.nan),
            where=observed_counts != 0,
        )
        frame = pd.DataFrame(
            np.empty((target.n_obs, target.n_vars), dtype=float),
            index=target.obs_names,
            columns=target.var_names,
        )
        for block, start, end in target.chunked_vars(size, layer=layer):
            values = block.to_numpy(dtype=float, copy=False)
            observed = (values != 0) & ~np.isnan(values)
            safe_values = np.where(observed, values, 1.0)
            safe_logs = np.log(safe_values)
            transformed = np.where(observed, safe_logs - geo_mean_log[:, None], np.nan)
            frame.iloc[:, start:end] = transformed

        _preserve_raw(target)
        target.layers[out_layer.strip()] = frame
        target.X = frame
        target.record(
            "pp.rclr",
            layer=layer,
            out_layer=out_layer.strip(),
            backend="scikit-bio",
            zero_as_nan=True,
            chunk_size=int(size),
            notes=(
                f"{storage_note}; feature-window execution"
                if storage_note
                else "feature-window execution"
            ),
        )
        return target

    try:
        matrix = target.get_matrix(layer)
        values = matrix.to_numpy(dtype=float, copy=False)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError(f"rclr requires a numeric matrix for layer {layer!r}") from exc

    if values.ndim != 2:
        raise ValidationError("rclr requires a two-dimensional samples-by-features matrix")
    finite_mask = ~np.isnan(values)
    if np.any(~np.isfinite(values[finite_mask])):
        raise ValidationError("rclr requires finite values; use NaN only for missing entries")
    if np.any(values[finite_mask] < 0):
        raise ValidationError("rclr requires non-negative values")

    observed = (values != 0) & finite_mask
    missing = ~finite_mask
    if np.any((observed.sum(axis=1) == 0) & (missing.sum(axis=1) == 0)):
        raise ValidationError(
            "scikit-bio rclr failed: Input matrix cannot have compositions with all zeros."
        )
    try:
        # thetaverse validates above, so the backend's own input checks stay
        # out of the contract; all-missing rows only trigger expected divide
        # warnings inside the backend's geometric-mean computation.
        with np.errstate(invalid="ignore", divide="ignore"):
            transformed = np.asarray(function(values, axis=1, validate=False), dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"scikit-bio rclr failed: {exc}") from exc
    if transformed.shape != values.shape:
        raise ValidationError(
            f"scikit-bio rclr returned shape {transformed.shape}, expected {values.shape}"
        )

    frame = pd.DataFrame(transformed, index=matrix.index, columns=matrix.columns)
    _preserve_raw(target)
    target.layers[out_layer.strip()] = frame
    target.X = frame
    target.record(
        "pp.rclr",
        layer=layer,
        out_layer=out_layer.strip(),
        backend="scikit-bio",
        zero_as_nan=True,
        notes=storage_note,
    )
    return target


def ilr(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    key_added: str = "ilr",
    sbp: Sequence[Sequence[int]] | None = None,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Isometric log-ratio via a sequential binary partition.

    Uses a default SBP that splits the first half of (ordered) features against
    the second, recursively — a generic orthonormal contrast set. For
    biologically informed balances, pass an explicit ``sbp`` matrix. Each row
    of that matrix is one balance and must contain ``+1`` for the numerator
    parts, ``-1`` for the denominator parts and ``0`` for features outside the
    balance. The supplied rows must form a complete orthonormal basis (exactly
    ``n_features - 1`` rows); invalid or incomplete partitions fail closed.

    The transformed matrix is stored in ``layers[key_added]`` and becomes ``X``.
    ILR reduces the feature axis from ``n`` parts to ``n - 1`` balances, so
    feature-aligned input layers cannot be copied into the result. The ordered
    source feature names and the validated SBP remain in
    ``uns['ilr_source_features']`` / ``uns['ilr_sbp']`` for audit. Balance
    membership is also exposed in the returned ``var`` table.

    Parameters
    ----------
    tdata
        Strictly positive composition (use
        :func:`~thetaverse.pp.multiplicative_replacement` for zero-containing
        counts first).
    layer
        Matrix to transform. Defaults to ``X``.
    key_added
        Layer and result key for the ILR coordinates.
    sbp
        Optional integer matrix with shape ``(n_features - 1, n_features)``.
        ``+1`` and ``-1`` identify the two sides of each balance and ``0``
        excludes a feature. Rows are checked for orthonormality after the
        standard balance scaling, so arbitrary contrasts cannot be mistaken
        for an ILR basis.
    chunk_size
        Optional maximum number of source features read per block. A positive
        value validates and accumulates closed log-ratio coordinates over
        feature windows while retaining the reduced ``n - 1`` balance axis.
        ``None`` retains the historical whole-matrix path.
    copy
        Retained for API consistency. ILR always returns a new object because
        its feature axis changes from ``n`` parts to ``n - 1`` balances.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    out = tdata.copy() if copy else tdata

    if size is not None:
        n_features = out.n_vars
        if n_features < 2:
            raise ValidationError("ilr needs at least 2 features")
        balances = (
            _default_sbp_balances(n_features)
            if sbp is None
            else _validate_sbp(sbp, n_features=n_features)
        )
        basis = np.zeros_like(balances, dtype=float)
        for balance_number, balance in enumerate(balances):
            positive = balance > 0
            negative = balance < 0
            r = int(positive.sum())
            s = int(negative.sum())
            balance_scale = np.sqrt(r * s / (r + s))
            basis[balance_number, positive] = balance_scale / r
            basis[balance_number, negative] = -balance_scale / s

        totals = np.zeros(out.n_obs, dtype=float)
        for block, _start, _end in out.chunked_vars(size, layer=layer):
            try:
                values = (
                    block.to_scipy().toarray()
                    if isinstance(out, SparseThetaData)
                    else block.to_numpy(dtype=float, copy=False)
                )
            except (TypeError, ValueError) as exc:
                raise ValidationError(f"ilr requires a numeric matrix for layer {layer!r}") from exc
            if values.size and not np.isfinite(values).all():
                raise ValidationError("ilr requires finite values")
            if values.size and (values <= 0).any():
                raise ValidationError(
                    "ilr requires strictly positive compositions; run "
                    "pp.multiplicative_replacement first"
                )
            totals += values.sum(axis=1)

        coords = np.zeros((out.n_obs, balances.shape[0]), dtype=float)
        for block, start, end in out.chunked_vars(size, layer=layer):
            values = (
                block.to_scipy().toarray()
                if isinstance(out, SparseThetaData)
                else block.to_numpy(dtype=float, copy=False)
            )
            log_closed = np.log(values / totals[:, None])
            coords += log_closed @ basis[:, start:end].T

        balance_rows: list[dict[str, object]] = []
        for balance_number, balance in enumerate(balances):
            positive = balance > 0
            negative = balance < 0
            balance_rows.append(
                {
                    "balance": f"ilr{balance_number + 1}",
                    "positive": ";".join(str(value) for value in out.var_names[positive]),
                    "negative": ";".join(str(value) for value in out.var_names[negative]),
                    "positive_count": int(positive.sum()),
                    "negative_count": int(negative.sum()),
                }
            )
        columns = [f"ilr{i + 1}" for i in range(coords.shape[1])]
        frame = pd.DataFrame(coords, index=out.obs_names, columns=columns)
        balance_table = pd.DataFrame(balance_rows).set_index("balance")
        result = ThetaData(
            frame,
            obs=out.obs.copy(),
            var=balance_table,
            assay_type=out.assay_type,
            name=out.name,
            provenance=out.provenance.copy(),
        )
        result.layers[key_added.strip()] = frame.copy()
        result.uns["ilr_source_features"] = list(out.var_names)
        result.uns["ilr_sbp"] = balances.astype(int).tolist()
        result.record(
            "pp.ilr",
            layer=layer,
            key_added=key_added.strip(),
            custom_sbp=sbp is not None,
            n_balances=coords.shape[1],
            chunk_size=int(size),
            notes=f"{tdata.shape} -> {result.shape}",
        )
        return result

    matrix = out.get_matrix(layer)
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValidationError("ilr requires finite values")
    if (values <= 0).any():
        raise ValidationError(
            "ilr requires strictly positive compositions; run pp.multiplicative_replacement first"
        )
    closed = values / values.sum(axis=1, keepdims=True)
    n_features = closed.shape[1]
    if n_features < 2:
        raise ValidationError("ilr needs at least 2 features")

    balances = (
        _default_sbp_balances(n_features)
        if sbp is None
        else _validate_sbp(sbp, n_features=n_features)
    )
    # y_i = sqrt(r*s/(r+s)) * log( g(parts+) / g(parts-) )
    coords = np.empty((closed.shape[0], balances.shape[0]), dtype=float)
    balance_rows = []
    for b, balance in enumerate(balances):
        pos = balance > 0
        neg = balance < 0
        r = int(pos.sum())
        s = int(neg.sum())
        scale = np.sqrt(r * s / (r + s))
        g_pos = np.exp(np.log(closed[:, pos]).mean(axis=1))
        g_neg = np.exp(np.log(closed[:, neg]).mean(axis=1))
        coords[:, b] = scale * np.log(g_pos / g_neg)
        balance_rows.append(
            {
                "balance": f"ilr{b + 1}",
                "positive": ";".join(str(value) for value in matrix.columns[pos]),
                "negative": ";".join(str(value) for value in matrix.columns[neg]),
                "positive_count": r,
                "negative_count": s,
            }
        )

    columns = [f"ilr{i + 1}" for i in range(coords.shape[1])]
    frame = pd.DataFrame(coords, index=matrix.index, columns=columns)
    balance_table = pd.DataFrame(balance_rows).set_index("balance")
    # Shape changes (n features → n-1 balances): build a fresh tdata.
    result = ThetaData(
        frame,
        obs=out.obs.copy(),
        var=balance_table,
        assay_type=out.assay_type,
        name=out.name,
        provenance=out.provenance.copy(),
    )
    result.layers[key_added] = frame.copy()
    # Keep pre-ILR composition when shapes differ as uns note only.
    result.uns["ilr_source_features"] = list(matrix.columns)
    result.uns["ilr_sbp"] = balances.astype(int).tolist()
    result.record(
        "pp.ilr",
        layer=layer,
        key_added=key_added,
        custom_sbp=sbp is not None,
        n_balances=coords.shape[1],
        notes=f"{tdata.shape} -> {result.shape}",
    )
    return result


def _validate_sbp(sbp: Sequence[Sequence[int]], *, n_features: int) -> np.ndarray:
    """Validate and return one complete orthonormal SBP coding matrix."""
    try:
        raw = np.asarray(sbp)
    except (TypeError, ValueError) as exc:
        raise ValidationError("sbp must be a rectangular numeric matrix") from exc
    if raw.ndim != 2:
        raise ValidationError("sbp must be a two-dimensional matrix")
    if raw.dtype.kind not in {"i", "u", "f"}:
        raise ValidationError("sbp must contain only -1, 0 and +1 values")
    if raw.shape != (n_features - 1, n_features):
        raise ValidationError(
            f"sbp must have shape ({n_features - 1}, {n_features}), got {tuple(raw.shape)}"
        )
    try:
        coded = raw.astype(float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValidationError("sbp must contain only -1, 0 and +1 values") from exc
    if not np.isfinite(coded).all() or not np.isin(coded, (-1.0, 0.0, 1.0)).all():
        raise ValidationError("sbp must contain only -1, 0 and +1 values")
    basis = np.zeros_like(coded, dtype=float)
    for row_number, row in enumerate(coded):
        positive = row > 0
        negative = row < 0
        r = int(positive.sum())
        s = int(negative.sum())
        if r == 0 or s == 0:
            raise ValidationError(f"sbp row {row_number} must contain at least one +1 and one -1")
        scale = np.sqrt(r * s / (r + s))
        basis[row_number, positive] = scale / r
        basis[row_number, negative] = -scale / s
    gram = basis @ basis.T
    if not np.allclose(gram, np.eye(n_features - 1), rtol=1e-8, atol=1e-10):
        raise ValidationError("sbp rows must form an orthonormal sequential binary partition")
    if np.linalg.matrix_rank(basis, tol=1e-10) != n_features - 1:
        raise ValidationError("sbp must span all n_features - 1 ILR balances")
    return coded


def _default_sbp_balances(n: int) -> np.ndarray:
    """Build sequential binary partition balances as coded vectors in {-1,0,+1}."""
    balances: list[np.ndarray] = []

    def split(indices: list[int]) -> None:
        if len(indices) < 2:
            return
        mid = len(indices) // 2
        left = indices[:mid]
        right = indices[mid:]
        if not left or not right:
            return
        vec = np.zeros(n, dtype=float)
        vec[left] = 1.0
        vec[right] = -1.0
        balances.append(vec)
        split(left)
        split(right)

    split(list(range(n)))
    return np.asarray(balances, dtype=float)
