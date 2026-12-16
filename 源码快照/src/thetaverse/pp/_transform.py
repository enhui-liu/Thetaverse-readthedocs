"""Normalisation and transformation of abundance matrices.

Microbiome abundances are compositional: a sample's values are constrained by
its sequencing depth, so raw counts are not comparable across samples and
ordinary correlation and difference tests are biased on them. The transforms
here are the standard responses — total-sum scaling for a common scale, and
the centred log-ratio for moving the data into a space where Euclidean
geometry is meaningful.

Every function writes its result into a layer and leaves ``X`` pointing at it,
so the untransformed matrix stays reachable through the layer it came from.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData
from ._measurement import track_measurement

__all__ = [
    "relative_abundance",
    "presence_absence",
    "normalize_total",
    "clr",
    "log_transform",
    "rarefy",
    "scale_features",
    "RAW_LAYER",
]

_logger = get_logger("pp")

#: Layer name under which the pre-transform matrix is preserved.
RAW_LAYER = K.LAYER_COUNTS


@track_measurement
def normalize_total(
    tdata: ThetaData,
    *,
    target_sum: float | None = None,
    layer: str | None = None,
    out_layer: str = "normalized",
    key_added: str | None = None,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Normalize each sample to a common library size.

    This is the total-count normalization boundary. By default, ``target_sum=None``
    uses the median positive sample total; pass an explicit positive value to
    choose a fixed scale. The original matrix is preserved in
    ``layers["counts"]`` and the normalized matrix is written to ``X`` and
    ``layers[out_layer]``. ``key_added`` optionally stores each sample's size
    factor (original total divided by the effective target sum).

    Unlike :func:`relative_abundance`, this operation preserves a count-like
    library-size scale by default rather than closing every row to one.
    Negative, non-finite and non-numeric values fail before any result is
    returned. Zero-total samples remain all-zero with a size factor of zero.

    Parameters
    ----------
    tdata
        Source :class:`~thetaverse.core.ThetaData` or
        :class:`~thetaverse.core.SparseThetaData`.
    target_sum
        Positive target total. ``None`` (default) selects the median positive
        sample total.
    layer
        Matrix to normalize. Defaults to ``X``.
    out_layer
        Layer receiving the normalized matrix.
    key_added
        Optional ``obs`` column receiving original/effective library sizes.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds the statistics and transform passes for dense
        backed and native CSR tables; ``None`` retains the historical
        whole-matrix path.
    copy
        Work on a copy (default) rather than modifying ``tdata`` in place.

    Returns
    -------
    ThetaData or SparseThetaData
        Normalized data with the source representation and layers preserved.

    Raises
    ------
    ValidationError
        If the target is invalid, the matrix is non-numeric/non-finite or all
        samples have zero total.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.pp import normalize_total
    >>> X = pd.DataFrame([[1, 3], [2, 6]], index=["s1", "s2"], columns=["a", "b"])
    >>> normalize_total(ThetaData(X), target_sum=10).X.sum(axis=1).tolist()
    [10.0, 10.0]
    """
    if target_sum is not None:
        if isinstance(target_sum, bool) or not isinstance(target_sum, (int, float)):
            raise ValidationError("target_sum must be a positive finite number or None")
        target_sum = float(target_sum)
        if not np.isfinite(target_sum) or target_sum <= 0:
            raise ValidationError("target_sum must be a positive finite number or None")
    if key_added is not None and (not isinstance(key_added, str) or not key_added.strip()):
        raise ValidationError("key_added must be a non-empty string or None")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata
    if size is not None:
        totals = np.zeros(target.n_obs, dtype=float)
        for block, _start, _end in target.chunked_vars(size, layer=layer):
            if isinstance(target, SparseThetaData):
                matrix_block = block.to_scipy()
                try:
                    values = matrix_block.data.astype(float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"normalize_total requires a numeric matrix for layer {layer!r}"
                    ) from exc
                totals += np.asarray(matrix_block.sum(axis=1)).ravel()
            else:
                try:
                    values = block.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"normalize_total requires a numeric matrix for layer {layer!r}"
                    ) from exc
                totals += values.sum(axis=1)
            if values.size and (not np.isfinite(values).all() or float(values.min()) < 0):
                raise ValidationError("normalize_total requires finite, non-negative matrix values")
        matrix = None
        values = None
    elif isinstance(target, SparseThetaData):
        matrix = target.to_scipy(layer)
        values = matrix.data.astype(float, copy=False)
        totals = np.asarray(matrix.sum(axis=1)).ravel().astype(float, copy=False)
    else:
        try:
            matrix = target.get_matrix(layer)
            values = matrix.to_numpy(dtype=float, copy=False)
            totals = values.sum(axis=1)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError(
                f"normalize_total requires a numeric matrix for layer {layer!r}"
            ) from exc

    if size is None and values.size and (not np.isfinite(values).all() or float(values.min()) < 0):
        raise ValidationError("normalize_total requires finite, non-negative matrix values")
    positive = totals > 0
    if target_sum is None:
        if not positive.any():
            raise ValidationError("normalize_total needs at least one positive sample total")
        effective_target = float(np.median(totals[positive]))
    else:
        effective_target = target_sum

    empty = ~positive
    if empty.any():
        _logger.warning(
            "normalize_total: %d sample(s) have zero total abundance and stay all-zero: %s",
            int(empty.sum()),
            ", ".join(map(str, target.obs_names[empty].tolist()[:5])),
        )
    factors = np.zeros_like(totals, dtype=float)
    np.divide(effective_target, totals, out=factors, where=positive)

    _preserve_raw(target)
    if size is not None:
        if isinstance(target, SparseThetaData):
            from scipy import sparse

            blocks = [
                block.to_scipy().multiply(factors[:, None]).tocsr()
                for block, _start, _end in target.chunked_vars(size, layer=layer)
            ]
            scaled = (
                sparse.hstack(blocks, format="csr")
                if blocks
                else sparse.csr_matrix((target.n_obs, target.n_vars), dtype=float)
            )
        else:
            scaled = pd.DataFrame(
                np.empty((target.n_obs, target.n_vars), dtype=float),
                index=target.obs_names,
                columns=target.var_names,
            )
            for block, start, end in target.chunked_vars(size, layer=layer):
                block_values = block.to_numpy(dtype=float, copy=False)
                scaled.iloc[:, start:end] = block_values * factors[:, None]
        target.layers[out_layer] = scaled
        target.X = scaled
    elif isinstance(target, SparseThetaData):
        assert matrix is not None  # whole-matrix path: extracted above
        scaled = matrix.multiply(factors[:, None]).tocsr()
        target.layers[out_layer] = scaled
        target.X = scaled
    else:
        assert matrix is not None  # whole-matrix path: extracted above
        scaled = matrix.mul(factors, axis=0)
        target.layers[out_layer] = scaled
        target.X = scaled

    if key_added is not None:
        size_factors = np.zeros_like(totals, dtype=float)
        np.divide(totals, effective_target, out=size_factors)
        target.obs[key_added.strip()] = size_factors
    target.record(
        "pp.normalize_total",
        layer=layer,
        out_layer=out_layer,
        target_sum=target_sum,
        effective_target_sum=effective_target,
        key_added=key_added.strip() if key_added is not None else None,
        chunk_size=int(size) if size is not None else None,
        notes=f"{int(empty.sum())} empty sample(s)" if empty.any() else None,
    )
    _logger.info(
        "normalize_total: target sum %.6g across %d sample(s)",
        effective_target,
        target.n_obs,
    )
    return target


def _preserve_raw(tdata: ThetaData) -> None:
    """Stash the current ``X`` as the ``counts`` layer, if not already stored."""
    if RAW_LAYER not in tdata.layers:
        tdata.layers[RAW_LAYER] = tdata.X.copy()


@track_measurement
def relative_abundance(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = "relative",
    percent: bool = False,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Scale each sample to sum to 1 (or 100), i.e. total-sum scaling.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Matrix to transform. Defaults to ``X``.
    out_layer
        Layer name to write the result into.
    percent
        Scale to 100 instead of 1.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds sample-total reduction and layer construction
        for dense backed and native CSR tables; ``None`` retains the
        historical whole-matrix path.
    copy
        Work on a copy (default) rather than modifying ``tdata`` in place.

    Returns
    -------
    ThetaData
        With ``X`` and ``layers[out_layer]`` holding the relative abundances.

    Notes
    -----
    A sample whose total is zero would divide by zero; such samples are left as
    all-zero rows and reported in a warning rather than becoming NaN.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.pp import relative_abundance
    >>> X = pd.DataFrame([[1, 3]], index=["s1"], columns=["a", "b"])
    >>> relative_abundance(ThetaData(X)).X.round(2).values.tolist()
    [[0.25, 0.75]]
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata
    if size is not None:
        totals = np.zeros(target.n_obs, dtype=float)
        for block, _start, _end in target.chunked_vars(size, layer=layer):
            if isinstance(target, SparseThetaData):
                matrix_block = block.to_scipy()
                totals += np.asarray(matrix_block.sum(axis=1)).ravel()
            else:
                totals += block.sum(axis=1).to_numpy(dtype=float, copy=False)

        scale = 100.0 if percent else 1.0
        if isinstance(target, SparseThetaData):
            from scipy import sparse

            empty_mask = totals == 0
            empty = target.obs_names[empty_mask].tolist()
            factors = np.zeros_like(totals, dtype=float)
            np.divide(scale, totals, out=factors, where=~empty_mask)
            blocks = [
                block.to_scipy().multiply(factors[:, None]).tocsr()
                for block, _start, _end in target.chunked_vars(size, layer=layer)
            ]
            scaled = (
                sparse.hstack(blocks, format="csr")
                if blocks
                else sparse.csr_matrix((target.n_obs, target.n_vars), dtype=float)
            )
        else:
            empty_mask = totals <= 0
            empty = target.obs_names[empty_mask].tolist()
            safe_totals = pd.Series(totals, index=target.obs_names).replace(0, np.nan)
            scaled = pd.DataFrame(
                np.empty((target.n_obs, target.n_vars), dtype=float),
                index=target.obs_names,
                columns=target.var_names,
            )
            for block, start, end in target.chunked_vars(size, layer=layer):
                values = block.div(safe_totals, axis=0).fillna(0.0)
                if percent:
                    values = values * 100.0
                scaled.iloc[:, start:end] = values.to_numpy(dtype=float, copy=False)
        if empty:
            _logger.warning(
                "relative_abundance: %d sample(s) have zero total abundance and stay all-zero: %s",
                len(empty),
                ", ".join(map(str, empty[:5])),
            )
        _preserve_raw(target)
        target.layers[out_layer] = scaled
        target.X = scaled
        target.record(
            "pp.relative_abundance",
            layer=layer,
            out_layer=out_layer,
            percent=percent,
            chunk_size=int(size),
            notes=f"{len(empty)} empty sample(s)" if empty else None,
        )
        return target

    if isinstance(target, SparseThetaData):
        matrix = target.to_scipy(layer)
        totals = np.asarray(matrix.sum(axis=1)).ravel().astype(float, copy=False)
        empty_mask = totals == 0
        empty = target.obs_names[empty_mask].tolist()
        if empty:
            _logger.warning(
                "relative_abundance: %d sample(s) have zero total abundance and stay all-zero: %s",
                len(empty),
                ", ".join(map(str, empty[:5])),
            )
        factors = np.zeros_like(totals, dtype=float)
        np.divide(100.0 if percent else 1.0, totals, out=factors, where=~empty_mask)
        scaled = matrix.multiply(factors[:, None]).tocsr()
        _preserve_raw(target)
        target.layers[out_layer] = scaled
        target.X = scaled
        target.record(
            "pp.relative_abundance",
            layer=layer,
            out_layer=out_layer,
            percent=percent,
            notes=f"{len(empty)} empty sample(s)" if empty else None,
        )
        return target
    matrix = target.get_matrix(layer)
    totals = matrix.sum(axis=1)

    empty = totals[totals <= 0].index.tolist()
    if empty:
        _logger.warning(
            "relative_abundance: %d sample(s) have zero total abundance and stay all-zero: %s",
            len(empty),
            ", ".join(map(str, empty[:5])),
        )

    safe_totals = totals.replace(0, np.nan)
    scaled = matrix.div(safe_totals, axis=0).fillna(0.0)
    if percent:
        scaled = scaled * 100.0

    _preserve_raw(target)
    target.layers[out_layer] = scaled
    target.X = scaled
    target.record(
        "pp.relative_abundance",
        layer=layer,
        out_layer=out_layer,
        percent=percent,
        notes=f"{len(empty)} empty sample(s)" if empty else None,
    )
    return target


@track_measurement
def presence_absence(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = K.LAYER_PRESENCE_ABSENCE,
    detection: float = 0.0,
    copy: bool = True,
) -> ThetaData:
    """Convert a non-negative abundance table to a binary presence table.

    Values strictly greater than ``detection`` become one and all other values
    become zero. The source matrix is retained in ``layers["counts"]`` when
    that layer does not already exist. This is the explicit feature-table
    boundary used by presence/absence distances such as Jaccard; it does not
    claim that a zero is a biological absence when the assay's detection limit
    is unknown.

    Parameters
    ----------
    tdata
        Source data with finite, non-negative numeric values.
    layer
        Matrix to binarise. Defaults to ``X``.
    out_layer
        Layer receiving the binary matrix; defaults to
        ``"presence_absence"``.
    detection
        Non-negative detection threshold. A value equal to the threshold is
        treated as absent.
    copy
        Work on a copy by default.

    Returns
    -------
    ThetaData
        Data with ``X`` and ``layers[out_layer]`` containing only zero/one
        values, preserving dense or CSR storage.

    Raises
    ------
    ValidationError
        If the threshold or input matrix is invalid.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.pp import presence_absence
    >>> X = pd.DataFrame([[0, 2, 4], [1, 0, 0]], index=["s1", "s2"])
    >>> presence_absence(ThetaData(X)).X.values.tolist()
    [[0.0, 1.0, 1.0], [1.0, 0.0, 0.0]]
    """
    if isinstance(detection, (bool, np.bool_)) or not isinstance(
        detection, (int, float, np.integer, np.floating)
    ):
        raise ValidationError("detection must be a finite non-negative number")
    detection = float(detection)
    if not np.isfinite(detection) or detection < 0:
        raise ValidationError("detection must be a finite non-negative number")

    target = tdata.copy() if copy else tdata
    if isinstance(target, SparseThetaData):
        matrix = target.to_scipy(layer)
        values = matrix.data.astype(float, copy=False)
        if values.size and not np.isfinite(values).all():
            raise ValidationError("presence_absence requires finite matrix values")
        if values.size and float(values.min()) < 0:
            raise ValidationError("presence_absence requires non-negative matrix values")
        binary = matrix.copy()
        binary.data = (binary.data > detection).astype(float, copy=False)
        binary.eliminate_zeros()
        _preserve_raw(target)
        target.layers[out_layer] = binary
        target.X = binary
        target.record(
            "pp.presence_absence",
            layer=layer,
            out_layer=out_layer,
            detection=detection,
        )
        return target

    try:
        matrix = target.get_matrix(layer)
        values = matrix.to_numpy(dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError(
            f"presence_absence requires a numeric matrix for layer {layer!r}"
        ) from exc
    if values.size and not np.isfinite(values).all():
        raise ValidationError("presence_absence requires finite matrix values")
    if values.size and float(values.min()) < 0:
        raise ValidationError("presence_absence requires non-negative matrix values")

    binary = pd.DataFrame(
        (values > detection).astype(float),
        index=matrix.index,
        columns=matrix.columns,
    )
    _preserve_raw(target)
    target.layers[out_layer] = binary
    target.X = binary
    target.record(
        "pp.presence_absence",
        layer=layer,
        out_layer=out_layer,
        detection=detection,
    )
    return target


@track_measurement
def clr(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = "clr",
    pseudocount: float | Literal["auto"] = "auto",
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Apply the centred log-ratio transform.

    For a sample vector :math:`x`, the CLR is
    :math:`\\log(x_i) - \\frac{1}{D}\\sum_j \\log(x_j)`: each value is expressed
    relative to the geometric mean of its own sample. This removes the
    depth constraint that makes raw compositional data misleading, at the cost
    of requiring strictly positive values — hence the pseudocount.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Matrix to transform. Defaults to ``X``.
    out_layer
        Layer name to write the result into.
    pseudocount
        Value added before taking logarithms. ``"auto"`` uses half the smallest
        non-zero value in the matrix, which keeps the added mass below anything
        actually observed. Pass a number to set it explicitly, or ``0`` if the
        data are already strictly positive.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds the dense intermediate arrays while computing
        row-wise geometric means; strictly positive native CSR input retains
        CSR output when ``pseudocount=0``. ``None`` retains the historical
        whole-matrix path.
    copy
        Work on a copy (default).

    Returns
    -------
    ThetaData
        With ``X`` and ``layers[out_layer]`` holding CLR values. These are
        negative as well as positive, so :meth:`ThetaData.validate` on the
        result needs ``allow_negative=True``.

    Raises
    ------
    ValidationError
        If the matrix holds negative values, or if a zero remains after the
        pseudocount is applied.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata

    if size is not None:
        from scipy import sparse

        explicit_offset: float | None
        if pseudocount == "auto":
            explicit_offset = None
        else:
            try:
                explicit_offset = float(pseudocount)
            except (TypeError, ValueError) as exc:
                raise ValidationError(
                    "pseudocount must be non-negative and finite (a finite "
                    f"non-negative number), got {pseudocount!r}"
                ) from exc
            if not np.isfinite(explicit_offset) or explicit_offset < 0:
                raise ValidationError(
                    "pseudocount must be non-negative and finite (a finite "
                    f"non-negative number), got {pseudocount!r}"
                )

        minimum_positive = np.inf
        for block, _start, _end in target.chunked_vars(size, layer=layer):
            if isinstance(target, SparseThetaData):
                sparse_block = block.to_scipy()
                try:
                    values = sparse_block.data.astype(float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"CLR requires a numeric matrix for layer {layer!r}"
                    ) from exc
            else:
                try:
                    values = block.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"CLR requires a numeric matrix for layer {layer!r}"
                    ) from exc
            if values.size and not np.isfinite(values).all():
                raise ValidationError("CLR requires finite input values")
            if values.size and float(values.min()) < 0:
                raise ValidationError(
                    "CLR requires non-negative input; the matrix contains negative values. "
                    "It looks like this data has already been transformed."
                )
            positive_values = values[values > 0]
            if positive_values.size:
                minimum_positive = min(minimum_positive, float(positive_values.min()))
            if (
                isinstance(target, SparseThetaData)
                and explicit_offset == 0.0
                and sparse_block.nnz != target.n_obs * (_end - _start)
            ):
                raise ValidationError(
                    "CLR with pseudocount=0 on SparseThetaData requires a strictly "
                    "positive table; implicit zeros remain. Use a positive pseudocount "
                    "on a dense ThetaData (or materialise explicitly with to_tdata())."
                )

        offset = (
            float(minimum_positive / 2.0)
            if explicit_offset is None and np.isfinite(minimum_positive)
            else 1e-6
            if explicit_offset is None
            else explicit_offset
        )
        row_log_sums = np.zeros(target.n_obs, dtype=float)
        for block, _start, _end in target.chunked_vars(size, layer=layer):
            if isinstance(target, SparseThetaData):
                sparse_block = block.to_scipy()
                if offset == 0.0:
                    values = sparse_block.data.astype(float, copy=False)
                    if values.size and (values <= 0).any():
                        raise ValidationError("CLR requires strictly positive input values")
                    logged = sparse_block.copy()
                    logged.data = np.log(values)
                    row_log_sums += np.asarray(logged.sum(axis=1)).ravel()
                else:
                    values = sparse_block.toarray().astype(float, copy=False)
                    shifted = values + offset
                    if shifted.size and (shifted <= 0).any():
                        raise ValidationError(
                            "CLR requires strictly positive values after adding "
                            f"pseudocount={offset}"
                        )
                    row_log_sums += np.log(shifted).sum(axis=1)
            else:
                try:
                    values = block.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"CLR requires a numeric matrix for layer {layer!r}"
                    ) from exc
                shifted = values + offset
                if shifted.size and (shifted <= 0).any():
                    raise ValidationError(
                        f"CLR requires strictly positive values after adding pseudocount={offset}"
                    )
                row_log_sums += np.log(shifted).sum(axis=1)

        if target.n_vars < 1:
            raise ValidationError("CLR needs at least one feature")
        row_means = row_log_sums / float(target.n_vars)
        if isinstance(target, SparseThetaData) and offset == 0.0:
            blocks = []
            for block, _start, _end in target.chunked_vars(size, layer=layer):
                logged = block.to_scipy().copy()
                logged.data = np.log(logged.data.astype(float, copy=False))
                logged.data -= np.repeat(row_means, np.diff(logged.indptr))
                blocks.append(logged)
            result = (
                sparse.hstack(blocks, format="csr")
                if blocks
                else sparse.csr_matrix((target.n_obs, target.n_vars), dtype=float)
            )
            note = "CSR-preserving feature-window CLR for strictly-positive input"
        else:
            result = pd.DataFrame(
                np.empty((target.n_obs, target.n_vars), dtype=float),
                index=target.obs_names,
                columns=target.var_names,
            )
            for block, start, end in target.chunked_vars(size, layer=layer):
                if isinstance(target, SparseThetaData):
                    values = block.to_scipy().toarray().astype(float, copy=False)
                else:
                    values = block.to_numpy(dtype=float, copy=False)
                transformed = np.log(values + offset) - row_means[:, None]
                result.iloc[:, start:end] = transformed
            note = "values are now signed; validate with allow_negative=True"

        _preserve_raw(target)
        target.layers[out_layer] = result
        target.X = result
        target.record(
            "pp.clr",
            layer=layer,
            out_layer=out_layer,
            pseudocount=offset,
            chunk_size=int(size),
            notes=note,
        )
        return target

    # A strictly-positive sparse table has no implicit values to replace. In
    # that case CLR can be computed from the stored CSR payload and the result
    # remains aligned (although it is generally no longer storage-sparse).
    # Tables containing zeros still require the dense pseudocount boundary.
    if isinstance(target, SparseThetaData) and pseudocount != "auto":
        try:
            offset = float(pseudocount)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                "pseudocount must be non-negative and finite (a finite "
                f"non-negative number), got {pseudocount!r}"
            ) from exc
        if not np.isfinite(offset) or offset < 0:
            raise ValidationError(
                "pseudocount must be non-negative and finite (a finite "
                f"non-negative number), got {pseudocount!r}"
            )
        if offset == 0.0:
            sparse_matrix = target.to_scipy(layer)
            sparse_matrix = sparse_matrix.copy()
            sparse_matrix.eliminate_zeros()
            if sparse_matrix.data.size and not np.isfinite(sparse_matrix.data).all():
                raise ValidationError("CLR requires finite input values")
            if sparse_matrix.data.size and float(sparse_matrix.data.min()) <= 0:
                raise ValidationError("CLR requires strictly positive input values")
            expected_nnz = sparse_matrix.shape[0] * sparse_matrix.shape[1]
            if sparse_matrix.nnz != expected_nnz:
                raise ValidationError(
                    "CLR with pseudocount=0 on SparseThetaData requires a strictly "
                    "positive table; implicit zeros remain. Use a positive pseudocount "
                    "on a dense ThetaData (or materialise explicitly with to_tdata())."
                )
            if sparse_matrix.shape[1] < 1:
                raise ValidationError("CLR needs at least one feature")
            logged = sparse_matrix.copy()
            logged.data = np.log(logged.data)
            row_means = np.asarray(logged.sum(axis=1)).ravel() / sparse_matrix.shape[1]
            logged.data -= np.repeat(row_means, np.diff(logged.indptr))

            _preserve_raw(target)
            target.layers[out_layer] = logged
            target.X = logged
            target.record(
                "pp.clr",
                layer=layer,
                out_layer=out_layer,
                pseudocount=offset,
                notes="CSR-preserving CLR for strictly-positive input",
            )
            return target

    matrix = target.get_matrix(layer)
    values = matrix.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValidationError("CLR requires finite input values")
    if np.nanmin(values, initial=0.0) < 0:
        raise ValidationError(
            "CLR requires non-negative input; the matrix contains negative values. "
            "It looks like this data has already been transformed."
        )

    if pseudocount == "auto":
        positive = values[values > 0]
        offset = float(positive.min() / 2.0) if positive.size else 1e-6
        _logger.debug("clr: using automatic pseudocount %g", offset)
    else:
        try:
            offset = float(pseudocount)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                "pseudocount must be non-negative and finite (a finite "
                f"non-negative number), got {pseudocount!r}"
            ) from exc
        if not np.isfinite(offset) or offset < 0:
            raise ValidationError(
                "pseudocount must be non-negative and finite (a finite "
                f"non-negative number), got {pseudocount!r}"
            )

    from .._accel import clr_rows

    try:
        transformed = clr_rows(values, pseudocount=offset)
    except ValueError as exc:
        raise ValidationError(
            "CLR requires strictly positive values, but zeros remain after adding "
            f"pseudocount={offset}. Pass a larger pseudocount. ({exc})"
        ) from exc
    result = pd.DataFrame(transformed, index=matrix.index, columns=matrix.columns)

    _preserve_raw(target)
    target.layers[out_layer] = result
    target.X = result
    target.record(
        "pp.clr",
        layer=layer,
        out_layer=out_layer,
        pseudocount=offset,
        notes="values are now signed; validate with allow_negative=True",
    )
    return target


@track_measurement
def log_transform(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = "log1p",
    base: float | None = None,
    pseudocount: float = 1.0,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Apply ``log(x + pseudocount)``, compressing a long abundance tail.

    Parameters
    ----------
    base
        Logarithm base. ``None`` (default) uses the natural logarithm.
    pseudocount
        Added before the logarithm; the default of 1 makes zeros map to zero.
        For ``SparseThetaData``, the default ``pseudocount=1`` maps implicit
        zeros to zero and is evaluated directly on the CSR payload. Other
        pseudocounts necessarily make every implicit zero non-zero and
        therefore use the explicit dense compute boundary.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds dense/backed intermediate arrays and preserves
        CSR output for the default sparse ``pseudocount=1`` path; ``None``
        retains the historical whole-matrix path.
    """
    if base is not None:
        try:
            log_base = float(base)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"log base must be positive and not 1, got {base}. "
                "Pass base=None for the natural logarithm."
            ) from exc
        if not np.isfinite(log_base) or log_base <= 0 or log_base == 1:
            raise ValidationError(
                f"log base must be positive and not 1, got {base}. "
                "Pass base=None for the natural logarithm."
            )
    else:
        log_base = None
    try:
        offset = float(pseudocount)
    except (TypeError, ValueError) as exc:
        raise ValidationError(
            f"pseudocount must be a finite non-negative number, got {pseudocount!r}"
        ) from exc
    if not np.isfinite(offset) or offset < 0:
        raise ValidationError(
            f"pseudocount must be a finite non-negative number, got {pseudocount!r}"
        )
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata
    csr_preserving = isinstance(target, SparseThetaData) and offset == 1.0

    if size is not None:
        if csr_preserving:
            from scipy import sparse

            blocks = []
            for block, _start, _end in target.chunked_vars(size, layer=layer):
                sparse_block = block.to_scipy()
                values = sparse_block.data.astype(float, copy=False)
                if values.size and not np.isfinite(values).all():
                    raise ValidationError("log_transform requires finite input values")
                shifted = values + 1.0
                if shifted.size and (shifted <= 0).any():
                    raise ValidationError(
                        "log_transform needs positive values after adding pseudocount=1.0"
                    )
                transformed = sparse_block.copy()
                transformed.data = np.log1p(values)
                if log_base is not None:
                    transformed.data /= np.log(log_base)
                transformed.eliminate_zeros()
                blocks.append(transformed)
            result = (
                sparse.hstack(blocks, format="csr")
                if blocks
                else sparse.csr_matrix((target.n_obs, target.n_vars), dtype=float)
            )
        else:
            result = pd.DataFrame(
                np.empty((target.n_obs, target.n_vars), dtype=float),
                index=target.obs_names,
                columns=target.var_names,
            )
            for block, start, end in target.chunked_vars(size, layer=layer):
                try:
                    if isinstance(target, SparseThetaData):
                        values = block.to_scipy().toarray().astype(float, copy=False)
                    else:
                        values = block.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"log_transform requires a numeric matrix for layer {layer!r}"
                    ) from exc
                if values.size and not np.isfinite(values).all():
                    raise ValidationError("log_transform requires finite input values")
                shifted = values + offset
                if shifted.size and (shifted <= 0).any():
                    raise ValidationError(
                        f"log_transform needs positive values after adding pseudocount={offset}"
                    )
                transformed = (
                    np.log(shifted) if log_base is None else np.log(shifted) / np.log(log_base)
                )
                result.iloc[:, start:end] = transformed

        _preserve_raw(target)
        target.layers[out_layer] = result
        target.X = result
        target.record(
            "pp.log_transform",
            layer=layer,
            out_layer=out_layer,
            base=base,
            pseudocount=offset,
            chunk_size=int(size),
            notes="CSR-preserving feature-window log1p transform" if csr_preserving else None,
        )
        return target

    # ``log(x + 1)`` maps the implicit zeros in a CSR matrix to exactly zero,
    # so transform only the stored values and retain native sparse storage.
    # Any other offset gives implicit zeros a non-zero baseline and would make
    # the result mathematically dense; leave that case on the explicit pandas
    # boundary below rather than pretending sparse storage is lossless.
    if isinstance(target, SparseThetaData) and offset == 1.0:
        matrix = target.to_scipy(layer)
        values = matrix.data
        if values.size and not np.isfinite(values).all():
            raise ValidationError("log_transform requires finite input values")
        shifted = values + 1.0
        if shifted.size and (shifted <= 0).any():
            raise ValidationError(
                "log_transform needs positive values after adding pseudocount=1.0"
            )
        transformed = matrix.copy()
        transformed.data = np.log1p(values)
        if log_base is not None:
            transformed.data /= np.log(log_base)
        transformed.eliminate_zeros()

        _preserve_raw(target)
        target.layers[out_layer] = transformed
        target.X = transformed
        target.record(
            "pp.log_transform",
            layer=layer,
            out_layer=out_layer,
            base=base,
            pseudocount=offset,
            notes="CSR-preserving log1p transform; implicit zeros remain zero",
        )
        return target

    matrix = target.get_matrix(layer)
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValidationError("log_transform requires finite input values")
    shifted = values + offset
    if (shifted <= 0).any():
        raise ValidationError(
            f"log_transform needs positive values after adding pseudocount={offset}"
        )
    transformed = np.log(shifted) if log_base is None else np.log(shifted) / np.log(log_base)
    result = pd.DataFrame(transformed, index=matrix.index, columns=matrix.columns)

    _preserve_raw(target)
    target.layers[out_layer] = result
    target.X = result
    target.record(
        "pp.log_transform", layer=layer, out_layer=out_layer, base=base, pseudocount=offset
    )
    return target


@track_measurement
def rarefy(
    tdata: ThetaData,
    *,
    depth: int | Literal["min"] = "min",
    layer: str | None = None,
    out_layer: str = "rarefied",
    with_replacement: bool = False,
    seed: int | None = 0,
    drop_shallow: bool = True,
    copy: bool = True,
    chunk_size: int | None = None,
) -> ThetaData:
    """Subsample every sample to a common sequencing depth.

    Rarefaction equalises depth so that richness-based diversity metrics are
    comparable across samples. It discards data by construction, so prefer a
    ratio transform for differential testing and use this mainly for richness
    and for metrics that assume equal effort. By default reads are sampled
    without replacement; ``with_replacement=True`` uses an explicit multinomial
    draw.

    Parameters
    ----------
    tdata
        Source tdata. The matrix must hold integer-like counts.
    depth
        Target depth per sample, or ``"min"`` for the smallest sample total.
    layer
        Matrix to draw from. Defaults to ``X``.
    out_layer
        Layer name to write the result into.
    with_replacement
        Draw from a multinomial distribution instead of a multivariate
        hypergeometric distribution. The default is ``False``.
    seed
        Seed for the random generator, making the result reproducible. ``None``
        draws from fresh entropy.
    drop_shallow
        Remove samples with fewer reads than ``depth``. When false they are
        kept unchanged, which leaves depth unequal.
    copy
        Work on a copy (default).
    chunk_size
        Optional maximum number of samples held in the rarefaction working
        window. With a positive value, dense and CSR tables are validated and
        sampled block by block while preserving the historical row order and
        random-seed reproducibility. ``None`` retains the whole-table path.

    Returns
    -------
    ThetaData

    Raises
    ------
    ValidationError
        If the matrix is not count-like, if the replacement flag is invalid, or
        if no sample reaches ``depth``.
    """
    if not isinstance(with_replacement, (bool, np.bool_)):
        raise ValidationError("with_replacement must be a boolean")
    with_replacement = bool(with_replacement)
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata
    if isinstance(target, SparseThetaData):
        if size is not None:
            # A sparse chunk keeps CSR storage and only materialises the
            # selected observation window. Two passes are required: one to
            # determine the common depth and validate every stored value, and
            # one to consume the RNG in the same row order as the legacy path.
            totals = np.empty(target.n_obs, dtype=np.int64)
            for block, start, end in target.chunked_X(size, layer=layer):
                values = block.data.astype(float, copy=False)
                if values.size and (not np.isfinite(values).all() or float(values.min()) < 0):
                    raise ValidationError("rarefy requires non-negative counts")
                if values.size and not np.allclose(values, np.round(values)):
                    raise ValidationError(
                        "rarefy requires integer counts, but the matrix holds fractional values. "
                        "Rarefy the raw count layer rather than a normalised one."
                    )
                totals[start:end] = (
                    np.asarray(block.sum(axis=1)).ravel().astype(np.int64, copy=False)
                )
            if totals.size == 0:
                raise ValidationError("rarefy requires at least one sample")
            target_depth = int(totals.min()) if depth == "min" else int(depth)
            if target_depth <= 0:
                raise ValidationError(f"rarefaction depth must be positive, got {target_depth}")

            shallow_mask = totals < target_depth
            shallow = target.obs_names[shallow_mask].tolist()
            if shallow_mask.all():
                raise ValidationError(
                    f"No sample reaches the requested depth of {target_depth}; "
                    f"the deepest has {int(totals.max())}"
                )

            rng = np.random.default_rng(seed)
            rows: list[int] = []
            columns: list[int] = []
            values_out: list[int] = []
            for block, start, _end in target.chunked_X(size, layer=layer):
                for local_row, (row_start, row_end) in enumerate(
                    zip(block.indptr[:-1], block.indptr[1:])
                ):
                    row = start + local_row
                    total = totals[row]
                    feature_counts = block.data[row_start:row_end].astype(np.int64, copy=False)
                    if total < target_depth:
                        drawn = feature_counts
                    elif with_replacement:
                        probabilities = feature_counts.astype(float, copy=False) / float(total)
                        drawn = rng.multinomial(target_depth, probabilities)
                    elif total == target_depth:
                        drawn = feature_counts
                    else:
                        drawn = rng.multivariate_hypergeometric(feature_counts, target_depth)
                    keep = drawn > 0
                    if np.any(keep):
                        rows.extend([row] * int(keep.sum()))
                        columns.extend(block.indices[row_start:row_end][keep].tolist())
                        values_out.extend(drawn[keep].tolist())
            from scipy import sparse

            rarefied = sparse.csr_matrix(
                (values_out, (rows, columns)),
                shape=(target.n_obs, target.n_vars),
                dtype=np.int64,
            )

            _preserve_raw(target)
            target.layers[out_layer] = rarefied
            target.X = rarefied
            record_params = {
                "depth": target_depth,
                "with_replacement": with_replacement,
                "seed": seed,
                "drop_shallow": drop_shallow,
                "layer": layer,
                "out_layer": out_layer,
                "notes": f"{len(shallow)} sample(s) below depth",
                "chunk_size": int(size),
            }
            target.record("pp.rarefy", **record_params)

            if shallow and drop_shallow:
                _logger.info(
                    "rarefy: dropping %d sample(s) shallower than %d",
                    len(shallow),
                    target_depth,
                )
                target = target.subset(obs=target.obs_names[~shallow_mask].tolist())
            return target

        matrix = target.to_scipy(layer)
        values = matrix.data.astype(float, copy=False)
        if values.size and np.nanmin(values, initial=0.0) < 0:
            raise ValidationError("rarefy requires non-negative counts")
        if not np.allclose(values, np.round(values)):
            raise ValidationError(
                "rarefy requires integer counts, but the matrix holds fractional values. "
                "Rarefy the raw count layer rather than a normalised one."
            )

        counts = matrix.copy()
        counts.data = np.round(counts.data).astype(np.int64, copy=False)
        totals = np.asarray(counts.sum(axis=1)).ravel()
        if totals.size == 0:
            raise ValidationError("rarefy requires at least one sample")
        target_depth = int(totals.min()) if depth == "min" else int(depth)
        if target_depth <= 0:
            raise ValidationError(f"rarefaction depth must be positive, got {target_depth}")

        shallow_mask = totals < target_depth
        shallow = target.obs_names[shallow_mask].tolist()
        if shallow_mask.all():
            raise ValidationError(
                f"No sample reaches the requested depth of {target_depth}; "
                f"the deepest has {int(totals.max())}"
            )

        rng = np.random.default_rng(seed)
        rows = []
        columns = []
        values_out = []
        for row, (start, end) in enumerate(zip(counts.indptr[:-1], counts.indptr[1:])):
            total = totals[row]
            feature_counts = counts.data[start:end]
            if total < target_depth:
                drawn = feature_counts
            elif with_replacement:
                probabilities = feature_counts.astype(float, copy=False) / float(total)
                drawn = rng.multinomial(target_depth, probabilities)
            elif total == target_depth:
                drawn = feature_counts
            else:
                drawn = rng.multivariate_hypergeometric(feature_counts, target_depth)
            keep = drawn > 0
            if np.any(keep):
                rows.extend([row] * int(keep.sum()))
                columns.extend(counts.indices[start:end][keep].tolist())
                values_out.extend(drawn[keep].tolist())
        from scipy import sparse

        rarefied = sparse.csr_matrix(
            (values_out, (rows, columns)), shape=counts.shape, dtype=np.int64
        )

        _preserve_raw(target)
        target.layers[out_layer] = rarefied
        target.X = rarefied
        target.record(
            "pp.rarefy",
            depth=target_depth,
            with_replacement=with_replacement,
            seed=seed,
            drop_shallow=drop_shallow,
            layer=layer,
            out_layer=out_layer,
            notes=f"{len(shallow)} sample(s) below depth",
        )

        if shallow and drop_shallow:
            _logger.info(
                "rarefy: dropping %d sample(s) shallower than %d", len(shallow), target_depth
            )
            target = target.subset(obs=target.obs_names[~shallow_mask].tolist())
        return target

    matrix = target.get_matrix(layer)
    if size is not None:
        totals = np.empty(target.n_obs, dtype=np.int64)
        for block, start, end in target.chunked_X(size, layer=layer):
            values = block.to_numpy(dtype=float, copy=False)
            if values.size and (not np.isfinite(values).all() or float(values.min()) < 0):
                raise ValidationError("rarefy requires non-negative counts")
            if values.size and not np.allclose(values, np.round(values)):
                raise ValidationError(
                    "rarefy requires integer counts, but the matrix holds fractional values. "
                    "Rarefy the raw count layer rather than a normalised one."
                )
            totals[start:end] = np.rint(values).sum(axis=1).astype(np.int64, copy=False)
        if totals.size == 0:
            raise ValidationError("rarefy requires at least one sample")
        target_depth = int(totals.min()) if depth == "min" else int(depth)
        if target_depth <= 0:
            raise ValidationError(f"rarefaction depth must be positive, got {target_depth}")

        shallow_mask = totals < target_depth
        shallow = [str(s) for s, is_shallow in zip(matrix.index, shallow_mask) if is_shallow]
        if shallow_mask.all():
            raise ValidationError(
                f"No sample reaches the requested depth of {target_depth}; "
                f"the deepest has {int(totals.max())}"
            )

        rng = np.random.default_rng(seed)
        rarefied = np.zeros((target.n_obs, target.n_vars), dtype=np.int64)
        for block, start, end in target.chunked_X(size, layer=layer):
            counts = np.rint(block.to_numpy(dtype=float, copy=False)).astype(np.int64, copy=False)
            for local_row, (sample_counts, total) in enumerate(zip(counts, totals[start:end])):
                row = start + local_row
                if total < target_depth:
                    rarefied[row] = sample_counts
                    continue
                if with_replacement:
                    probabilities = sample_counts.astype(float, copy=False) / float(total)
                    drawn = rng.multinomial(target_depth, probabilities)
                elif total == target_depth:
                    drawn = sample_counts
                else:
                    drawn = rng.multivariate_hypergeometric(sample_counts, target_depth)
                rarefied[row] = drawn

        result = pd.DataFrame(rarefied, index=matrix.index, columns=matrix.columns)

        _preserve_raw(target)
        target.layers[out_layer] = result
        target.X = result
        target.record(
            "pp.rarefy",
            depth=target_depth,
            with_replacement=with_replacement,
            seed=seed,
            drop_shallow=drop_shallow,
            layer=layer,
            out_layer=out_layer,
            notes=f"{len(shallow)} sample(s) below depth",
            chunk_size=int(size),
        )

        if shallow and drop_shallow:
            _logger.info(
                "rarefy: dropping %d sample(s) shallower than %d",
                len(shallow),
                target_depth,
            )
            kept = matrix.index[~shallow_mask].tolist()
            target = target.subset(obs=kept)
        return target

    values = matrix.to_numpy(dtype=float)

    if np.nanmin(values, initial=0.0) < 0:
        raise ValidationError("rarefy requires non-negative counts")
    if not np.allclose(values, np.round(values)):
        raise ValidationError(
            "rarefy requires integer counts, but the matrix holds fractional values. "
            "Rarefy the raw count layer rather than a normalised one."
        )

    counts = np.round(values).astype(np.int64)
    totals = counts.sum(axis=1)
    target_depth = int(totals.min()) if depth == "min" else int(depth)
    if target_depth <= 0:
        raise ValidationError(f"rarefaction depth must be positive, got {target_depth}")

    shallow = [str(s) for s, total in zip(matrix.index, totals) if total < target_depth]
    if len(shallow) == len(matrix.index):
        raise ValidationError(
            f"No sample reaches the requested depth of {target_depth}; "
            f"the deepest has {int(totals.max())}"
        )

    rng = np.random.default_rng(seed)
    rarefied = np.zeros_like(counts)
    for row, (sample_counts, total) in enumerate(zip(counts, totals)):
        if total < target_depth:
            rarefied[row] = sample_counts
            continue
        if with_replacement:
            # Multinomial: every draw is independent and can revisit a feature.
            probabilities = sample_counts.astype(float, copy=False) / float(total)
            drawn = rng.multinomial(target_depth, probabilities)
        elif total == target_depth:
            drawn = sample_counts
        else:
            # Multivariate hypergeometric: sampling reads without replacement.
            drawn = rng.multivariate_hypergeometric(sample_counts, target_depth)
        rarefied[row] = drawn

    result = pd.DataFrame(rarefied, index=matrix.index, columns=matrix.columns)

    _preserve_raw(target)
    target.layers[out_layer] = result
    target.X = result
    target.record(
        "pp.rarefy",
        depth=target_depth,
        with_replacement=with_replacement,
        seed=seed,
        drop_shallow=drop_shallow,
        layer=layer,
        out_layer=out_layer,
        notes=f"{len(shallow)} sample(s) below depth",
    )

    if shallow and drop_shallow:
        _logger.info("rarefy: dropping %d sample(s) shallower than %d", len(shallow), target_depth)
        kept = [s for s in matrix.index if s not in set(shallow)]
        target = target.subset(obs=kept)
    return target


@track_measurement
def scale_features(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    out_layer: str = "scaled",
    center: bool = True,
    unit_variance: bool = True,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Standardise each feature across samples (z-score).

    Parameters
    ----------
    center
        Subtract the feature mean.
    unit_variance
        Divide by the feature standard deviation. Zero-variance features are
        left at zero rather than becoming NaN.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds dense/backed intermediate arrays and permits
        feature-wise CSR scaling when ``center=False``; ``None`` retains the
        historical whole-matrix path.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    target = tdata.copy() if copy else tdata

    if size is not None:
        from scipy import sparse

        if isinstance(target, SparseThetaData) and not center:
            blocks = []
            for block, _start, _end in target.chunked_vars(size, layer=layer):
                sparse_block = block.to_scipy()
                if unit_variance:
                    means = np.asarray(sparse_block.mean(axis=0)).ravel()
                    second_moments = np.asarray(
                        sparse_block.multiply(sparse_block).mean(axis=0)
                    ).ravel()
                    variance = np.maximum(second_moments - means**2, 0.0)
                    deviation = np.sqrt(variance)
                    factors = np.divide(
                        1.0,
                        deviation,
                        out=np.zeros_like(deviation, dtype=float),
                        where=deviation != 0,
                    )
                    sparse_block = sparse_block.multiply(factors).tocsr()
                blocks.append(sparse_block)
            result = (
                sparse.hstack(blocks, format="csr")
                if blocks
                else sparse.csr_matrix((target.n_obs, target.n_vars), dtype=float)
            )
        else:
            result = pd.DataFrame(
                np.empty((target.n_obs, target.n_vars), dtype=float),
                index=target.obs_names,
                columns=target.var_names,
            )
            for block, start, end in target.chunked_vars(size, layer=layer):
                if isinstance(target, SparseThetaData):
                    values = block.to_scipy().toarray()
                    numeric = pd.DataFrame(
                        values, index=target.obs_names, columns=target.var_names[start:end]
                    )
                else:
                    numeric = block.astype(float)
                transformed = numeric
                if center:
                    transformed = transformed - transformed.mean(axis=0)
                if unit_variance:
                    deviation = numeric.std(axis=0, ddof=0).replace(0, np.nan)
                    transformed = transformed.div(deviation, axis=1).fillna(0.0)
                result.iloc[:, start:end] = transformed.to_numpy(dtype=float, copy=False)

        _preserve_raw(target)
        target.layers[out_layer] = result
        target.X = result
        target.record(
            "pp.scale_features",
            layer=layer,
            out_layer=out_layer,
            center=center,
            unit_variance=unit_variance,
            chunk_size=int(size),
            notes=(
                "CSR-preserving feature-window scaling"
                if isinstance(target, SparseThetaData) and not center
                else "values are now signed; validate with allow_negative=True"
            ),
        )
        return target

    if isinstance(target, SparseThetaData) and not center:
        matrix = target.to_scipy(layer)
        if unit_variance:
            means = np.asarray(matrix.mean(axis=0)).ravel()
            second_moments = np.asarray(matrix.multiply(matrix).mean(axis=0)).ravel()
            variance = np.maximum(second_moments - means**2, 0.0)
            deviation = np.sqrt(variance)
            factors = np.divide(
                1.0,
                deviation,
                out=np.zeros_like(deviation, dtype=float),
                where=deviation != 0,
            )
            result = matrix.multiply(factors).tocsr()
        else:
            result = matrix.copy()

        _preserve_raw(target)
        target.layers[out_layer] = result
        target.X = result
        target.record(
            "pp.scale_features",
            layer=layer,
            out_layer=out_layer,
            center=center,
            unit_variance=unit_variance,
            notes="values are now non-centred; validate with allow_negative=True if needed",
        )
        return target

    matrix = target.get_matrix(layer)
    result = matrix.astype(float)
    if center:
        result = result - result.mean(axis=0)
    if unit_variance:
        deviation = matrix.std(axis=0, ddof=0).replace(0, np.nan)
        result = result.div(deviation, axis=1).fillna(0.0)

    _preserve_raw(target)
    target.layers[out_layer] = result
    target.X = result
    target.record(
        "pp.scale_features",
        layer=layer,
        out_layer=out_layer,
        center=center,
        unit_variance=unit_variance,
        notes="values are now signed; validate with allow_negative=True",
    )
    return target
