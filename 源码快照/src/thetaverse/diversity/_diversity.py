"""Alpha and beta diversity.

Implemented directly on ``numpy``/``scipy`` so that diversity analysis works
with only the core dependencies installed. Alpha metrics and common beta
distances consume ``SparseThetaData`` CSR rows without materialising the
feature table. ``scikit-bio`` remains useful for phylogeny-aware metrics such
as UniFrac, which are not covered here.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = [
    "alpha_diversity",
    "core_metrics",
    "beta_diversity",
    "ALPHA_METRICS",
    "BETA_METRICS",
    "shannon",
    "simpson",
    "chao1",
    "observed_features",
    "pielou_evenness",
]

_logger = get_logger(__name__)

#: Alpha-diversity metrics accepted by :func:`alpha_diversity`.
ALPHA_METRICS: tuple[str, ...] = (
    "shannon",
    "simpson",
    "invsimpson",
    "chao1",
    "observed",
    "pielou",
)

#: Beta-diversity metrics accepted by :func:`beta_diversity`.
BETA_METRICS: tuple[str, ...] = (
    "braycurtis",
    "jaccard",
    "euclidean",
    "aitchison",
    "canberra",
    "cosine",
)


def _proportions(matrix: np.ndarray) -> np.ndarray:
    """Row-normalise a matrix, leaving all-zero rows as zeros."""
    totals = matrix.sum(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        proportions = np.divide(
            matrix, totals, out=np.zeros_like(matrix, dtype=float), where=totals > 0
        )
    return proportions


def shannon(matrix: np.ndarray, *, base: float | None = None) -> np.ndarray:
    """Shannon entropy per row.

    ``H = -sum(p_i * log(p_i))`` over the detected features of each sample.
    Higher values mean more even and more diverse communities.

    Parameters
    ----------
    matrix
        Samples x features, non-negative.
    base
        Logarithm base. ``None`` uses the natural logarithm (units of nats).

    Returns
    -------
    numpy.ndarray
        One entropy value per row.

    Notes
    -----
    Uses optional Cython kernels from :mod:`thetaverse._accel` when compiled
    (same idea as Pyrodigal's native path); otherwise pure NumPy.
    """
    from .._accel import shannon_rows

    return shannon_rows(matrix, base=base)


def simpson(matrix: np.ndarray, *, inverse: bool = False) -> np.ndarray:
    """Simpson index per row.

    Returns ``1 - sum(p_i^2)``, the probability that two reads drawn from a
    sample belong to different features. With ``inverse=True`` returns
    ``1 / sum(p_i^2)`` instead, which is on the scale of an effective number of
    species.

    Parameters
    ----------
    matrix
        Samples x features, non-negative.
    inverse
        Return the inverse Simpson index ``1 / sum(p_i^2)``.

    Returns
    -------
    numpy.ndarray
        One index value per row.
    """
    from .._accel import simpson_rows

    return simpson_rows(matrix, inverse=inverse)


def observed_features(matrix: np.ndarray, *, detection: float = 0.0) -> np.ndarray:
    """Count features detected per row (richness).

    Parameters
    ----------
    matrix
        Samples x features, non-negative.
    detection
        Values strictly greater than this count as present.

    Returns
    -------
    numpy.ndarray
        One richness count per row.
    """
    from .._accel import observed_rows

    return observed_rows(matrix, detection=detection)


def chao1(matrix: np.ndarray) -> np.ndarray:
    """Chao1 richness estimate per row.

    Extrapolates total richness from the number of singletons and doubletons:
    ``S_obs + f1^2 / (2*f2)``, using the bias-corrected form when there are no
    doubletons. Requires integer counts; fractional input is rounded, since a
    singleton is only meaningful on a count scale. Fractional rounding remains
    a legacy behavior with a warning. The curated alpha_diversity entry point
    rejects fractional Chao1 input instead of rounding it.
    """
    from .._accel import chao1_rows

    if not np.equal(matrix, np.floor(matrix)).all():
        import warnings

        warnings.warn(
            "legacy chao1 rounds fractional counts; use integer counts", UserWarning, stacklevel=2
        )
    return chao1_rows(matrix)


def pielou_evenness(matrix: np.ndarray) -> np.ndarray:
    """Pielou's evenness per row: Shannon entropy over its maximum.

    Ranges from 0 (one feature dominates) to 1 (all detected features equally
    abundant). Samples with fewer than two detected features have no defined
    evenness and return 0.
    """
    entropy = shannon(matrix)
    richness = observed_features(matrix)
    with np.errstate(divide="ignore", invalid="ignore"):
        maximum = np.log(richness)
        evenness = np.where(richness > 1, entropy / maximum, 0.0)
    return np.nan_to_num(evenness, nan=0.0, posinf=0.0, neginf=0.0)


def _sparse_alpha(matrix, metrics: list[str]) -> dict[str, np.ndarray]:
    """Compute alpha metrics from CSR rows without creating a dense table."""
    n_rows = matrix.shape[0]
    computed = {name: np.zeros(n_rows, dtype=float) for name in metrics}
    totals = np.asarray(matrix.sum(axis=1)).ravel()

    for row, (start, end) in enumerate(zip(matrix.indptr[:-1], matrix.indptr[1:])):
        counts = matrix.data[start:end].astype(float, copy=False)
        total = float(totals[row])
        if total <= 0:
            continue
        positive = counts[counts > 0]
        proportions = positive / total
        richness = float(positive.size)

        if "shannon" in computed or "pielou" in computed:
            with np.errstate(divide="ignore", invalid="ignore"):
                entropy = float(-np.sum(proportions * np.log(proportions)))
            if "shannon" in computed:
                computed["shannon"][row] = entropy
            if "pielou" in computed and richness > 1:
                computed["pielou"][row] = entropy / np.log(richness)
        if "simpson" in computed or "invsimpson" in computed:
            dominance = float(np.square(proportions).sum())
            if "simpson" in computed:
                computed["simpson"][row] = 1.0 - dominance
            if "invsimpson" in computed and dominance > 0:
                computed["invsimpson"][row] = 1.0 / dominance
        if "observed" in computed:
            computed["observed"][row] = richness
        if "chao1" in computed:
            rounded = np.round(positive)
            singletons = float((rounded == 1).sum())
            doubletons = float((rounded == 2).sum())
            if doubletons > 0:
                computed["chao1"][row] = richness + singletons**2 / (2.0 * doubletons)
            else:
                computed["chao1"][row] = richness + singletons * (singletons - 1.0) / 2.0
    return computed


def alpha_diversity(
    tdata: ThetaData,
    *,
    metric: str | list[str] = "shannon",
    layer: str | None = None,
    chunk_size: int | None = None,
    key_added: str = K.ALPHA_DIVERSITY,
    inplace: bool = True,
) -> pd.DataFrame:
    """Compute per-sample alpha diversity.

    Parameters
    ----------
    tdata
        Source tdata. Use raw or rarefied counts: ``chao1`` and ``observed``
        are only meaningful on counts, since they depend on how many features
        were seen once or twice.
    metric
        One metric name or a list of them. See :data:`ALPHA_METRICS`.
    layer
        Matrix to measure. Defaults to ``X``.
    chunk_size
        Optional maximum number of samples processed per block. A positive
        value keeps the dense and CSR computation paths bounded along the
        observation axis while preserving the output order. ``None`` keeps
        the whole-table path.
    key_added
        Column prefix written into ``tdata.obs``, and the key under which the
        full table is stored in ``tdata.uns``.
    inplace
        Write the results into ``tdata.obs`` and ``tdata.uns``.

    Returns
    -------
    pandas.DataFrame
        Indexed by sample, one column per requested metric.

    Raises
    ------
    ValidationError
        If a metric name is not recognised, or the matrix holds negative
        values.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.diversity import alpha_diversity
    >>> X = pd.DataFrame([[10, 10], [20, 0]], index=["even", "skewed"],
    ...                  columns=["a", "b"])
    >>> result = alpha_diversity(ThetaData(X), metric="shannon", inplace=False)
    >>> bool(result.loc["even", "shannon"] > result.loc["skewed", "shannon"])
    True
    """
    metrics = [metric] if isinstance(metric, str) else list(metric)
    unknown = [m for m in metrics if m not in ALPHA_METRICS]
    if unknown:
        raise ValidationError(
            f"Unknown alpha-diversity metric(s) {unknown}. Available: {list(ALPHA_METRICS)}"
        )

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)

    if "chao1" in metrics:
        declaration = (
            tdata.uns.get("thetaspec_measurement", {})
            if layer is None
            else tdata.uns.get("layer_measurements", {}).get(layer, {})
        )
        if declaration.get("unit") not in (None, "unknown", "count", "counts", "read_count"):
            raise ValidationError(
                "Chao1 requires a count-scale measurement, not normalized or annotation quantities"
            )

    def _validate_nonnegative(values: np.ndarray) -> None:
        """Apply the same finite/non-negative gate to dense and CSR blocks."""
        if values.size and not np.isfinite(values).all():
            raise ValidationError(
                "Alpha diversity requires finite abundances; missing or infinite values "
                "must be handled before computing a metric."
            )
        if values.size and float(values.min()) < 0:
            raise ValidationError(
                "Alpha diversity requires non-negative abundances; the matrix holds negative "
                "values. Compute it before a CLR or scaling transform."
            )
        if "chao1" in metrics and not np.equal(values, np.floor(values)).all():
            raise ValidationError(
                "Chao1 requires integer counts; fractional abundances are not rounded"
            )

    def _dense_metrics(values: np.ndarray) -> dict[str, np.ndarray]:
        computed: dict[str, np.ndarray] = {}
        for name in metrics:
            if name == "shannon":
                computed[name] = shannon(values)
            elif name == "simpson":
                computed[name] = simpson(values)
            elif name == "invsimpson":
                computed[name] = simpson(values, inverse=True)
            elif name == "chao1":
                computed[name] = chao1(values)
            elif name == "observed":
                computed[name] = observed_features(values)
            elif name == "pielou":
                computed[name] = pielou_evenness(values)
        return computed

    if size is not None:
        # Keep only the small metric vectors in memory.  The chunk iterators
        # retain CSR storage for sparse assays and slice backed dense frames
        # without eagerly constructing a second full table.
        pieces: dict[str, list[np.ndarray]] = {name: [] for name in metrics}
        if isinstance(tdata, SparseThetaData):
            for block, _, _ in tdata.chunked_X(size, layer=layer):
                _validate_nonnegative(block.data)
                partial = _sparse_alpha(block, metrics)
                for name in metrics:
                    pieces[name].append(partial[name])
        else:
            for block, _, _ in tdata.chunked_X(size, layer=layer):
                try:
                    values = block.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"alpha_diversity requires a numeric matrix for layer {layer!r}"
                    ) from exc
                _validate_nonnegative(values)
                partial = _dense_metrics(values)
                for name in metrics:
                    pieces[name].append(partial[name])
        computed = {
            name: np.concatenate(parts) if parts else np.empty(0, dtype=float)
            for name, parts in pieces.items()
        }
        sample_index = tdata.obs_names
    else:
        if isinstance(tdata, SparseThetaData):
            matrix = tdata.to_scipy(layer)
            _validate_nonnegative(matrix.data)
            computed = _sparse_alpha(matrix, metrics)
            sample_index = tdata.obs_names
        else:
            try:
                frame = tdata.get_matrix(layer)
                values = frame.to_numpy(dtype=float)
            except (KeyError, TypeError, ValueError) as exc:
                raise ValidationError(
                    f"alpha_diversity requires a numeric matrix for layer {layer!r}"
                ) from exc
            _validate_nonnegative(values)
            computed = _dense_metrics(values)
            sample_index = frame.index

    result = pd.DataFrame(computed, index=sample_index)

    if inplace:
        for name in result.columns:
            tdata.obs[f"{key_added}_{name}" if key_added != name else name] = result[name]
        tdata.uns[key_added] = result
        tdata.record(
            "tl.alpha_diversity",
            metric=metrics,
            layer=layer,
            chunk_size=size,
            key_added=key_added,
            notes=f"{len(metrics)} metric(s) over {tdata.n_obs} sample(s)",
        )
    return result


def _normalise_metric_selection(
    value: str | Sequence[str], *, name: str, allowed: tuple[str, ...]
) -> list[str]:
    """Validate and preserve an ordered metric selection for a pipeline."""
    if isinstance(value, str):
        metrics = [value]
    else:
        try:
            metrics = list(value)
        except TypeError as exc:
            raise ValidationError(f"{name} must be a metric name or a sequence of names") from exc
    if not metrics:
        raise ValidationError(f"{name} must contain at least one metric")
    if any(not isinstance(metric, str) or not metric.strip() for metric in metrics):
        raise ValidationError(f"{name} must contain non-empty string metric names")
    if len(set(metrics)) != len(metrics):
        raise ValidationError(f"{name} must not contain duplicate metrics")
    unknown = [metric for metric in metrics if metric not in allowed]
    if unknown:
        raise ValidationError(f"Unknown {name} {unknown}. Available: {list(allowed)}")
    return metrics


def core_metrics(
    tdata: ThetaData,
    *,
    sampling_depth: int | Literal["min"] = "min",
    with_replacement: bool = False,
    alpha_metrics: str | Sequence[str] = ("observed", "shannon", "pielou"),
    beta_metrics: str | Sequence[str] = ("braycurtis", "jaccard"),
    n_components: int = 2,
    seed: int | None = 0,
    layer: str | None = None,
    chunk_size: int | None = None,
    feature_chunk_size: int | None = None,
    key_added: str = K.CORE_METRICS,
    drop_shallow: bool = True,
    copy: bool = True,
) -> ThetaData:
    """Run a reproducible rarefaction, diversity and ordination workflow.

    This is the dependency-light core-metrics pipeline. Counts are first
    subsampled to a common ``sampling_depth`` (the minimum observed depth by
    default), without replacement by default or by multinomial draw when
    ``with_replacement=True``, then all requested alpha metrics and beta distances
    are computed on the rarefied layer. Every beta distance receives a PCoA with
    ``n_components`` axes.

    The returned object contains the rarefied matrix in
    ``layers["rarefied"]``, alpha results under
    ``uns[f"{key_added}_alpha"]``, distance matrices under
    ``obsp[f"{key_added}_{metric}"]``, ordinations under
    ``obsm[f"{key_added}_{metric}_pcoa"]`` and a JSON-friendly manifest at
    ``uns[key_added]``. The manifest records the requested/effective depth,
    dropped samples, metric selections and all generated keys, making the
    composite operation suitable for portable pipelines and notebooks.

    ``sampling_depth`` follows the existing :func:`thetaverse.pp.rarefy`
    contract. Draws are without replacement by default; set
    ``with_replacement=True`` for a multinomial draw. Shallow samples are
    dropped by default. Set ``drop_shallow=False`` to retain them unchanged,
    but note that downstream alpha and beta results then use unequal
    sequencing effort.
    Group significance tests remain explicit follow-up actions such as
    :func:`thetaverse.diversity.alpha_group_significance` and
    :func:`thetaverse.diversity.beta_group_significance`.

    Parameters
    ----------
    tdata
        Source :class:`~thetaverse.core.ThetaData` or sparse counterpart.
    sampling_depth
        Positive integer draw depth, or ``"min"`` for the smallest sample.
    with_replacement
        Use multinomial sampling with replacement instead of a
        hypergeometric draw.
    alpha_metrics
        One or more names from :data:`ALPHA_METRICS`.
    beta_metrics
        One or more names from :data:`BETA_METRICS`.
    n_components
        Number of PCoA axes generated for every beta distance.
    seed
        Random seed passed to rarefaction. ``None`` uses fresh entropy.
    layer
        Count-like source layer. Defaults to ``X``.
    chunk_size
        Optional observation-axis window forwarded to rarefaction and alpha
        diversity. ``None`` keeps their historical whole-table paths.
    feature_chunk_size
        Optional feature-axis window forwarded to beta-diversity accumulation.
        ``None`` keeps the historical whole-table distance path.
    key_added
        Prefix for all generated keys and the manifest key.
    drop_shallow
        Drop samples below an explicit depth (default ``True``).
    copy
        Work on a deep copy by default; set ``False`` for in-place mutation.

    Returns
    -------
    ThetaData
        Rarefied data with diversity, distance and PCoA results attached.

    Raises
    ------
    ValidationError
        If parameters are invalid, the matrix is not count-like, or too few
        retained samples are available for the requested PCoA dimensions.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> counts = ThetaData(pd.DataFrame([[5, 3, 2], [2, 4, 4], [8, 1, 1]],
    ...                                 index=["s1", "s2", "s3"],
    ...                                 columns=["f1", "f2", "f3"]))
    >>> result = core_metrics(counts, beta_metrics="braycurtis")
    >>> result.uns["core_metrics"]["distance_keys"]["braycurtis"]
    'core_metrics_braycurtis'
    """
    if isinstance(sampling_depth, bool) or not (
        sampling_depth == "min" or isinstance(sampling_depth, (int, np.integer))
    ):
        raise ValidationError("sampling_depth must be a positive integer or 'min'")
    if sampling_depth != "min" and int(sampling_depth) <= 0:
        raise ValidationError("sampling_depth must be a positive integer or 'min'")
    requested_depth: int | Literal["min"] = (
        "min" if sampling_depth == "min" else int(sampling_depth)
    )
    if isinstance(n_components, (bool, np.bool_)) or not isinstance(
        n_components, (int, np.integer)
    ):
        raise ValidationError("n_components must be a positive integer")
    n_components = int(n_components)
    if n_components <= 0:
        raise ValidationError("n_components must be a positive integer")
    if not isinstance(drop_shallow, (bool, np.bool_)):
        raise ValidationError("drop_shallow must be a boolean")
    if not isinstance(with_replacement, (bool, np.bool_)):
        raise ValidationError("with_replacement must be a boolean")
    with_replacement = bool(with_replacement)
    if seed is not None and (
        isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
    ):
        raise ValidationError("seed must be an integer or None")
    seed_value = None if seed is None else int(seed)
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    if layer is not None and (not isinstance(layer, str) or not layer.strip()):
        raise ValidationError("layer must be a non-empty string or None")
    observation_size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    feature_size = (
        None if feature_chunk_size is None else ThetaData._validate_chunk_size(feature_chunk_size)
    )

    alpha_selection = _normalise_metric_selection(
        alpha_metrics, name="alpha_metrics", allowed=ALPHA_METRICS
    )
    beta_selection = _normalise_metric_selection(
        beta_metrics, name="beta_metrics", allowed=BETA_METRICS
    )

    # Importing pp here keeps the low-level diversity module independent of
    # the package-level ``ordination`` facade and avoids a circular import.
    from ..ordination._ordination import pcoa
    from ..pp._transform import rarefy

    source_names = tdata.obs_names.copy()
    target = rarefy(
        tdata,
        depth=requested_depth,
        with_replacement=with_replacement,
        layer=layer,
        out_layer=K.LAYER_RAREFIED,
        seed=seed_value,
        drop_shallow=bool(drop_shallow),
        copy=bool(copy),
        chunk_size=observation_size,
    )
    if target.n_obs <= n_components:
        raise ValidationError(
            f"core_metrics with {n_components} PCoA component(s) needs more than "
            f"{n_components} retained samples, got {target.n_obs}"
        )

    # All subsequent operations explicitly consume the rarefied layer. This
    # prevents a caller's pre-existing active X/layer choice from changing the
    # meaning of the composite pipeline.
    alpha_key = f"{key_added}_alpha"
    alpha_diversity(
        target,
        metric=alpha_selection,
        layer=K.LAYER_RAREFIED,
        chunk_size=observation_size,
        key_added=alpha_key,
        inplace=True,
    )
    distance_keys: dict[str, str] = {}
    ordination_keys: dict[str, str] = {}
    ordination_status: dict[str, str] = {}
    for metric in beta_selection:
        distance_key = f"{key_added}_{metric}"
        ordination_key = f"{distance_key}_pcoa"
        beta_diversity(
            target,
            metric=metric,
            layer=K.LAYER_RAREFIED,
            chunk_size=feature_size,
            key_added=distance_key,
            inplace=True,
        )
        pcoa(
            target,
            distance_key=distance_key,
            n_components=n_components,
            key_added=ordination_key,
            inplace=True,
            allow_degenerate=True,
        )
        distance_keys[metric] = distance_key
        ordination_keys[metric] = ordination_key
        distance_values = target.obsp[distance_key].to_numpy(dtype=float)
        if np.allclose(distance_values, 0.0):
            ordination_status[metric] = "degenerate_zero_distance"
        else:
            eigenvalues = target.uns[f"{ordination_key}_eigenvalues"]
            ordination_status[metric] = (
                "rank_deficient_zero_padded"
                if isinstance(eigenvalues, pd.Series)
                and np.isclose(eigenvalues.to_numpy(dtype=float)[-1], 0.0)
                else "ok"
            )

    if isinstance(target, SparseThetaData):
        totals = np.asarray(target.to_scipy(K.LAYER_RAREFIED).sum(axis=1)).ravel()
    else:
        totals = target.get_matrix(K.LAYER_RAREFIED).sum(axis=1).to_numpy(dtype=float)
    sample_depths = {
        str(sample): round(float(total)) if float(total).is_integer() else float(total)
        for sample, total in zip(target.obs_names, totals)
    }
    dropped_samples = [str(sample) for sample in source_names if sample not in target.obs_names]
    effective_depth = int(min(totals)) if sampling_depth == "min" else int(sampling_depth)
    manifest = {
        "requested_sampling_depth": requested_depth,
        "effective_sampling_depth": effective_depth,
        "with_replacement": with_replacement,
        "seed": seed_value,
        "source_layer": layer,
        "chunk_size": observation_size,
        "feature_chunk_size": feature_size,
        "rarefied_layer": K.LAYER_RAREFIED,
        "drop_shallow": bool(drop_shallow),
        "dropped_samples": dropped_samples,
        "alpha_metrics": alpha_selection,
        "beta_metrics": beta_selection,
        "alpha_key": alpha_key,
        "distance_keys": distance_keys,
        "ordination_keys": ordination_keys,
        "ordination_status": ordination_status,
        "n_samples": target.n_obs,
        "n_features": target.n_vars,
        "sample_depths": sample_depths,
    }
    target.uns[key_added] = manifest
    target.record(
        "tl.core_metrics",
        sampling_depth=requested_depth,
        with_replacement=with_replacement,
        effective_sampling_depth=effective_depth,
        alpha_metrics=alpha_selection,
        beta_metrics=beta_selection,
        n_components=n_components,
        seed=seed_value,
        layer=layer,
        chunk_size=observation_size,
        feature_chunk_size=feature_size,
        key_added=key_added,
        drop_shallow=bool(drop_shallow),
        dropped_samples=dropped_samples,
        notes=(
            f"{target.n_obs} sample(s), {len(alpha_selection)} alpha metric(s), "
            f"{len(beta_selection)} beta metric(s)"
        ),
    )
    return target


def _pairwise(values: np.ndarray, metric: str) -> np.ndarray:
    """Compute a square pairwise distance matrix for the given metric."""
    from scipy.spatial.distance import pdist, squareform

    from ..core.config import settings

    if settings.accelerator == "gpu":
        from .._accel._gpu import pairwise_distance

        return pairwise_distance(values, metric=metric)
    if metric == "braycurtis":
        # CuPy (after gpu_init), Cython when built, else the NumPy kernel.
        from .._accel import braycurtis_pairwise

        return braycurtis_pairwise(values)
    if metric == "jaccard":
        # Presence/absence Jaccard: binarise first, since scipy's boolean
        # Jaccard on raw abundances would compare exact values, not presence.
        return squareform(pdist((values > 0).astype(float), metric="jaccard"))
    if metric == "euclidean":
        return squareform(pdist(values, metric="euclidean"))
    if metric == "canberra":
        return squareform(pdist(values, metric="canberra"))
    if metric == "cosine":
        return squareform(pdist(values, metric="cosine"))
    if metric == "aitchison":
        # Aitchison distance is Euclidean distance between CLR vectors.
        positive = values[values > 0]
        offset = float(positive.min() / 2.0) if positive.size else 1e-6
        logged = np.log(values + offset)
        centred = logged - logged.mean(axis=1, keepdims=True)
        return squareform(pdist(centred, metric="euclidean"))
    raise ValidationError(f"Unknown beta-diversity metric {metric!r}")


def _sparse_pairwise(matrix, metric: str) -> np.ndarray:
    """Compute beta distances from CSR rows without densifying features."""
    n_samples = matrix.shape[0]
    distances = np.zeros((n_samples, n_samples), dtype=float)
    if matrix.shape[1] == 0:
        return distances

    # CLR distances remain sparse after removing the shared log(pseudocount)
    # baseline. For each row let u=log1p(x/offset); then
    # ``clr(x) - clr(y)`` has squared norm
    # ``||u_x-u_y||² - (sum(u_x)-sum(u_y))² / n_features``.
    # This is algebraically identical to the dense implementation, while only
    # storing transformed non-zero supports.
    if metric == "aitchison":
        positive = matrix.data[matrix.data > 0]
        offset = float(positive.min() / 2.0) if positive.size else 1e-6
        matrix = matrix.astype(float, copy=True)
        matrix.data = np.log1p(matrix.data / offset)
        matrix.eliminate_zeros()

    row_sums = np.asarray(matrix.sum(axis=1)).ravel()
    row_sq_norms = np.asarray(matrix.multiply(matrix).sum(axis=1)).ravel()
    if metric == "cosine":
        row_norms = np.sqrt(row_sq_norms)
    elif metric == "jaccard":
        binary = matrix.copy()
        binary.data = (binary.data > 0).astype(np.int8, copy=False)
        binary.eliminate_zeros()
        row_counts = binary.getnnz(axis=1)
    for left in range(n_samples):
        row_left = matrix.getrow(left)
        for right in range(left + 1, n_samples):
            row_right = matrix.getrow(right)
            if metric == "braycurtis":
                numerator = float(np.abs(row_left - row_right).sum())
                denominator = float(row_sums[left] + row_sums[right])
                distance = numerator / denominator if denominator else 0.0
            elif metric == "jaccard":
                intersection = int(binary.getrow(left).multiply(binary.getrow(right)).sum())
                union = int(row_counts[left] + row_counts[right] - intersection)
                distance = 0.0 if union == 0 else 1.0 - intersection / union
            elif metric == "euclidean":
                dot = float(row_left.multiply(row_right).sum())
                squared = max(row_sq_norms[left] + row_sq_norms[right] - 2.0 * dot, 0.0)
                distance = float(np.sqrt(squared))
            elif metric == "aitchison":
                dot = float(row_left.multiply(row_right).sum())
                delta = row_sums[left] - row_sums[right]
                squared = (
                    row_sq_norms[left]
                    + row_sq_norms[right]
                    - 2.0 * dot
                    - (delta * delta) / matrix.shape[1]
                )
                distance = float(np.sqrt(max(squared, 0.0)))
            elif metric == "canberra":
                denominator = row_left + row_right
                numerator = abs(row_left - row_right)
                denominator.eliminate_zeros()
                denominator.data = 1.0 / denominator.data
                distance = float(numerator.multiply(denominator).sum())
            elif metric == "cosine":
                dot = float(row_left.multiply(row_right).sum())
                if row_norms[left] == 0 or row_norms[right] == 0:
                    distance = 0.0 if row_norms[left] == row_norms[right] == 0 else np.nan
                else:
                    distance = float(1.0 - dot / (row_norms[left] * row_norms[right]))
            else:  # pragma: no cover - guarded by beta-diversity validation
                raise ValidationError(f"Unknown beta-diversity metric {metric!r}")
            distances[left, right] = distance
            distances[right, left] = distance
    return distances


def _chunked_pairwise(
    tdata: ThetaData,
    *,
    layer: str | None,
    metric: str,
    chunk_size: int,
    feature_mask: np.ndarray,
) -> np.ndarray:
    """Accumulate exact beta distances over bounded feature blocks.

    The final sample-by-sample result is intrinsically quadratic, but no
    second complete samples-by-features table is created. Dense backed blocks
    are converted one window at a time and native sparse blocks stay CSR.
    """
    from scipy.spatial.distance import pdist, squareform

    n_samples = tdata.n_obs
    n_features = int(feature_mask.sum())
    pair_left, pair_right = np.triu_indices(n_samples, k=1)
    n_pairs = pair_left.size
    accumulated = np.zeros(n_pairs, dtype=float)
    row_sums = np.zeros(n_samples, dtype=float)
    row_squares = np.zeros(n_samples, dtype=float)
    row_counts = np.zeros(n_samples, dtype=float)
    nonnegative = metric in {"braycurtis", "jaccard", "aitchison", "canberra"}

    def blocks():
        for block, start, end in tdata.chunked_vars(chunk_size, layer=layer):
            selected = feature_mask[start:end]
            if not selected.any():
                continue
            if isinstance(tdata, SparseThetaData):
                matrix = block.to_scipy()
                if not selected.all():
                    matrix = matrix[:, selected].tocsr()
                values = matrix.data
            else:
                frame = block if selected.all() else block.iloc[:, selected]
                try:
                    matrix = frame.to_numpy(dtype=float, copy=False)
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"beta_diversity requires a numeric matrix for layer {layer!r}"
                    ) from exc
                values = matrix
            if values.size and not np.isfinite(values).all():
                raise ValidationError("Beta diversity requires finite matrix values")
            if nonnegative and values.size and float(values.min()) < 0:
                raise ValidationError(
                    f"The {metric!r} metric requires non-negative abundances, but the matrix "
                    "holds negative values. Use 'euclidean' on CLR-transformed data instead."
                )
            yield matrix

    offset = 1e-6
    if metric == "aitchison":
        minimum = float("inf")
        for block in blocks():
            values = block.data if isinstance(tdata, SparseThetaData) else block
            positive = values[values > 0]
            if positive.size:
                minimum = min(minimum, float(positive.min()))
        if np.isfinite(minimum):
            offset = minimum / 2.0

    for block in blocks():
        if isinstance(tdata, SparseThetaData):
            matrix = block
            if metric == "aitchison":
                matrix = matrix.astype(float, copy=True)
                matrix.data = np.log1p(matrix.data / offset)
                matrix.eliminate_zeros()

            block_sums = np.asarray(matrix.sum(axis=1)).ravel().astype(float, copy=False)
            block_squares = np.asarray(matrix.multiply(matrix).sum(axis=1)).ravel()
            if metric in {"braycurtis", "aitchison"}:
                row_sums += block_sums
            if metric == "cosine":
                row_squares += block_squares
            if metric == "jaccard":
                binary = matrix.copy()
                binary.data = np.ones(binary.data.size, dtype=np.int8)
                binary.eliminate_zeros()
                block_counts = binary.getnnz(axis=1).astype(float, copy=False)
                row_counts += block_counts

            position = 0
            for left in range(n_samples):
                left_row = matrix.getrow(left)
                for right in range(left + 1, n_samples):
                    right_row = matrix.getrow(right)
                    if metric == "braycurtis":
                        contribution = float(np.abs(left_row - right_row).sum())
                    elif metric in {"euclidean", "cosine", "aitchison"}:
                        dot = float(left_row.multiply(right_row).sum())
                        contribution = max(
                            float(block_squares[left] + block_squares[right] - 2.0 * dot),
                            0.0,
                        )
                    elif metric == "jaccard":
                        intersection = float(
                            binary.getrow(left).multiply(binary.getrow(right)).sum()
                        )
                        contribution = float(
                            block_counts[left] + block_counts[right] - 2.0 * intersection
                        )
                    elif metric == "canberra":
                        denominator = left_row + right_row
                        numerator = abs(left_row - right_row)
                        denominator.eliminate_zeros()
                        denominator.data = 1.0 / denominator.data
                        contribution = float(numerator.multiply(denominator).sum())
                    else:  # pragma: no cover - metric is validated by the caller
                        raise ValidationError(f"Unknown beta-diversity metric {metric!r}")
                    accumulated[position] += contribution
                    position += 1
            continue

        values = block
        if metric == "aitchison":
            values = np.log1p(values / offset)
            row_sums += values.sum(axis=1)
            accumulated += pdist(values, metric="sqeuclidean")
        elif metric == "euclidean":
            accumulated += pdist(values, metric="sqeuclidean")
        elif metric == "braycurtis":
            row_sums += values.sum(axis=1)
            accumulated += pdist(values, metric="cityblock")
        elif metric == "jaccard":
            binary = values > 0
            row_counts += binary.sum(axis=1)
            accumulated += pdist(binary, metric="hamming") * binary.shape[1]
        elif metric == "canberra":
            accumulated += pdist(values, metric="canberra")
        elif metric == "cosine":
            row_squares += np.square(values).sum(axis=1)
            accumulated += pdist(values, metric="sqeuclidean")
        else:  # pragma: no cover - metric is validated by the caller
            raise ValidationError(f"Unknown beta-diversity metric {metric!r}")

    if metric == "braycurtis":
        denominator = row_sums[pair_left] + row_sums[pair_right]
        condensed = np.zeros_like(accumulated)
        np.divide(accumulated, denominator, out=condensed, where=denominator > 0)
    elif metric == "jaccard":
        xor = np.rint(accumulated)
        union = (row_counts[pair_left] + row_counts[pair_right] + xor) / 2.0
        condensed = np.zeros_like(accumulated)
        np.divide(xor, union, out=condensed, where=union > 0)
    elif metric == "euclidean":
        condensed = np.sqrt(np.maximum(accumulated, 0.0))
    elif metric == "aitchison":
        delta = row_sums[pair_left] - row_sums[pair_right]
        corrected = accumulated - np.square(delta) / max(n_features, 1)
        condensed = np.sqrt(np.maximum(corrected, 0.0))
    elif metric == "canberra":
        condensed = accumulated
    else:  # cosine
        half_dot = (row_squares[pair_left] + row_squares[pair_right] - accumulated) / 2.0
        denominator = np.sqrt(row_squares[pair_left] * row_squares[pair_right])
        condensed = np.full_like(accumulated, np.nan)
        valid = denominator > 0
        condensed[valid] = np.clip(1.0 - half_dot[valid] / denominator[valid], 0.0, 2.0)
        if isinstance(tdata, SparseThetaData):
            # Preserve the native sparse path's explicit convention that two
            # all-zero samples have zero cosine distance; a one-sided zero
            # remains undefined (NaN), matching ``_sparse_pairwise``.
            both_zero = (row_squares[pair_left] == 0) & (row_squares[pair_right] == 0)
            condensed[both_zero] = 0.0
    return squareform(condensed)


def beta_diversity(
    tdata: ThetaData,
    *,
    metric: str = K.BRAYCURTIS,
    layer: str | None = None,
    use_highly_variable: bool = False,
    feature_key: str = K.HIGHLY_VARIABLE,
    chunk_size: int | None = None,
    key_added: str | None = None,
    inplace: bool = True,
) -> pd.DataFrame:
    """Compute a sample-by-sample distance matrix.

    Parameters
    ----------
    tdata
        Source tdata. Bray-Curtis and Jaccard expect non-negative abundances;
        ``aitchison`` expects counts or relative abundances and applies its own
        CLR internally.
    metric
        See :data:`BETA_METRICS`. After :meth:`thetaverse.settings.gpu_init`,
        dense in-memory tables use CuPy kernels for every metric and copy the
        square matrix back to host NumPy. Sparse assays and ``chunk_size``
        stay on CPU.
    layer
        Matrix to measure. Defaults to ``X``.
    use_highly_variable
        Restrict the distance calculation to features whose
        ``var[feature_key]`` value is true. The default keeps all features.
    feature_key
        Boolean feature annotation used when
        ``use_highly_variable=True``; normally created by
        :func:`thetaverse.pp.highly_variable_features`.
    chunk_size
        Optional maximum number of features processed per block. Dense and
        mmap-backed tables use exact additive distance accumulators over those
        blocks; native CSR tables remain sparse throughout. The final sample
        distance matrix is necessarily dense. ``None`` keeps the historical
        whole-table path.
    key_added
        Key in ``tdata.obsp`` to store the result under. Defaults to the metric
        name.
    inplace
        Store the distance matrix in ``tdata.obsp``.

    Returns
    -------
    pandas.DataFrame
        Square, symmetric, zero-diagonal, indexed and columned by sample.

    Raises
    ------
    ValidationError
        If the metric is unknown, if fewer than two samples are present, or if
        a non-negative metric is applied to signed data, or the requested
        feature annotation is missing or empty.
    """
    if metric not in BETA_METRICS:
        raise ValidationError(
            f"Unknown beta-diversity metric {metric!r}. Available: {list(BETA_METRICS)}"
        )
    if tdata.n_obs < 2:
        raise ValidationError(f"Beta diversity needs at least 2 samples, got {tdata.n_obs}")
    if not isinstance(use_highly_variable, (bool, np.bool_)):
        raise ValidationError("use_highly_variable must be a boolean")
    if not isinstance(feature_key, str) or not feature_key.strip():
        raise ValidationError("feature_key must be a non-empty string")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    feature_mask = np.ones(tdata.n_vars, dtype=bool)
    if use_highly_variable:
        if feature_key not in tdata.var.columns:
            raise ValidationError(
                f"No boolean feature annotation {feature_key!r} in tdata.var. "
                "Run pp.highly_variable_features first or pass use_highly_variable=False."
            )
        annotation = tdata.var[feature_key]
        if not pd.api.types.is_bool_dtype(annotation):
            raise ValidationError(
                f"tdata.var[{feature_key!r}] must be boolean to select beta-diversity features"
            )
        feature_mask = annotation.fillna(False).to_numpy(dtype=bool)
        if not feature_mask.any():
            raise ValidationError(
                f"tdata.var[{feature_key!r}] does not select any feature for beta diversity"
            )
    n_features_used = int(feature_mask.sum())

    if size is not None:
        distances = _chunked_pairwise(
            tdata,
            layer=layer,
            metric=metric,
            chunk_size=size,
            feature_mask=feature_mask,
        )
        sample_index = tdata.obs_names
    elif isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        if use_highly_variable:
            matrix = matrix[:, feature_mask].tocsr()
        if (
            metric in {"braycurtis", "jaccard", "aitchison", "canberra"}
            and matrix.data.size
            and np.nanmin(matrix.data, initial=0.0) < 0
        ):
            raise ValidationError(
                f"The {metric!r} metric requires non-negative abundances, but the matrix holds "
                "negative values. Use 'euclidean' on CLR-transformed data instead."
            )
        distances = _sparse_pairwise(matrix, metric)
        sample_index = tdata.obs_names
    else:
        frame = tdata.get_matrix(layer)
        if use_highly_variable:
            frame = frame.loc[:, tdata.var_names[feature_mask]]
        values = frame.to_numpy(dtype=float)

        if (
            metric in {"braycurtis", "jaccard", "aitchison", "canberra"}
            and np.nanmin(values, initial=0.0) < 0
        ):
            raise ValidationError(
                f"The {metric!r} metric requires non-negative abundances, but the matrix holds "
                "negative values. Use 'euclidean' on CLR-transformed data instead."
            )

        distances = _pairwise(values, metric)
        sample_index = frame.index

    # pdist can leave tiny asymmetries and non-zero diagonals from rounding.
    distances = (distances + distances.T) / 2.0
    np.fill_diagonal(distances, 0.0)
    result = pd.DataFrame(distances, index=sample_index, columns=sample_index)

    key = key_added or metric
    if inplace:
        tdata.obsp[key] = result
        tdata.record(
            "tl.beta_diversity",
            metric=metric,
            layer=layer,
            use_highly_variable=bool(use_highly_variable),
            feature_key=feature_key if use_highly_variable else None,
            n_features_used=n_features_used,
            chunk_size=size,
            key_added=key,
            notes=f"{tdata.n_obs} x {tdata.n_obs} distance matrix",
        )
    return result
