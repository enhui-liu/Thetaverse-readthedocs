"""Ordination: PCoA and PCA.

PCoA (classical multidimensional scaling) is implemented directly on
``numpy``/``scipy`` so it works with only the core dependencies. It is the
right default for microbiome data, because it takes an arbitrary distance
matrix — Bray-Curtis, Jaccard, UniFrac — rather than assuming the Euclidean
geometry that PCA requires.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.rng import resolve_seed
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["pcoa", "pcoa_biplot", "pca", "nmds"]

_logger = get_logger(__name__)

Accelerator = Literal["auto", "cpu", "gpu", "cuml"]


def _pca_backend(accelerator: Accelerator | None, *, sparse: bool, chunked: bool) -> str:
    """Resolve PCA accelerator. GPU/cuML are dense-only; explicit requests fail-close."""
    from ..core.config import settings

    explicit = accelerator not in (None, "auto")
    if accelerator is None or accelerator == "auto":
        requested = settings.accelerator
    else:
        requested = str(accelerator).strip().lower()
    if requested == "cpu":
        return "cpu"
    if requested not in {"gpu", "cuml"}:
        raise ValidationError("accelerator must be 'auto', 'cpu', 'gpu', or 'cuml'")
    if sparse or chunked:
        if explicit:
            raise ValidationError(
                "GPU PCA is dense-only and cannot be combined with chunk_size. "
                "Pass accelerator='cpu' or use a dense in-memory table."
            )
        return "cpu"
    if requested == "cuml":
        from .._accel._gpu import ensure_cuml

        ensure_cuml(purpose="to run cuML PCA")
        return "cuml"
    from .._accel._gpu import ensure_gpu

    ensure_gpu(purpose="to run GPU PCA")
    return "gpu"


def _pca_dense_chunked(
    frame: pd.DataFrame,
    *,
    n_components: int,
    center: bool,
    chunk_size: int,
    column_positions: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute dense PCA in bounded feature blocks.

    The two-pass implementation keeps only an ``n_obs × n_obs`` Gram matrix,
    one feature block and the final feature-by-component loadings.  It is a
    deliberate out-of-core boundary for wide metagenomic tables (including
    mmap-backed ``ThetaData``): the numerical result is the sample-space
    eigendecomposition of the centred matrix, while the ordinary SVD path
    remains the default when ``chunk_size`` is omitted.
    """
    if (
        isinstance(chunk_size, (bool, np.bool_))
        or not isinstance(chunk_size, (int, np.integer))
        or int(chunk_size) <= 0
    ):
        raise ValidationError("chunk_size must be a positive integer")
    size = int(chunk_size)
    n_samples = frame.shape[0]
    positions = (
        np.arange(frame.shape[1], dtype=int)
        if column_positions is None
        else np.asarray(column_positions, dtype=int)
    )
    if positions.ndim != 1 or positions.size == 0:
        raise ValidationError("PCA needs at least one selected feature")
    n_features = int(positions.size)
    if n_samples == 0 or n_features == 0:
        raise ValidationError("PCA needs at least one sample and one feature")

    means = np.zeros(n_features, dtype=float)
    for start in range(0, n_features, size):
        end = min(start + size, n_features)
        try:
            values = frame.iloc[:, positions[start:end]].to_numpy(dtype=float, copy=False)
        except (TypeError, ValueError) as exc:
            raise ValidationError("PCA needs a finite numeric matrix") from exc
        if values.ndim != 2 or not np.isfinite(values).all():
            raise ValidationError("PCA needs a finite numeric matrix")
        if center:
            means[start:end] = values.sum(axis=0, dtype=float) / float(n_samples)

    gram = np.zeros((n_samples, n_samples), dtype=float)
    for start in range(0, n_features, size):
        end = min(start + size, n_features)
        values = frame.iloc[:, positions[start:end]].to_numpy(dtype=float, copy=False)
        if center:
            values = values - means[start:end]
        gram += values @ values.T
    gram = (gram + gram.T) / 2.0

    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1][:n_components]
    kept_values = np.maximum(eigenvalues[order], 0.0)
    u = eigenvectors[:, order]
    singular_values = np.sqrt(kept_values)
    loadings = np.zeros((n_features, n_components), dtype=float)
    scale = max(float(np.sqrt(max(gram.trace(), 0.0))), 1.0)
    valid_components = singular_values > np.finfo(float).eps * scale
    for start in range(0, n_features, size):
        end = min(start + size, n_features)
        values = frame.iloc[:, positions[start:end]].to_numpy(dtype=float, copy=False)
        if center:
            values = values - means[start:end]
        if valid_components.any():
            loadings[start:end, valid_components] = (
                values.T @ u[:, valid_components] / singular_values[valid_components]
            )

    # Eigenvectors have an arbitrary sign.  Orient each component by its
    # first largest-magnitude loading, making repeated chunked runs stable.
    for component in range(n_components):
        pivot = int(np.argmax(np.abs(loadings[:, component])))
        if loadings[pivot, component] < 0.0:
            loadings[:, component] *= -1.0
            u[:, component] *= -1.0
    coordinates = u * singular_values
    total_variance = max(float(np.trace(gram)), 0.0) / max(n_samples - 1, 1)
    return coordinates, singular_values, loadings, total_variance


def pcoa(
    tdata: ThetaData,
    *,
    distance_key: str = K.BRAYCURTIS,
    n_components: int = 2,
    key_added: str = K.PCOA,
    inplace: bool = True,
    allow_degenerate: bool = False,
) -> pd.DataFrame:
    """Principal coordinates analysis of a stored distance matrix.

    Applies Gower's double-centring to the squared distances and takes the
    leading eigenvectors, placing samples in a low-dimensional space where
    Euclidean distance approximates the original dissimilarity.

    Parameters
    ----------
    tdata
        Assay carrying the distance matrix in ``obsp``. Run
        :func:`~thetaverse.diversity.beta_diversity` first.
    distance_key
        Key in ``tdata.obsp`` holding the distances.
    n_components
        Number of axes to return.
        key_added
        Key in ``tdata.obsm`` for the coordinates. The proportion of variance
        each axis explains is stored in ``tdata.uns[f"{key_added}_variance"]``;
        positive eigenvalues are retained in
        ``tdata.uns[f"{key_added}_eigenvalues"]`` for lossless ordination
        interchange.
    inplace
        Store the coordinates and variance explained on the ThetaData.
    allow_degenerate
        Permit a rank-deficient distance matrix by zero-padding the requested
        axes. An all-zero matrix therefore returns zero coordinates and zero
        explained variance. The default remains strict so a standalone PCoA
        call still surfaces an insufficient-rank geometry.

    Returns
    -------
    pandas.DataFrame
        Indexed by sample, with columns ``PCo1 ... PCo{n_components}``.

    Raises
    ------
    KeyError
        If ``distance_key`` is not in ``tdata.obsp``.
    ValidationError
        If the matrix is not square, or fewer samples than components exist.

    Notes
    -----
    Non-Euclidean dissimilarities such as Bray-Curtis can produce negative
    eigenvalues. Those axes carry no real variance and are dropped; when they
    account for a meaningful share of the total, a warning is logged, because
    it means the ordination represents the distances imperfectly.
    """
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    if not isinstance(allow_degenerate, (bool, np.bool_)):
        raise ValidationError("allow_degenerate must be a boolean")
    distances = tdata.obsp[distance_key]
    if distances.shape[0] != distances.shape[1]:
        raise ValidationError(f"Distance matrix is not square: {distances.shape}")

    n_samples = distances.shape[0]
    if n_samples <= n_components:
        raise ValidationError(
            f"PCoA with {n_components} component(s) needs more than {n_components} samples, "
            f"got {n_samples}"
        )

    values = distances.to_numpy(dtype=float)

    # Gower double-centring: B = -0.5 * J * D^2 * J, with J = I - 1/n.
    squared = np.square(values)
    centering = np.eye(n_samples) - np.ones((n_samples, n_samples)) / n_samples
    gram = -0.5 * centering @ squared @ centering
    gram = (gram + gram.T) / 2.0  # enforce symmetry against rounding drift

    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    positive = eigenvalues > 0
    negative_mass = float(np.abs(eigenvalues[eigenvalues < 0]).sum())
    total_mass = float(np.abs(eigenvalues).sum())
    if total_mass > 0 and negative_mass / total_mass > 0.05:
        _logger.warning(
            "pcoa: negative eigenvalues account for %.1f%% of the total. The %r distances "
            "are not fully Euclidean, so the ordination is an approximation.",
            100.0 * negative_mass / total_mass,
            distance_key,
        )

    n_positive = int(positive.sum())
    degenerate = n_positive < n_components and bool(allow_degenerate)
    if n_positive < n_components and not degenerate:
        raise ValidationError(
            f"Only {n_positive} positive eigenvalue(s) are available, cannot return "
            f"{n_components} component(s)"
        )

    if degenerate:
        kept_values = np.zeros(n_components, dtype=float)
        if n_positive:
            kept_values[:n_positive] = eigenvalues[:n_positive]
        coordinates = np.zeros((n_samples, n_components), dtype=float)
        if n_positive:
            coordinates[:, :n_positive] = eigenvectors[:, :n_positive] * np.sqrt(
                kept_values[:n_positive]
            )
    else:
        kept_values = eigenvalues[:n_components]
        coordinates = eigenvectors[:, :n_components] * np.sqrt(kept_values)

    columns = [f"PCo{i + 1}" for i in range(n_components)]
    result = pd.DataFrame(coordinates, index=distances.index, columns=columns)

    positive_total = float(eigenvalues[positive].sum())
    explained = pd.Series(
        kept_values / positive_total if positive_total > 0 else np.zeros(n_components),
        index=columns,
        name="proportion_explained",
    )

    if inplace:
        tdata.obsm[key_added] = result
        tdata.uns[f"{key_added}_variance"] = explained
        tdata.uns[f"{key_added}_eigenvalues"] = pd.Series(
            kept_values, index=columns, name="eigenvalues"
        )
        tdata.record(
            "tl.pcoa",
            distance_key=distance_key,
            n_components=n_components,
            key_added=key_added,
            allow_degenerate=bool(allow_degenerate),
            notes="explained: " + ", ".join(f"{c}={v:.1%}" for c, v in explained.items()),
        )
    return result


def pcoa_biplot(
    tdata: ThetaData,
    *,
    ordination_key: str = K.PCOA,
    layer: str | None = None,
    key_added: str = K.PCOA_BIPLOT,
    inplace: bool = True,
) -> pd.DataFrame:
    """Project relative-frequency features into a stored PCoA space.

    This is the PCoA-biplot projection described by Legendre and Legendre. It
    computes feature scores from the covariance between each feature and
    standardized principal coordinates, then scales each axis by its positive
    eigenvalue. The operation does not recompute the distance matrix or the PCoA.

    Parameters
    ----------
    tdata
        Assay containing a relative-frequency feature table and a PCoA result.
    ordination_key
        Sample coordinates in ``obsm[ordination_key]``. Matching eigenvalues
        must be present in ``uns[f"{ordination_key}_eigenvalues"]``; this keeps
        PCA or arbitrary embeddings from being passed off as PCoA.
    layer
        Relative-frequency layer to project. ``None`` uses ``X``.
    key_added
        Feature-aligned output in ``varm[key_added]``. A JSON-safe audit record
        is stored in ``uns[f"{key_added}_metadata"]``.
    inplace
        Persist the scores, metadata and provenance on ``tdata``.

    Returns
    -------
    pandas.DataFrame
        Feature-by-component biplot scores aligned exactly to ``var_names``.

    Raises
    ------
    KeyError
        If coordinates, eigenvalues or the requested layer are absent.
    ValidationError
        If the matrix is not a closed non-negative relative-frequency table,
        sample/component labels are misaligned, or stored values are invalid.

    Notes
    -----
    The input is intentionally strict and must be a closed, non-negative
    relative-frequency table. Use
    :func:`thetaverse.pp.relative_abundance` first instead of silently normalizing
    counts inside this action. Feature arrows are descriptive projections, not
    differential-abundance or causal effects.
    """
    for value, name in ((ordination_key, "ordination_key"), (key_added, "key_added")):
        if not isinstance(value, str) or not value.strip():
            raise ValidationError(f"{name} must be a non-empty string")
    if not isinstance(inplace, (bool, np.bool_)):
        raise ValidationError("inplace must be a boolean")
    if ordination_key not in tdata.obsm:
        raise KeyError(
            f"No PCoA coordinates in obsm[{ordination_key!r}]. Run ordination.pcoa first."
        )
    eigenvalues_key = f"{ordination_key}_eigenvalues"
    if eigenvalues_key not in tdata.uns:
        raise KeyError(
            f"No PCoA eigenvalues in uns[{eigenvalues_key!r}]. Run ordination.pcoa first; "
            "arbitrary embeddings cannot be used as PCoA biplots."
        )

    coordinates = tdata.obsm[ordination_key]
    if not isinstance(coordinates, pd.DataFrame) or coordinates.shape[1] == 0:
        raise ValidationError(f"obsm[{ordination_key!r}] must be a non-empty DataFrame")
    if not coordinates.index.equals(tdata.obs_names):
        raise ValidationError(
            f"obsm[{ordination_key!r}] sample labels must match tdata.obs_names exactly"
        )
    try:
        coordinate_values = coordinates.to_numpy(dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"obsm[{ordination_key!r}] must be numeric") from exc
    if not np.isfinite(coordinate_values).all():
        raise ValidationError(f"obsm[{ordination_key!r}] must contain finite coordinates")
    n_samples = coordinate_values.shape[0]
    if n_samples < 2:
        raise ValidationError("PCoA biplot projection needs at least two samples")

    stored_eigenvalues = tdata.uns[eigenvalues_key]
    if isinstance(stored_eigenvalues, pd.Series):
        if not stored_eigenvalues.index.equals(coordinates.columns):
            raise ValidationError(
                f"uns[{eigenvalues_key!r}] component labels must match "
                f"obsm[{ordination_key!r}] exactly"
            )
        eigenvalues = pd.to_numeric(stored_eigenvalues, errors="coerce").to_numpy(dtype=float)
    else:
        try:
            eigenvalues = np.asarray(stored_eigenvalues, dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"uns[{eigenvalues_key!r}] must be numeric") from exc
        if eigenvalues.ndim != 1 or len(eigenvalues) != coordinates.shape[1]:
            raise ValidationError(
                f"uns[{eigenvalues_key!r}] must contain one value per PCoA component"
            )
    if not np.isfinite(eigenvalues).all() or (eigenvalues < 0.0).any():
        raise ValidationError(f"uns[{eigenvalues_key!r}] must contain finite non-negative values")

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer).tocsr()
        if matrix.data.size and (not np.isfinite(matrix.data).all() or (matrix.data < 0.0).any()):
            raise ValidationError("PCoA biplot needs finite non-negative relative frequencies")
        row_sums = np.asarray(matrix.sum(axis=1)).ravel()
    else:
        matrix = tdata.get_matrix(layer)
        try:
            matrix_values = matrix.to_numpy(dtype=float, copy=False)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                "PCoA biplot needs finite non-negative relative frequencies"
            ) from exc
        if not np.isfinite(matrix_values).all() or (matrix_values < 0.0).any():
            raise ValidationError("PCoA biplot needs finite non-negative relative frequencies")
        row_sums = matrix_values.sum(axis=1)
    if not np.allclose(row_sums, 1.0, rtol=1e-6, atol=1e-8):
        observed_min = float(np.min(row_sums))
        observed_max = float(np.max(row_sums))
        raise ValidationError(
            "PCoA biplot requires a relative-frequency table with every sample summing "
            f"to one; observed row sums span {observed_min:.6g} to {observed_max:.6g}. "
            "Run pp.relative_abundance first."
        )

    means = coordinate_values.mean(axis=0)
    standard_deviations = coordinate_values.std(axis=0, ddof=1)
    standardized = np.divide(
        coordinate_values - means,
        standard_deviations,
        out=np.zeros_like(coordinate_values),
        where=standard_deviations > 0.0,
    )
    if isinstance(tdata, SparseThetaData):
        projected = np.asarray(matrix.T @ standardized, dtype=float)
    else:
        projected = matrix_values.T @ standardized
    covariance = projected / float(n_samples - 1)
    inverse_sqrt = np.divide(
        1.0,
        np.sqrt(eigenvalues),
        out=np.zeros_like(eigenvalues),
        where=eigenvalues > 0.0,
    )
    scores = np.sqrt(float(n_samples - 1)) * covariance * inverse_sqrt[None, :]
    scores = np.nan_to_num(scores, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    result = pd.DataFrame(scores, index=tdata.var_names, columns=coordinates.columns)

    if inplace:
        metadata_key = f"{key_added}_metadata"
        tdata.varm[key_added] = result
        tdata.uns[metadata_key] = {
            "method": "legendre_pcoa_biplot",
            "ordination_key": ordination_key,
            "eigenvalues_key": eigenvalues_key,
            "layer": layer or "X",
            "n_samples": int(n_samples),
            "n_features": int(tdata.n_vars),
            "relative_frequency_required": True,
            "sample_alignment": "exact",
            "reference": "Legendre and Legendre, Numerical Ecology, equation 9.55",
        }
        tdata.record(
            "tl.pcoa_biplot",
            ordination_key=ordination_key,
            layer=layer,
            key_added=key_added,
            n_components=int(coordinates.shape[1]),
            notes="strict relative-frequency projection; exact sample alignment",
        )
    return result


def pca(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    n_components: int = 2,
    center: bool = True,
    use_highly_variable: bool = False,
    feature_key: str = K.HIGHLY_VARIABLE,
    chunk_size: int | None = None,
    accelerator: Accelerator | None = None,
    key_added: str = K.PCA,
    inplace: bool = True,
) -> pd.DataFrame:
    """Principal component analysis of the feature matrix.

    Computed by singular value decomposition, with no scikit-learn dependency.
    PCA assumes Euclidean geometry, so on compositional data apply it to a
    CLR-transformed matrix — that combination is what "Aitchison PCA" means.
    For ``SparseThetaData``, the usual truncated-SVD path uses sparse
    matrix-vector products; requesting all possible components crosses the
    explicit dense boundary because SciPy requires ``k < min(shape)``.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Matrix to decompose. Defaults to ``X``.
    n_components
        Number of components to return.
    center
        Subtract each feature's mean before decomposing. Leave this on unless
        the data are already centred.
    use_highly_variable
        Restrict the decomposition to features whose ``var[feature_key]``
        value is true. The default keeps the historical all-feature behaviour.
    feature_key
        Boolean feature annotation used when ``use_highly_variable=True``;
        normally created by :func:`thetaverse.pp.highly_variable_features`.
    chunk_size
        Optional positive feature-block size for a bounded-memory dense PCA.
        The two-pass path keeps an ``n_obs × n_obs`` Gram matrix and the final
        loadings instead of materialising the full centred table. ``None``
        retains the ordinary SVD path; sparse assays already use a truncated
        sparse solver and validate this value without densifying.
    accelerator
        ``\"auto\"`` (default) follows ``settings.accelerator`` after
        :meth:`thetaverse.settings.gpu_init`. ``\"gpu\"`` fail-closes without
        CuPy and rejects sparse or ``chunk_size`` runs. ``\"cuml\"`` is an
        explicit RAPIDS PCA path (float32; not identical to SVD). ``\"cpu\"``
        keeps the NumPy/SciPy path. Auto never swaps in cuML.
    key_added
        Key in ``tdata.obsm`` for the coordinates. Loadings go to
        ``tdata.varm[f"{key_added}_loadings"]`` and the legacy tidy copy
        ``tdata.uns[f"{key_added}_loadings"]``; explained-variance proportions
        go to ``tdata.uns[f"{key_added}_variance"]``. When
        ``use_highly_variable=True``, excluded features have missing loadings
        in the aligned ``varm`` table and remain absent from the legacy subset
        table.
    inplace
        Store the results on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        Indexed by sample, with columns ``PC1 ... PC{n_components}``.

    Raises
    ------
    ValidationError
        If ``n_components`` exceeds what the data supports, or the requested
        feature annotation is missing or empty.
    """
    if not isinstance(use_highly_variable, (bool, np.bool_)):
        raise ValidationError("use_highly_variable must be a boolean")
    if not isinstance(feature_key, str) or not feature_key.strip():
        raise ValidationError("feature_key must be a non-empty string")
    if chunk_size is not None:
        if (
            isinstance(chunk_size, (bool, np.bool_))
            or not isinstance(chunk_size, (int, np.integer))
            or int(chunk_size) <= 0
        ):
            raise ValidationError("chunk_size must be a positive integer or None")
        chunk_size = int(chunk_size)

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
                f"tdata.var[{feature_key!r}] must be boolean to select PCA features"
            )
        feature_mask = annotation.fillna(False).to_numpy(dtype=bool)
        if not feature_mask.any():
            raise ValidationError(f"tdata.var[{feature_key!r}] does not select any feature for PCA")
    selected_feature_names = tdata.var_names[feature_mask]
    pca_backend = _pca_backend(
        accelerator,
        sparse=isinstance(tdata, SparseThetaData),
        chunked=chunk_size is not None,
    )

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        if use_highly_variable:
            matrix = matrix[:, feature_mask].tocsr()
        n_samples, n_features = matrix.shape
        limit = min(matrix.shape)
        if n_components > limit:
            raise ValidationError(
                f"Cannot compute {n_components} component(s) from a {n_samples} x "
                f"{n_features} matrix; the maximum is {limit}"
            )

        means = (
            np.asarray(matrix.mean(axis=0)).ravel() if center else np.zeros(n_features, dtype=float)
        )
        if n_components == limit:
            # scipy.sparse.linalg.svds requires k < min(shape). Preserve the
            # existing boundary behaviour for this uncommon full-rank request.
            values = matrix.toarray()
            centred = values - means
            u, singular_values, vt = np.linalg.svd(centred, full_matrices=False)
            u = u[:, :n_components]
            singular_values = singular_values[:n_components]
            vt = vt[:n_components]
        elif matrix.nnz == 0:
            u = np.zeros((n_samples, n_components), dtype=float)
            singular_values = np.zeros(n_components, dtype=float)
            vt = np.zeros((n_components, n_features), dtype=float)
        else:
            from scipy.sparse.linalg import LinearOperator, svds

            if center:

                def matvec(vector: np.ndarray) -> np.ndarray:
                    return np.asarray(matrix @ vector).ravel() - np.sum(means * vector)

                def rmatvec(vector: np.ndarray) -> np.ndarray:
                    return np.asarray(matrix.T @ vector).ravel() - means * np.sum(vector)

                def matmat(vectors: np.ndarray) -> np.ndarray:
                    return (
                        np.asarray(matrix @ vectors)
                        - np.ones((n_samples, 1)) @ (means @ vectors)[None, :]
                    )

                def rmatmat(vectors: np.ndarray) -> np.ndarray:
                    return np.asarray(matrix.T @ vectors) - means[:, None] @ np.sum(
                        vectors, axis=0, keepdims=True
                    )

                operator = LinearOperator(
                    shape=matrix.shape,
                    matvec=matvec,
                    rmatvec=rmatvec,
                    matmat=matmat,
                    rmatmat=rmatmat,
                    dtype=np.dtype(float),
                )
            else:
                operator = matrix
            u, singular_values, vt = svds(
                operator,
                k=n_components,
                which="LM",
                random_state=0,
            )
            order = np.argsort(singular_values)[::-1]
            u = u[:, order]
            singular_values = singular_values[order]
            vt = vt[order]

        # ARPACK signs are arbitrary; orient loadings deterministically so a
        # sparse/dense comparison remains reproducible across runs.
        for component in range(n_components):
            pivot = int(np.argmax(np.abs(vt[component])))
            if vt[component, pivot] < 0:
                u[:, component] *= -1.0
                vt[component] *= -1.0
        coordinates = u * singular_values
        sample_index = tdata.obs_names
        feature_index = selected_feature_names
        shape = matrix.shape
        # The truncated solver only returns the requested singular values, but
        # explained variance ratios must still use the total variance of the
        # centred matrix (as sklearn PCA does). Compute that scalar from sparse
        # moments without materialising the feature table.
        sum_squares = float(matrix.multiply(matrix).sum())
        if center:
            sum_squares -= float(n_samples * np.square(means).sum())
        total_variance = max(sum_squares, 0.0) / max(n_samples - 1, 1)
    else:
        frame = tdata.get_matrix(layer)
        if use_highly_variable and chunk_size is None:
            frame = frame.loc[:, selected_feature_names]
        n_features_for_pca = int(feature_mask.sum()) if use_highly_variable else frame.shape[1]
        limit = min(frame.shape[0], n_features_for_pca)
        if n_components > limit:
            raise ValidationError(
                f"Cannot compute {n_components} component(s) from a {frame.shape[0]} x "
                f"{n_features_for_pca} matrix; the maximum is {limit}"
            )

        shape = frame.shape
        if chunk_size is not None:
            coordinates, singular_values, loadings_array, total_variance = _pca_dense_chunked(
                frame,
                n_components=n_components,
                center=center,
                chunk_size=chunk_size,
                column_positions=np.flatnonzero(feature_mask) if use_highly_variable else None,
            )
            means = np.zeros(frame.shape[1], dtype=float)
            u = np.divide(
                coordinates,
                singular_values,
                out=np.zeros_like(coordinates),
                where=singular_values[None, :] > 0,
            )
            vt = loadings_array.T
        else:
            values = frame.to_numpy(dtype=float)
            means = values.mean(axis=0) if center else np.zeros(values.shape[1])
            if pca_backend == "gpu":
                from .._accel._gpu import dense_pca as gpu_dense_pca

                coordinates, singular_values, vt, total_variance = gpu_dense_pca(
                    values,
                    n_components=n_components,
                    center=center,
                )
                u = np.divide(
                    coordinates,
                    singular_values,
                    out=np.zeros_like(coordinates),
                    where=singular_values[None, :] > 0,
                )
            elif pca_backend == "cuml":
                from .._accel._gpu import dense_pca_cuml

                coordinates, singular_values, vt, total_variance = dense_pca_cuml(
                    values,
                    n_components=n_components,
                    center=center,
                )
                u = np.divide(
                    coordinates,
                    singular_values,
                    out=np.zeros_like(coordinates),
                    where=singular_values[None, :] > 0,
                )
            else:
                centred = values - means
                u, all_singular_values, vt = np.linalg.svd(centred, full_matrices=False)
                coordinates = u[:, :n_components] * all_singular_values[:n_components]
                u = u[:, :n_components]
                singular_values = all_singular_values[:n_components]
                vt = vt[:n_components]
                total_variance = float(np.square(all_singular_values).sum()) / max(shape[0] - 1, 1)
        sample_index = frame.index
        feature_index = selected_feature_names

    columns = [f"PC{i + 1}" for i in range(n_components)]
    result = pd.DataFrame(coordinates, index=sample_index, columns=columns)

    variances = np.square(singular_values) / max(shape[0] - 1, 1)
    total = total_variance
    explained = pd.Series(
        variances / total if total > 0 else np.zeros(n_components),
        index=columns,
        name="proportion_explained",
    )
    loadings = pd.DataFrame(vt.T, index=feature_index, columns=columns)

    if inplace:
        tdata.obsm[key_added] = result
        tdata.uns[f"{key_added}_variance"] = explained
        tdata.uns[f"{key_added}_loadings"] = loadings
        # Keep the feature-level result in the aligned ``varm`` slot as well as
        # the historical ``uns`` table. Reindexing is intentional for
        # highly-variable PCA: rows that were not decomposed are represented
        # explicitly as missing rather than silently relabelled.
        tdata.varm[f"{key_added}_loadings"] = loadings.reindex(tdata.var_names)
        tdata.record(
            "tl.pca",
            layer=layer,
            n_components=n_components,
            center=center,
            chunk_size=chunk_size,
            accelerator=pca_backend,
            use_highly_variable=bool(use_highly_variable),
            feature_key=feature_key if use_highly_variable else None,
            n_features_used=len(feature_index),
            key_added=key_added,
            notes="explained: " + ", ".join(f"{c}={v:.1%}" for c, v in explained.items()),
        )
    return result


def nmds(
    tdata: ThetaData,
    *,
    distance_key: str = K.BRAYCURTIS,
    n_components: int = 2,
    metric: bool = False,
    seed: int | None = None,
    key_added: str = K.NMDS,
    max_iter: int = 300,
    inplace: bool = True,
) -> pd.DataFrame:
    """Non-metric (or metric) multidimensional scaling of a distance matrix.

    Requires ``scikit-learn`` (``thetaverse[ml]``). Non-metric MDS (default)
    preserves rank order of distances.

    Parameters
    ----------
    distance_key
        Key in ``tdata.obsp``.
    n_components
        Embedding dimension.
    metric
        Pass ``True`` for classic metric MDS.
    seed
        RNG seed; ``None`` uses :attr:`settings.random_state`.
    key_added
        ``obsm`` key (default ``"nmds"``). Stress goes to
        ``uns[f"{key_added}_stress"]``.
    """
    manifold = require("sklearn.manifold", purpose="to run NMDS")
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    distances = tdata.obsp[distance_key]
    if distances.shape[0] < n_components + 1:
        raise ValidationError(
            f"NMDS needs more samples than components; got {distances.shape[0]} samples "
            f"and n_components={n_components}"
        )

    resolved = resolve_seed(seed)
    # sklearn 1.x uses dissimilarity=; 1.10+ moves to metric_mds / metric=
    kwargs: dict = {
        "n_components": n_components,
        "random_state": resolved,
        "max_iter": max_iter,
        "normalized_stress": "auto",
    }
    try:
        embedding = manifold.MDS(
            metric_mds=metric,
            metric="precomputed",
            init="random",
            **kwargs,
        )
    except TypeError:
        embedding = manifold.MDS(
            metric=metric,
            dissimilarity="precomputed",
            **kwargs,
        )
    coords = embedding.fit_transform(distances.to_numpy(dtype=float))
    columns = [f"NMDS{i + 1}" for i in range(n_components)]
    result = pd.DataFrame(coords, index=distances.index, columns=columns)
    stress = float(getattr(embedding, "stress_", np.nan))

    if inplace:
        tdata.obsm[key_added] = result
        tdata.uns[f"{key_added}_stress"] = stress
        tdata.record(
            "tl.nmds",
            distance_key=distance_key,
            n_components=n_components,
            metric=metric,
            seed=resolved,
            key_added=key_added,
            notes=f"stress={stress:.4f}",
        )
    return result
