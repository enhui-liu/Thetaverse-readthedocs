"""Optional CuPy / cuML acceleration.

Never imported by ``import thetaverse``. Opt in with
:meth:`thetaverse.settings.gpu_init`. Missing CUDA packages fail closed with
:class:`~thetaverse.core.exceptions.MissingDependencyError`; they are not
pulled by ``thetaverse[full]`` because CUDA is environment-specific.

Kernels live in :mod:`thetaverse._accel._gpu_metrics` and are written against an
array module so the same code can be checked with NumPy in CPU CI.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from ..core.exceptions import MissingDependencyError, ThetaVerseError, ValidationError
from ..core.lazy import is_available, require
from . import _gpu_metrics as _xp

as_numpy = _xp.as_numpy

__all__ = [
    "as_numpy",
    "available",
    "backend",
    "braycurtis_pairwise",
    "clr_rows",
    "dense_pca",
    "dense_pca_cuml",
    "ensure_cuml",
    "ensure_gpu",
    "info",
    "is_enabled",
    "observed_rows",
    "pairwise_distance",
    "shannon_rows",
    "simpson_rows",
    "umap_precomputed",
]


def available() -> dict[str, bool]:
    """Return which optional GPU packages can be imported."""
    return {
        "cupy": is_available("cupy"),
        "cuml": is_available("cuml"),
        "rmm": is_available("rmm"),
    }


def backend() -> str:
    """Return ``\"cupy\"`` when GPU mode is on, else ``\"cpu\"``."""
    from ..core.config import settings

    return "cupy" if settings.accelerator == "gpu" else "cpu"


def is_enabled() -> bool:
    """Whether :meth:`thetaverse.settings.gpu_init` is currently active."""
    return backend() == "cupy"


def info() -> dict[str, Any]:
    """Inspect GPU availability and the active accelerator."""
    from ..core.config import settings

    packages = available()
    payload: dict[str, Any] = {
        "accelerator": settings.accelerator,
        "device": settings.gpu_device if settings.accelerator == "gpu" else None,
        **packages,
    }
    if packages["cupy"]:
        cupy = require("cupy")
        try:
            payload["cupy_version"] = str(cupy.__version__)
            payload["device_count"] = int(cupy.cuda.runtime.getDeviceCount())
        except Exception:  # pragma: no cover - driver-dependent
            payload["cupy_version"] = str(getattr(cupy, "__version__", "unknown"))
            payload["device_count"] = 0
    return payload


def ensure_gpu(*, purpose: str = "to run GPU kernels") -> Any:
    """Import CuPy or fail closed. Does not change :attr:`settings.accelerator`."""
    return require("cupy", purpose=purpose)


def ensure_cuml(*, purpose: str = "to run cuML estimators") -> Any:
    """Import cuML or fail closed. Not pulled by ``thetaverse[full]``."""
    return require("cuml", purpose=purpose)


def _resolve_xp(xp: Any | None) -> Any:
    return xp if xp is not None else ensure_gpu()


def shannon_rows(matrix, *, base: float | None = None, xp: Any | None = None):
    return _xp.shannon_rows(matrix, base=base, xp=_resolve_xp(xp))


def simpson_rows(matrix, *, inverse: bool = False, xp: Any | None = None):
    return _xp.simpson_rows(matrix, inverse=inverse, xp=_resolve_xp(xp))


def observed_rows(matrix, *, detection: float = 0.0, xp: Any | None = None):
    return _xp.observed_rows(matrix, detection=detection, xp=_resolve_xp(xp))


def clr_rows(matrix, *, pseudocount: float, xp: Any | None = None):
    return _xp.clr_rows(matrix, pseudocount=pseudocount, xp=_resolve_xp(xp))


def braycurtis_pairwise(matrix, *, xp: Any | None = None):
    return _xp.braycurtis_pairwise(matrix, xp=_resolve_xp(xp))


def pairwise_distance(matrix, *, metric: str, xp: Any | None = None):
    try:
        return _xp.pairwise_distance(matrix, metric=metric, xp=_resolve_xp(xp))
    except ValueError as exc:
        raise ValidationError(str(exc)) from exc


def dense_pca(values, *, n_components: int, center: bool = True, xp: Any | None = None):
    return _xp.dense_pca(
        np.asarray(values, dtype=np.float64),
        n_components=n_components,
        center=center,
        xp=_resolve_xp(xp),
    )


def dense_pca_cuml(
    values,
    *,
    n_components: int,
    center: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """cuML PCA for dense tables. Float32; not a drop-in SVD replacement."""
    if not center:
        raise ValidationError(
            "cuML PCA always centres features; pass center=True or accelerator='cpu'"
        )
    ensure_cuml(purpose="to run cuML PCA")
    try:
        from cuml.decomposition import PCA
    except ImportError:  # pragma: no cover - import path varies by RAPIDS build
        from cuml import PCA

    matrix = np.asarray(values, dtype=np.float32, order="C")
    model = PCA(n_components=int(n_components), copy=True)
    coordinates = as_numpy(model.fit_transform(matrix))
    vt = as_numpy(model.components_)
    n_samples = int(matrix.shape[0])
    singular_attr = getattr(model, "singular_values_", None)
    if singular_attr is not None:
        singular = as_numpy(singular_attr)
    else:
        explained = as_numpy(model.explained_variance_)
        singular = np.sqrt(np.maximum(explained * max(n_samples - 1, 1), 0.0))
    explained_attr = getattr(model, "explained_variance_", None)
    ratio_attr = getattr(model, "explained_variance_ratio_", None)
    if explained_attr is not None and ratio_attr is not None:
        explained = as_numpy(explained_attr)
        ratios = as_numpy(ratio_attr)
        ratio_sum = float(ratios.sum()) if ratios.size else 0.0
        if ratio_sum > 0:
            total_variance = float(explained.sum() / ratio_sum)
        else:
            total_variance = float(np.square(singular).sum()) / max(n_samples - 1, 1)
    else:
        total_variance = float(np.square(singular).sum()) / max(n_samples - 1, 1)
    host_coords = np.asarray(coordinates, dtype=np.float64)
    host_vt = np.asarray(vt, dtype=np.float64)
    host_s = np.asarray(singular, dtype=np.float64)
    for component in range(host_vt.shape[0]):
        pivot = int(np.argmax(np.abs(host_vt[component])))
        if host_vt[component, pivot] < 0.0:
            host_coords[:, component] *= -1.0
            host_vt[component] *= -1.0
    return host_coords, host_s, host_vt, float(total_variance)


def umap_precomputed(
    distances,
    *,
    n_neighbors: int,
    n_components: int,
    min_dist: float,
    spread: float,
    seed: int,
    init: str,
    n_epochs: int | None,
) -> tuple[np.ndarray, Any]:
    """cuML UMAP on a square precomputed sample-distance matrix."""
    from scipy import sparse

    ensure_cuml(purpose="to run GPU UMAP on a precomputed sample-distance matrix")
    try:
        from cuml.manifold import UMAP
    except ImportError:  # pragma: no cover - import path varies by RAPIDS build
        from cuml import UMAP

    matrix = np.asarray(distances, dtype=np.float32, order="C")
    kwargs: dict[str, Any] = {
        "n_neighbors": int(n_neighbors),
        "n_components": int(n_components),
        "min_dist": float(min_dist),
        "spread": float(spread),
        "random_state": int(seed),
        "init": init,
        "metric": "precomputed",
    }
    if n_epochs is not None:
        kwargs["n_epochs"] = int(n_epochs)
    try:
        model = UMAP(**kwargs)
    except TypeError as exc:
        raise ValidationError(
            "cuML UMAP in this environment does not accept metric='precomputed'. "
            "ThetaVerse UMAP always embeds a stored sample-distance matrix; "
            "pass accelerator='cpu' to use umap-learn."
        ) from exc
    coordinates = as_numpy(model.fit_transform(matrix))
    graph = getattr(model, "graph_", None)
    if graph is None:
        raise ValidationError("cuML UMAP did not return a fuzzy connectivity graph")
    getter = getattr(graph, "get", None)
    if callable(getter):
        graph = getter()
    return np.asarray(coordinates, dtype=np.float64), sparse.csr_matrix(graph, dtype=float)


def activate(
    *,
    devices: int = 0,
    managed_memory: bool = False,
    pool_allocator: bool = False,
) -> dict[str, Any]:
    """Probe CuPy (and optional RMM) then leave GPU mode to :class:`Settings`."""
    cupy = ensure_gpu(
        purpose=(
            "to run optional GPU kernels; install CuPy (and optionally cuML/RMM) "
            "from the RAPIDS or CuPy CUDA channels for your driver, then retry"
        )
    )
    device = int(devices)
    try:
        cupy.cuda.Device(device).use()
        probe = cupy.zeros(1, dtype=cupy.float64)
        float(as_numpy(probe)[0])
    except Exception as exc:
        raise ThetaVerseError(
            f"CuPy is installed but CUDA device {device} is not usable: {exc}"
        ) from exc
    if managed_memory or pool_allocator:
        try:
            import rmm
            from rmm.allocators.cupy import rmm_cupy_allocator
        except ImportError as exc:
            raise MissingDependencyError(
                "rmm",
                extra=None,
                purpose="for RAPIDS unified memory / pool allocation",
            ) from exc
        rmm.reinitialize(
            managed_memory=bool(managed_memory),
            pool_allocator=bool(pool_allocator),
            devices=device,
        )
        cupy.cuda.set_allocator(rmm_cupy_allocator)
    return {"device": device, "cupy_version": str(cupy.__version__)}
