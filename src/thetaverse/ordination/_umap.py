"""UMAP embedding from an explicit metagenomic sample-distance matrix.

The optional backend deliberately consumes a matrix already stored in
``obsp``. This preserves the analyst's chosen Bray--Curtis, Aitchison,
UniFrac or other validated geometry instead of silently recomputing distances
from the feature table.
"""

from __future__ import annotations

import warnings
from typing import Literal

import numpy as np
import pandas as pd
from scipy import sparse

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import is_available, require
from ..core.rng import resolve_seed
from ..core.thetadata import SparseThetaData, ThetaData
from ._neighbors import _distance_values

__all__ = ["umap"]

UmapInit = Literal["spectral", "random"]
Accelerator = Literal["auto", "cpu", "gpu"]


def _aligned_graph(tdata: ThetaData, graph: sparse.csr_matrix):
    """Return the fuzzy graph in the container's aligned representation."""
    if isinstance(tdata, SparseThetaData):
        return graph
    return pd.DataFrame(graph.toarray(), index=tdata.obs_names, columns=tdata.obs_names)


def _umap_backend(accelerator: Accelerator | None) -> str:
    """Resolve UMAP accelerator. Explicit ``gpu`` requires cuML and fail-closes."""
    from ..core.config import settings

    if accelerator not in (None, "auto"):
        requested = str(accelerator).strip().lower()
        if requested == "cpu":
            return "cpu"
        if requested != "gpu":
            raise ValidationError("accelerator must be 'auto', 'cpu', or 'gpu'")
        from .._accel._gpu import ensure_cuml

        ensure_cuml(purpose="to run GPU UMAP on a precomputed sample-distance matrix")
        return "gpu"
    if settings.accelerator == "gpu" and is_available("cuml"):
        return "gpu"
    return "cpu"


def umap(
    tdata: ThetaData,
    *,
    distance_key: str = K.BRAYCURTIS,
    n_neighbors: int = 15,
    n_components: int = 2,
    min_dist: float = 0.1,
    spread: float = 1.0,
    seed: int | None = None,
    init: UmapInit = "spectral",
    n_epochs: int | None = None,
    accelerator: Accelerator | None = None,
    key_added: str = K.UMAP,
    inplace: bool = True,
) -> pd.DataFrame:
    """Embed samples with the real ``umap-learn`` precomputed-distance backend.

    Parameters
    ----------
    tdata
        Assay carrying a validated square distance matrix in ``obsp``.
    distance_key
        Existing sample-distance key. Run :func:`diversity.beta_diversity` or
        :func:`thetaverse.phylogeny.unifrac` first; the feature matrix is never used here.
    n_neighbors
        Local neighbourhood size. Values larger than ``n_obs - 1`` are clipped
        explicitly and both requested and effective values are recorded.
    n_components
        Number of embedding dimensions.
    min_dist
        Minimum low-dimensional separation. Must be non-negative and no larger
        than ``spread``.
    spread
        Effective scale of embedded points; must be positive.
    seed
        Random seed; ``None`` follows ``settings.random_state``.
    init
        UMAP initialisation, either ``"spectral"`` or ``"random"``.
    n_epochs
        Optional positive number of optimisation epochs. ``None`` delegates to
        the backend's sample-size-dependent default.
    accelerator
        ``\"auto\"`` (default) uses umap-learn, or cuML when
        ``settings.accelerator == \"gpu\"`` and cuML is installed. ``\"gpu\"``
        requires cuML ``metric=\"precomputed\"`` and fail-closes; ``\"cpu\"``
        always uses umap-learn. ThetaVerse UMAP never recomputes distances
        from the feature table.
    key_added
        Coordinates are written to ``obsm[key_added]``. The fitted fuzzy graph
        is stored in ``obsp[f"{key_added}_connectivities"]`` and parameters in
        ``uns[key_added]``.
    inplace
        Store coordinates, graph, parameters and provenance on ``tdata``.

    Returns
    -------
    pandas.DataFrame
        Sample-aligned columns ``UMAP1 ... UMAP{n_components}``.

    Raises
    ------
    KeyError
        If ``distance_key`` is absent.
    MissingDependencyError
        If the optional ``thetaverse[umap]`` extra is unavailable.
    ValidationError
        If the distance matrix or UMAP parameters are invalid, or the backend
        returns non-finite coordinates.

    Notes
    -----
    UMAP is stochastic; setting or inheriting a seed makes a run reproducible
    on the same supported numerical stack. Coordinates are not claimed to be
    numerically identical across backend releases.
    """
    if not isinstance(n_neighbors, (int, np.integer)) or isinstance(n_neighbors, bool):
        raise ValidationError("n_neighbors must be an integer")
    if n_neighbors < 2:
        raise ValidationError("n_neighbors must be at least 2")
    if not isinstance(n_components, (int, np.integer)) or isinstance(n_components, bool):
        raise ValidationError("n_components must be an integer")
    if n_components < 1:
        raise ValidationError("n_components must be at least 1")
    if tdata.n_obs <= n_components + 1 and init == "spectral":
        raise ValidationError(
            "spectral UMAP initialisation needs more than n_components + 1 samples; "
            "use init='random' for a smaller data set"
        )
    if tdata.n_obs < 3:
        raise ValidationError("UMAP needs at least 3 samples")
    if not isinstance(min_dist, (int, float, np.integer, np.floating)) or isinstance(
        min_dist, bool
    ):
        raise ValidationError("min_dist must be a finite non-negative number")
    if not isinstance(spread, (int, float, np.integer, np.floating)) or isinstance(spread, bool):
        raise ValidationError("spread must be a positive finite number")
    min_dist = float(min_dist)
    spread = float(spread)
    if not np.isfinite(min_dist) or min_dist < 0.0:
        raise ValidationError("min_dist must be a finite non-negative number")
    if not np.isfinite(spread) or spread <= 0.0:
        raise ValidationError("spread must be a positive finite number")
    if min_dist > spread:
        raise ValidationError("min_dist must not exceed spread")
    if seed is not None and (not isinstance(seed, (int, np.integer)) or isinstance(seed, bool)):
        raise ValidationError("seed must be an integer or None")
    if init not in {"spectral", "random"}:
        raise ValidationError("init must be 'spectral' or 'random'")
    if n_epochs is not None:
        if not isinstance(n_epochs, (int, np.integer)) or isinstance(n_epochs, bool):
            raise ValidationError("n_epochs must be a positive integer or None")
        if n_epochs < 1:
            raise ValidationError("n_epochs must be a positive integer or None")
        n_epochs = int(n_epochs)
    if not isinstance(inplace, bool):
        raise TypeError("inplace must be a boolean")
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )

    distances = _distance_values(tdata.obsp[distance_key], tdata)
    requested_neighbors = int(n_neighbors)
    effective_neighbors = min(requested_neighbors, tdata.n_obs - 1)
    resolved_seed = resolve_seed(None if seed is None else int(seed))
    umap_backend = _umap_backend(accelerator)
    if umap_backend == "gpu":
        if resolved_seed is None:
            raise ValidationError(
                "The GPU UMAP backend needs an explicit seed: pass seed=... or set "
                "tv.settings.random_state"
            )
        from .._accel._gpu import umap_precomputed

        coordinates, fuzzy_graph = umap_precomputed(
            distances,
            n_neighbors=effective_neighbors,
            n_components=int(n_components),
            min_dist=min_dist,
            spread=spread,
            seed=int(resolved_seed),
            init=init,
            n_epochs=n_epochs,
        )
        backend_name = "cuml"
    else:
        backend = require("umap", purpose="to run UMAP on a sample-distance matrix")
        model = backend.UMAP(
            metric="precomputed",
            n_neighbors=effective_neighbors,
            n_components=int(n_components),
            min_dist=min_dist,
            spread=spread,
            random_state=resolved_seed,
            transform_seed=resolved_seed,
            init=init,
            n_epochs=n_epochs,
            n_jobs=1,
        )
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="using precomputed metric; inverse_transform will be unavailable",
                category=UserWarning,
            )
            coordinates = np.asarray(model.fit_transform(distances), dtype=float)
        fuzzy_graph = sparse.csr_matrix(model.graph_, dtype=float)
        backend_name = "umap-learn"
    if coordinates.shape != (tdata.n_obs, int(n_components)):
        raise ValidationError(
            "UMAP returned an unexpected coordinate shape: "
            f"{coordinates.shape}, expected {(tdata.n_obs, int(n_components))}"
        )
    if not np.isfinite(coordinates).all():
        raise ValidationError("UMAP returned NaN or infinite coordinates")

    columns = [f"UMAP{index + 1}" for index in range(int(n_components))]
    result = pd.DataFrame(coordinates, index=tdata.obs_names, columns=columns)
    fuzzy_graph = sparse.csr_matrix(fuzzy_graph, dtype=float)
    # UMAP's fuzzy-set graph is conceptually undirected; enforce that contract
    # before exposing it to downstream ThetaVerse graph consumers.
    fuzzy_graph = fuzzy_graph.maximum(fuzzy_graph.T).tocsr()
    fuzzy_graph.sum_duplicates()
    fuzzy_graph.eliminate_zeros()
    fuzzy_graph.sort_indices()
    connectivity_key = f"{key_added}_connectivities"

    if inplace:
        tdata.obsm[key_added] = result
        tdata.obsp[connectivity_key] = _aligned_graph(tdata, fuzzy_graph)
        tdata.uns[key_added] = {
            "distance_key": distance_key,
            "connectivities_key": connectivity_key,
            "n_neighbors": effective_neighbors,
            "requested_n_neighbors": requested_neighbors,
            "n_components": int(n_components),
            "min_dist": min_dist,
            "spread": spread,
            "seed": resolved_seed,
            "init": init,
            "n_epochs": n_epochs,
            "backend": backend_name,
            "accelerator": umap_backend,
        }
        tdata.record(
            "tl.umap",
            distance_key=distance_key,
            connectivity_key=connectivity_key,
            n_neighbors=effective_neighbors,
            requested_n_neighbors=requested_neighbors,
            n_components=int(n_components),
            min_dist=min_dist,
            spread=spread,
            seed=resolved_seed,
            init=init,
            n_epochs=n_epochs,
            accelerator=umap_backend,
            key_added=key_added,
        )
    return result
