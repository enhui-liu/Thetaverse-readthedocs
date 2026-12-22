"""Optional Cython acceleration for numerical hot paths.

Compilation pattern: compile tight C loops when a C compiler and Cython are
available at install time; otherwise fall back to pure NumPy / Python so the
package always imports.

Public API
----------
``backend()``
    ``"cython"`` or ``"python"``.
``is_accelerated()``
    Whether the compiled extension loaded.
``shannon_rows``, ``simpson_rows``, ``observed_rows``, ``chao1_rows``
    Per-sample alpha kernels (samples × features, float64 C-contiguous).
``clr_rows``
    Centred log-ratio transform with a fixed pseudocount.
``multiplicative_replacement_rows``
    Zero replacement + re-closure (Martin-Fernández).
``braycurtis_pairwise``
    Square Bray–Curtis distance matrix.

After :meth:`thetaverse.settings.gpu_init`, Shannon / Simpson / observed /
CLR / Bray–Curtis dispatch to optional CuPy kernels and return host NumPy
arrays. Cython vs Python remains the CPU choice reported by :func:`backend`.

Callers in :mod:`thetaverse.diversity` / :mod:`thetaverse.ordination` /
:mod:`thetaverse.pp` use these helpers when
present; results are required to match the pure-Python reference within
floating-point tolerance.
"""

from __future__ import annotations

from typing import Any

__all__ = [
    "backend",
    "is_accelerated",
    "shannon_rows",
    "simpson_rows",
    "observed_rows",
    "chao1_rows",
    "clr_rows",
    "multiplicative_replacement_rows",
    "braycurtis_pairwise",
]

_BACKEND: str = "python"
_impl: Any = None


def _load_impl() -> Any:
    global _BACKEND, _impl
    if _impl is not None:
        return _impl
    try:
        from . import _metrics as compiled  # type: ignore[attr-defined]

        _impl = compiled
        _BACKEND = "cython"
    except Exception:  # pragma: no cover - compile/import environment dependent
        from . import _metrics_py as pure

        _impl = pure
        _BACKEND = "python"
    return _impl


def backend() -> str:
    """Return ``\"cython\"`` if the extension loaded, else ``\"python\"``."""
    _load_impl()
    return _BACKEND


def is_accelerated() -> bool:
    """Whether compiled Cython kernels are active."""
    return backend() == "cython"


def _gpu_active() -> bool:
    """Whether the process opted into CuPy kernels via ``settings.gpu_init``."""
    try:
        from ..core.config import settings

        return settings.accelerator == "gpu"
    except Exception:  # pragma: no cover - settings always importable
        return False


def shannon_rows(matrix, *, base: float | None = None):
    if _gpu_active():
        from ._gpu import shannon_rows as gpu_shannon_rows

        return gpu_shannon_rows(matrix, base=base)
    return _load_impl().shannon_rows(matrix, base=base)


def simpson_rows(matrix, *, inverse: bool = False):
    if _gpu_active():
        from ._gpu import simpson_rows as gpu_simpson_rows

        return gpu_simpson_rows(matrix, inverse=inverse)
    return _load_impl().simpson_rows(matrix, inverse=inverse)


def observed_rows(matrix, *, detection: float = 0.0):
    if _gpu_active():
        from ._gpu import observed_rows as gpu_observed_rows

        return gpu_observed_rows(matrix, detection=detection)
    return _load_impl().observed_rows(matrix, detection=detection)


def chao1_rows(matrix):
    return _load_impl().chao1_rows(matrix)


def clr_rows(matrix, *, pseudocount: float):
    if _gpu_active():
        from ._gpu import clr_rows as gpu_clr_rows

        return gpu_clr_rows(matrix, pseudocount=pseudocount)
    return _load_impl().clr_rows(matrix, pseudocount=pseudocount)


def multiplicative_replacement_rows(matrix, *, delta: float | None = None):
    return _load_impl().multiplicative_replacement_rows(matrix, delta=delta)


def braycurtis_pairwise(matrix):
    if _gpu_active():
        from ._gpu import braycurtis_pairwise as gpu_braycurtis_pairwise

        return gpu_braycurtis_pairwise(matrix)
    return _load_impl().braycurtis_pairwise(matrix)
