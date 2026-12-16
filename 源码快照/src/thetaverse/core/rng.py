"""Process-wide RNG helpers tied to :attr:`thetaverse.settings.random_state`."""

from __future__ import annotations

import numpy as np

__all__ = ["resolve_seed", "default_rng"]


def resolve_seed(seed: int | None = None) -> int | None:
    """Return ``seed`` if given, otherwise :attr:`settings.random_state`.

    Analysis functions should default ``seed=None`` and call this so a single
    ``tv.settings.random_state = 42`` controls PERMANOVA, ANOSIM, ML, rarefaction
    and NMDS without threading the argument everywhere.
    """
    if seed is not None:
        return int(seed)
    from .config import settings

    value = settings.random_state
    return None if value is None else int(value)


def default_rng(seed: int | None = None) -> np.random.Generator:
    """Return a :class:`numpy.random.Generator` using :func:`resolve_seed`."""
    return np.random.default_rng(resolve_seed(seed))
