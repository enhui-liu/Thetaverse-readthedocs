"""Data objects for annotated feature tables.

A study is one or more annotated feature tables. Import them from here::

    from thetaverse.data import ThetaData, SparseThetaData, MuThetaData

:class:`ThetaData` is one samples-by-features table.
:class:`SparseThetaData` is its opt-in CSR-backed variant; call ``get_matrix``
to cross the explicit dense compute boundary.
Both containers can be loaded read-only from mmap-compatible native saves via
``thetaverse.io.load_tdata(..., backed=True)``.
:class:`MuThetaData` is several tables over one sample space.
Both are implemented in :mod:`thetaverse.core`; this module is the public
import path for the objects themselves.
"""

from __future__ import annotations

from .core.muthetadata import ARTIFACT_KINDS, Artifact, MuThetaData
from .core.thetadata import AlignedMapping, SparseThetaData, ThetaData

__all__ = [
    "ThetaData",
    "SparseThetaData",
    "MuThetaData",
    "Artifact",
    "AlignedMapping",
    "ARTIFACT_KINDS",
]
