"""Differential-abundance testing — the task home for DA screens and corrections.

Everything a differential-abundance workflow needs in one place: the
CLR/Welch/NB-GLM/ZINB/hurdle screens of :func:`differential_abundance`, the
compositional boundaries (:func:`ancom`, :func:`ancombc`), the
Dirichlet-multinomial diagnostics (:func:`structural_zeros`,
:func:`dirmult_ttest`), paired repeated-measures tests
(:func:`paired_differential_abundance`), and the Benjamini-Hochberg
multiple-testing correction (:func:`benjamini_hochberg`) shared by all of
them. The volcano plot view comes from :mod:`thetaverse.pl`.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._ancom import ANCOM_P_ADJUST, ANCOM_SIG_TESTS
from ._ancom import ancom as _ancom
from ._ancombc import ANCOMBC_P_ADJUST
from ._ancombc import ancombc as _ancombc
from ._differential import DA_METHODS, benjamini_hochberg
from ._differential import differential_abundance as _differential_abundance
from ._dirmult import DIRMULT_P_ADJUST
from ._dirmult import dirmult_ttest as _dirmult_ttest
from ._dirmult import structural_zeros as _structural_zeros
from ._paired import PAIRED_DA_METHODS
from ._paired import paired_differential_abundance as _paired_differential_abundance

differential_abundance = accepts_anndata(_differential_abundance)
ancom = accepts_anndata(_ancom)
ancombc = accepts_anndata(_ancombc)
dirmult_ttest = accepts_anndata(_dirmult_ttest)
structural_zeros = accepts_anndata(_structural_zeros)
paired_differential_abundance = accepts_anndata(_paired_differential_abundance)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — volcano plot view
    "volcano": "pl",
}

__all__ = [
    "ANCOMBC_P_ADJUST",
    "ANCOM_P_ADJUST",
    "ANCOM_SIG_TESTS",
    "DA_METHODS",
    "DIRMULT_P_ADJUST",
    "PAIRED_DA_METHODS",
    "ancom",
    "ancombc",
    "benjamini_hochberg",
    "differential_abundance",
    "dirmult_ttest",
    "paired_differential_abundance",
    "structural_zeros",
    "volcano",
]


def __getattr__(name: str) -> Any:
    """Resolve curated cross-layer names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
