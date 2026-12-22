"""Helpers for importing optional dependencies at call time.

ThetaVerse keeps ``import thetaverse`` free of matplotlib, plotly, ete3 and
scikit-bio. Modules that need them call :func:`require` inside the function
that uses them, which turns a bare ``ModuleNotFoundError`` into a
:class:`~thetaverse.core.exceptions.MissingDependencyError` naming the extra to
install.
"""

from __future__ import annotations

import importlib
from types import ModuleType

from .exceptions import MissingDependencyError

__all__ = ["require", "is_available", "EXTRA_FOR"]

#: Maps an importable module name to the ``thetaverse[...]`` extra providing it.
EXTRA_FOR: dict[str, str] = {
    "pyarrow": "bundle",
    "matplotlib": "plot",
    "matplotlib.pyplot": "plot",
    "seaborn": "plot",
    "plotly": "interactive",
    "plotly.graph_objects": "interactive",
    "kaleido": "interactive",
    "ete3": "tree",
    "PyQt5": "tree",
    "skbio": "ordination",
    "sklearn": "ml",
    "statsmodels": "longitudinal",
    "statsmodels.formula.api": "longitudinal",
    "anndata": "scverse",
    "mudata": "scverse",
    "zarr": "scverse",
    "dask": "lazy",
    "dask.array": "lazy",
    "xarray": "lazy",
    "biom": "biom",
    "yaml": "qza",
    "skbio.diversity": "ordination",
    "skbio.stats.composition": "composition",
    "skbio.tree": "ordination",
    "networkx": "graph",
    "igraph": "leiden",
    "leidenalg": "leiden",
    "umap": "umap",
    # Python-native bioinformatics wheels (Pyrodigal family and neighbours)
    "pyrodigal": "genes",
    "pyrodigal_gv": "genes",
    "pyaragorn": "genes",
    "diced": "genes",
    "pyhmmer": "hmmer",
    "pyinfernal": "hmmer",
    "pyskani": "ani",
    "pyfastani": "ani",
    "pysylph": "ani",
    "pyorthoani": "ani",
    "pyfamsa": "align",
    "pytrimal": "align",
    "gb_io": "annotate_io",
}


def require(module: str, purpose: str | None = None) -> ModuleType:
    """Import ``module``, raising a helpful error if it is not installed.

    Parameters
    ----------
    module
        Importable module name, e.g. ``"matplotlib.pyplot"``.
    purpose
        Short phrase describing why it is needed, used in the error message,
        e.g. ``"to render ordination plots"``.

    Returns
    -------
    ModuleType
        The imported module.

    Raises
    ------
    MissingDependencyError
        If the module cannot be imported.
    """
    try:
        return importlib.import_module(module)
    except ImportError as exc:  # pragma: no cover - depends on the environment
        top = module.split(".")[0]
        extra = EXTRA_FOR.get(module) or EXTRA_FOR.get(top)
        raise MissingDependencyError(top, extra=extra, purpose=purpose) from exc


def is_available(module: str) -> bool:
    """Return whether ``module`` can be imported, without raising."""
    try:
        importlib.import_module(module)
    except ImportError:
        return False
    return True
