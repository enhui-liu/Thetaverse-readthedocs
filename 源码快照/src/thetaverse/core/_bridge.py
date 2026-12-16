"""Dual-accept helpers: ``ThetaData`` and AnnData share one compute path.

Public ``pp`` / ``tl`` / ``pl.downstream`` functions stay implemented on
:class:`~thetaverse.core.ThetaData`. The :func:`accepts_anndata` decorator
coerces an AnnData input, runs the function, and syncs mutations back (or
returns a fresh AnnData when the function produced a new ThetaData). This is the
code-level expression of the container bridge: same call site, either container.
"""

from __future__ import annotations

from collections.abc import Callable
from functools import wraps
from typing import Any, cast

from .exceptions import ValidationError
from .thetadata import SparseThetaData, ThetaData

__all__ = [
    "ThetaDataLike",
    "is_anndata",
    "coerce_tdata",
    "sync_anndata",
    "accepts_anndata",
]

#: Runtime/documentation alias. AnnData is optional; we avoid importing it here.
ThetaDataLike = ThetaData | Any


def is_anndata(obj: Any) -> bool:
    """Return whether ``obj`` looks like an AnnData instance."""
    if obj is None or isinstance(obj, ThetaData):
        return False
    module = getattr(type(obj), "__module__", "") or ""
    name = type(obj).__name__
    if name == "AnnData" and module.startswith("anndata"):
        return True
    # Duck-typed fallback used in tests with lightweight stubs.
    return (
        hasattr(obj, "X")
        and hasattr(obj, "obs")
        and hasattr(obj, "var")
        and hasattr(obj, "obs_names")
        and hasattr(obj, "var_names")
        and hasattr(obj, "uns")
        and not isinstance(obj, ThetaData)
        and module.startswith("anndata")
    )


def coerce_tdata(obj: Any) -> ThetaData:
    """Return ``obj`` as a native ThetaVerse single-assay container.

    In-memory sparse AnnData matrices become :class:`SparseThetaData` so the
    dual-accept ``pp``/``tl`` path does not allocate a dense pandas table before
    the requested operation begins. Dense AnnData retains the historical
    :class:`ThetaData` conversion. Backed AnnData remains an explicit
    :func:`thetaverse.io.open_h5ad` boundary.
    """
    if isinstance(obj, ThetaData):
        return obj
    if is_anndata(obj):
        from scipy import sparse as scipy_sparse

        from ..io._anndata import from_anndata

        return from_anndata(obj, sparse=scipy_sparse.issparse(obj.X))
    raise ValidationError(f"Expected a ThetaData or AnnData, got {type(obj).__name__}")


def sync_anndata(adata: Any, tdata: ThetaData) -> Any:
    """Write ``tdata`` onto ``adata`` in place. See :func:`thetaverse.io.sync_anndata`."""
    from ..io._anndata import sync_anndata as _sync

    return _sync(adata, tdata)


def accepts_anndata[F: Callable[..., Any]](func: F) -> F:
    """Decorator: accept AnnData as the first positional argument.

    * If the first argument is a :class:`ThetaData`, behaviour is unchanged.
    * If it is AnnData, it is coerced to a ThetaData, ``func`` runs, then:

      - when ``func`` returns that same tdata object, mutations are synced back
        and the original AnnData is returned;
      - when ``func`` returns a *new* ThetaData (typical ``copy=True`` path),
        a fresh AnnData is returned with the native sparse variant preserved;
      - when ``func`` returns something else (e.g. a DataFrame), side effects on
        the coerced tdata are synced back and the non-ThetaData result is returned.
    """

    @wraps(func)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        if not args:
            return func(*args, **kwargs)
        head, *rest = args
        if not is_anndata(head):
            return func(*args, **kwargs)

        from ..io._anndata import to_anndata

        tdata = coerce_tdata(head)
        result = func(tdata, *rest, **kwargs)

        if isinstance(result, ThetaData):
            if result is tdata:
                sync_anndata(head, tdata)
                return head
            return to_anndata(result, sparse=isinstance(result, SparseThetaData))

        # DataFrame / Series / None / dict: preserve return value, sync side effects.
        sync_anndata(head, tdata)
        return result

    return cast(F, wrapper)
