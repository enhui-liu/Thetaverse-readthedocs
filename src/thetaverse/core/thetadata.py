"""The :class:`ThetaData` sample-by-feature container.

A :class:`ThetaData` holds one feature table (taxa, genes, ARGs, CAZymes, ...)
together with everything derived from it: sample metadata, feature metadata,
alternative representations of the same matrix, ordination coordinates,
distance matrices, unstructured results and a provenance log.

The matrix is oriented **samples as rows, features as columns**, matching how
metagenomic abundance tables are normally tabulated and how ``pandas``
groupby/merge operations on sample metadata want them.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping, MutableMapping
from contextlib import suppress
from typing import Any

import numpy as np
import pandas as pd

from .exceptions import ValidationError
from .ontology import normalize_assay_type
from .provenance import ProvenanceLog, ProvenanceRecord
from .spec import detached_value

__all__ = ["ThetaData", "SparseThetaData", "AlignedMapping"]


def _scipy_sparse() -> Any:
    """Import SciPy sparse lazily for the native sparse data path."""
    from scipy import sparse

    return sparse


class _SparseLocIndexer:
    """Label-based ``.loc`` helper for :class:`_SparseMatrixView`.

    The result is a pandas object because label selection is an explicit
    materialisation boundary for legacy ThetaVerse analysis functions. Direct
    matrix slicing uses :meth:`_SparseMatrixView.slice` and stays sparse.
    """

    __slots__ = ("_parent",)

    def __init__(self, parent: _SparseMatrixView) -> None:
        self._parent = parent

    def __getitem__(self, key: Any) -> Any:
        return self._parent.to_frame().loc[key]

    def __setitem__(self, key: Any, value: Any) -> None:
        self._parent._set_dense_value("loc", key, value)


class _SparseIlocIndexer:
    """Positional read indexer for the labelled sparse matrix view."""

    __slots__ = ("_parent",)

    def __init__(self, parent: _SparseMatrixView) -> None:
        self._parent = parent

    def __getitem__(self, key: Any) -> Any:
        return self._parent.to_frame().iloc[key]

    def __setitem__(self, key: Any, value: Any) -> None:
        self._parent._set_dense_value("iloc", key, value)


class _SparseMatrixView:
    """A labelled CSR matrix with the small pandas surface used by ThetaData.

    This is intentionally private: users interact with it through
    :class:`SparseThetaData`. Methods such as ``to_frame`` and ``.loc`` are
    explicit dense boundaries; ordinary slicing and export can remain CSR.
    """

    __slots__ = ("_matrix", "index", "columns", "_readonly", "_closed")

    def __init__(
        self,
        matrix: Any,
        *,
        index: pd.Index,
        columns: pd.Index,
    ) -> None:
        sparse = _scipy_sparse()
        if not sparse.issparse(matrix):
            matrix = sparse.csr_matrix(np.asarray(matrix, dtype=float), copy=True)
        else:
            # Copy and canonicalise once so caller-owned CSR buffers are not
            # mutated and cache fingerprints do not depend on index ordering.
            matrix = sparse.csr_matrix(matrix, dtype=float, copy=True)
            matrix.sum_duplicates()
            matrix.sort_indices()
        if matrix.ndim != 2:
            raise ValidationError(f"Sparse matrix must be 2-dimensional, got {matrix.ndim}")
        if matrix.shape != (len(index), len(columns)):
            raise ValidationError(
                f"Sparse matrix shape {matrix.shape} does not match "
                f"labels ({len(index)}, {len(columns)})"
            )
        self._matrix = matrix
        self.index = pd.Index(index)
        self.columns = pd.Index(columns)
        self._readonly = False
        self._closed = False

    @property
    def shape(self) -> tuple[int, int]:
        return self._matrix.shape

    def __len__(self) -> int:
        return self._matrix.shape[0]

    @property
    def size(self) -> int:
        return int(self._matrix.shape[0] * self._matrix.shape[1])

    @property
    def empty(self) -> bool:
        return self.size == 0

    @property
    def ndim(self) -> int:
        return 2

    @property
    def dtype(self) -> np.dtype:
        return self._matrix.dtype

    @property
    def nnz(self) -> int:
        return int(self._matrix.nnz)

    @property
    def data(self) -> np.ndarray:
        return self._matrix.data

    @property
    def values(self) -> np.ndarray:
        """Dense NumPy values for compatibility; use ``to_scipy`` to stay sparse."""
        return self.to_numpy()

    @property
    def loc(self) -> _SparseLocIndexer:
        return _SparseLocIndexer(self)

    @property
    def iloc(self) -> _SparseIlocIndexer:
        return _SparseIlocIndexer(self)

    @property
    def T(self) -> pd.DataFrame:
        return self.to_frame().T

    def to_scipy(self, *, copy: bool = False) -> Any:
        """Return the underlying CSR matrix, optionally copied."""
        self._ensure_open()
        return self._matrix.copy() if copy else self._matrix

    def toarray(self) -> np.ndarray:
        self._ensure_open()
        return self._matrix.toarray()

    def to_numpy(self, dtype: Any = float, copy: bool = True, **_: Any) -> np.ndarray:
        self._ensure_open()
        # toarray already allocates independent storage, including when
        # copy=False. A second copy would double peak dense memory use.
        return np.asarray(self._matrix.toarray(), dtype=dtype)

    def to_frame(self) -> pd.DataFrame:
        self._ensure_open()
        return pd.DataFrame(self.toarray(), index=self.index.copy(), columns=self.columns.copy())

    def _ensure_open(self) -> None:
        if self._closed:
            raise ValidationError("Sparse matrix view is closed")

    def _close(self) -> None:
        """Invalidate this view without closing externally held raw CSR arrays."""
        self._closed = True
        self._matrix = None

    def _set_dense_value(self, indexer: str, key: Any, value: Any) -> None:
        """Apply a pandas-style assignment and rebuild CSR once.

        In-place mutation is intentionally an explicit dense boundary (the
        assignment may touch an arbitrary labelled block); ordinary reads and
        slicing remain sparse.
        """
        if self._readonly:
            raise ValidationError("Cannot mutate a read-only backed sparse matrix")
        frame = self.to_frame()
        getattr(frame, indexer).__setitem__(key, value)
        sparse = _scipy_sparse()
        self._matrix = sparse.csr_matrix(frame.to_numpy(dtype=float), copy=True)
        self._matrix.sum_duplicates()
        self._matrix.sort_indices()

    def copy(self, *, deep: bool = True) -> _SparseMatrixView:
        self._ensure_open()
        return _SparseMatrixView(
            self._matrix,
            index=self.index.copy(),
            columns=self.columns.copy(),
        )

    @classmethod
    def _from_csr(
        cls,
        matrix: Any,
        *,
        index: pd.Index,
        columns: pd.Index,
        readonly: bool = False,
    ) -> _SparseMatrixView:
        """Wrap an existing CSR matrix without copying its buffers.

        This private constructor is used by the native backed reader and
        for newly allocated, canonical CSR subsets. The
        regular constructor intentionally copies caller-owned values, whereas
        a backed object must retain the ``numpy.memmap`` arrays supplied by the
        on-disk store.
        """
        sparse = _scipy_sparse()
        if not sparse.issparse(matrix):
            raise ValidationError("_from_csr requires a SciPy sparse matrix")
        matrix = sparse.csr_matrix(matrix, dtype=float, copy=False)
        if matrix.ndim != 2:
            raise ValidationError(f"Sparse matrix must be 2-dimensional, got {matrix.ndim}")
        if matrix.shape != (len(index), len(columns)):
            raise ValidationError(
                f"Sparse matrix shape {matrix.shape} does not match "
                f"labels ({len(index)}, {len(columns)})"
            )
        view = cls.__new__(cls)
        view._matrix = matrix
        view.index = pd.Index(index)
        view.columns = pd.Index(columns)
        view._readonly = bool(readonly)
        view._closed = False
        return view

    def _positions(self, selector: Any, axis_index: pd.Index) -> slice | np.ndarray:
        if selector is Ellipsis:
            return slice(None)
        if isinstance(selector, slice):
            return selector
        if isinstance(selector, (int, np.integer)):
            return np.asarray([int(selector)], dtype=int)
        if isinstance(selector, str):
            selector = [selector]
        values = np.asarray(selector)
        if values.ndim != 1:
            raise ValidationError("Sparse matrix selectors must be one-dimensional")
        if values.dtype == bool:
            if len(values) != len(axis_index):
                raise ValidationError(
                    f"Boolean mask has length {len(values)}, expected {len(axis_index)}"
                )
            return np.flatnonzero(values)
        if np.issubdtype(values.dtype, np.integer):
            return values.astype(int, copy=False)
        labels = [str(value) for value in values.tolist()]
        missing = [label for label in labels if label not in axis_index]
        if missing:
            raise KeyError(f"labels not found: {missing[:5]}")
        return axis_index.get_indexer(labels)

    def slice(self, rows: Any = slice(None), columns: Any = slice(None)) -> _SparseMatrixView:
        """Return a CSR subset while retaining labels and avoiding densification."""
        self._ensure_open()
        row_positions = self._positions(rows, self.index)
        column_positions = self._positions(columns, self.columns)
        # Skip untouched axes so a feature block does not first copy the
        # source CSR. Slice other combinations separately to preserve
        # Cartesian selection, including advanced rows with reversed columns.
        if isinstance(row_positions, slice) and row_positions == slice(None):
            matrix = self._matrix[:, column_positions]
        elif isinstance(column_positions, slice) and column_positions == slice(None):
            matrix = self._matrix[row_positions, :]
        else:
            matrix = self._matrix[row_positions][:, column_positions]
        matrix.sum_duplicates()
        matrix.sort_indices()
        return _SparseMatrixView._from_csr(
            matrix,
            index=self.index[row_positions],
            columns=self.columns[column_positions],
        )

    def sum(self, axis: int | None = None, **_: Any) -> Any:
        values = (
            np.asarray(self._matrix.sum(axis=axis)).ravel()
            if axis is not None
            else self._matrix.sum()
        )
        if axis == 0:
            return pd.Series(values, index=self.columns)
        if axis == 1:
            return pd.Series(values, index=self.index)
        return float(values)

    def mean(self, axis: int | None = None, **_: Any) -> Any:
        if axis is None:
            return float(self._matrix.mean())
        values = np.asarray(self._matrix.mean(axis=axis)).ravel()
        return pd.Series(values, index=self.columns if axis == 0 else self.index)

    def max(self, axis: int | None = None, **_: Any) -> Any:
        if axis is None:
            return float(self._matrix.max())
        values = np.asarray(self._matrix.max(axis=axis).toarray()).ravel()
        return pd.Series(values, index=self.columns if axis == 0 else self.index)

    def min(self, axis: int | None = None, **_: Any) -> Any:
        if axis is None:
            return float(self._matrix.min())
        values = np.asarray(self._matrix.min(axis=axis).toarray()).ravel()
        return pd.Series(values, index=self.columns if axis == 0 else self.index)

    def gt(self, value: Any) -> pd.DataFrame:
        return self.to_frame().gt(value)

    def __gt__(self, value: Any) -> pd.DataFrame:
        return self.to_frame().__gt__(value)

    def __ge__(self, value: Any) -> pd.DataFrame:
        return self.to_frame().__ge__(value)

    def __lt__(self, value: Any) -> pd.DataFrame:
        return self.to_frame().__lt__(value)

    def __le__(self, value: Any) -> pd.DataFrame:
        return self.to_frame().__le__(value)

    def round(self, decimals: int = 0, *args: Any, **kwargs: Any) -> pd.DataFrame:
        return self.to_frame().round(decimals, *args, **kwargs)

    def to_csv(self, *args: Any, **kwargs: Any) -> Any:
        return self.to_frame().to_csv(*args, **kwargs)

    def __getitem__(self, key: Any) -> Any:
        if isinstance(key, str):
            if key not in self.columns:
                raise KeyError(key)
            position = self.columns.get_loc(key)
            return pd.Series(
                self._matrix[:, position].toarray().ravel(), index=self.index, name=key
            )
        if isinstance(key, (list, pd.Index, np.ndarray)):
            values = list(key)
            if values and all(isinstance(item, str) for item in values):
                missing = [item for item in values if item not in self.columns]
                if missing:
                    raise KeyError(missing[0])
                return self.to_frame().loc[:, values]
        return self._matrix[key]

    def __setitem__(self, key: Any, value: Any) -> None:
        if self._readonly:
            raise ValidationError("Cannot mutate a read-only backed sparse matrix")
        if isinstance(key, str):
            if key not in self.columns:
                raise KeyError(key)
            self._set_dense_value("loc", (slice(None), key), value)
            return
        self._matrix[key] = value

    def __array__(self, dtype: Any = None) -> np.ndarray:
        values = self.toarray()
        return values.astype(dtype, copy=False) if dtype is not None else values

    def __repr__(self) -> str:
        return repr(self._matrix)


class AlignedMapping(MutableMapping[str, Any]):
    """A mapping whose axes are checked against a parent ThetaData.

    Used for ``layers`` (samples x features), ``obsm``/``varm`` (axis x
    anything) and ``obsp`` (samples x samples). ``axes`` says which tdata axes
    each stored frame must align to. Sparse mappings are enabled only by
    :class:`SparseThetaData`; ordinary ``ThetaData`` retains its DataFrame
    contract.
    """

    __slots__ = ("_data", "_parent", "_name", "_axes", "_allow_sparse")

    def __init__(
        self,
        parent: ThetaData,
        name: str,
        axes: tuple[str, ...],
        *,
        allow_sparse: bool = False,
    ):
        self._data: dict[str, Any] = {}
        self._parent = parent
        self._name = name
        self._axes = axes
        self._allow_sparse = bool(allow_sparse)

    def _expected_index(self, axis: str) -> pd.Index:
        return self._parent.obs_names if axis == "obs" else self._parent.var_names

    def _check(self, key: str, value: Any) -> Any:
        if self._allow_sparse and isinstance(value, _SparseMatrixView):
            expected_rows = self._expected_index(self._axes[0])
            expected_columns = self._expected_index(self._axes[1]) if len(self._axes) == 2 else None
            expected_width = (
                len(expected_columns) if expected_columns is not None else value.shape[1]
            )
            if value.shape != (len(expected_rows), expected_width):
                raise ValidationError(
                    f"{self._name}[{key!r}] has shape {value.shape}, expected "
                    f"({len(expected_rows)}, {expected_width})"
                )
            row_positions: Any = slice(None)
            if not value.index.equals(expected_rows):
                if len(value.index) != len(expected_rows) or set(value.index) != set(expected_rows):
                    raise ValidationError(
                        f"{self._name}[{key!r}] row labels do not match the ThetaData's "
                        f"{self._axes[0]}_names"
                    )
                row_positions = expected_rows.get_indexer(value.index)
            column_positions: Any = slice(None)
            if expected_columns is not None and not value.columns.equals(expected_columns):
                if len(value.columns) != len(expected_columns) or set(value.columns) != set(
                    expected_columns
                ):
                    raise ValidationError(
                        f"{self._name}[{key!r}] column labels do not match the ThetaData's "
                        f"{self._axes[1]}_names"
                    )
                column_positions = expected_columns.get_indexer(value.columns)
            if not isinstance(row_positions, slice) or not isinstance(column_positions, slice):
                value = value.slice(row_positions, column_positions)
            return value
        if self._allow_sparse and _scipy_sparse().issparse(value):
            expected_rows = self._expected_index(self._axes[0])
            expected_columns = (
                self._expected_index(self._axes[1])
                if len(self._axes) == 2
                else pd.Index(range(value.shape[1]), name="dimension")
            )
            value = _SparseMatrixView(value, index=expected_rows, columns=expected_columns)
            return value
        if self._allow_sparse and not isinstance(value, pd.DataFrame):
            # Dense arrays supplied to the sparse constructor are still
            # accepted by position, matching the main ``ThetaData`` ndarray
            # path while giving them the correct labels immediately.
            try:
                array = np.asarray(value)
            except Exception as exc:
                raise ValidationError(
                    f"{self._name}[{key!r}] must be a DataFrame or convertible to one, "
                    f"got {type(value).__name__}"
                ) from exc
            if array.ndim != 2:
                raise ValidationError(
                    f"{self._name}[{key!r}] must be 2-dimensional, got {array.ndim}"
                )
            expected_rows = self._expected_index(self._axes[0])
            expected_columns = (
                self._expected_index(self._axes[1])
                if len(self._axes) == 2
                else pd.Index(range(array.shape[1]), name="dimension")
            )
            value = pd.DataFrame(array, index=expected_rows, columns=expected_columns)
        if not isinstance(value, pd.DataFrame):
            try:
                value = pd.DataFrame(value)
            except Exception as exc:
                raise ValidationError(
                    f"{self._name}[{key!r}] must be a DataFrame or convertible to one, "
                    f"got {type(value).__name__}"
                ) from exc

        row_axis = self._axes[0]
        expected_rows = self._expected_index(row_axis)
        if len(value.index) != len(expected_rows) or not value.index.equals(expected_rows):
            if len(value.index) == len(expected_rows):
                # Same length but different labels: reindex is ambiguous, so
                # only accept it when the labels are a permutation.
                if set(value.index) == set(expected_rows):
                    value = value.reindex(expected_rows)
                else:
                    raise ValidationError(
                        f"{self._name}[{key!r}] row labels do not match the ThetaData's "
                        f"{row_axis}_names"
                    )
            else:
                raise ValidationError(
                    f"{self._name}[{key!r}] has {len(value.index)} rows but the ThetaData has "
                    f"{len(expected_rows)} {row_axis}"
                )

        if len(self._axes) == 2:
            col_axis = self._axes[1]
            expected_cols = self._expected_index(col_axis)
            if len(value.columns) != len(expected_cols) or not value.columns.equals(expected_cols):
                if len(value.columns) == len(expected_cols) and set(value.columns) == set(
                    expected_cols
                ):
                    value = value.reindex(columns=expected_cols)
                else:
                    raise ValidationError(
                        f"{self._name}[{key!r}] has {len(value.columns)} columns but the ThetaData "
                        f"has {len(expected_cols)} {col_axis}"
                    )
        return value

    def __setitem__(self, key: str, value: Any) -> None:
        self._data[str(key)] = self._check(str(key), value)

    def __getitem__(self, key: str) -> Any:
        return self._data[key]

    def __delitem__(self, key: str) -> None:
        del self._data[key]

    def __iter__(self) -> Iterator[str]:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __repr__(self) -> str:
        keys = ", ".join(repr(k) for k in self._data)
        return f"{self._name}({keys})" if keys else f"{self._name}(empty)"


class ThetaData:
    """A sample-by-feature matrix with aligned annotations and provenance.

    Parameters
    ----------
    X
        Abundance matrix, samples as rows and features as columns. A
        ``DataFrame`` supplies both index and columns; a 2-D array requires
        ``obs_names``/``var_names`` or falls back to positional labels.
    obs
        Sample metadata, indexed by sample name. Reindexed onto the matrix
        rows; samples absent from ``obs`` get all-missing rows.
    var
        Feature metadata, indexed by feature name. Reindexed onto the matrix
        columns.
    layers
        Alternative representations of the same matrix (e.g. ``"counts"``,
        ``"relative"``, ``"clr"``), each samples x features.
    obsm
        Per-sample multidimensional annotations, e.g. PCoA coordinates.
    varm
        Per-feature multidimensional annotations, e.g. PCA loadings or
        feature embeddings. The first axis is aligned to ``var_names``.
    obsp
        Sample-by-sample matrices, e.g. Bray-Curtis distances.
    uns
        Unstructured results keyed by name, e.g. a differential-abundance table.
    assay_type
        What the features are: ``"taxonomy"``, ``"gene"``, ``"pathway"``,
        ``"arg"``, ``"vf"``, ``"cazyme"``, or any custom label.
    name
        Human-readable label for the ThetaData.
    provenance
        Existing provenance log to continue, or ``None`` to start a new one.

    Attributes
    ----------
    X : pandas.DataFrame
        The active matrix.
    layers, obsm, varm, obsp : AlignedMapping
        Axis-checked mappings; assigning a misaligned frame raises
        :class:`~thetaverse.core.exceptions.ValidationError`.
    uns : dict
        Free-form results store.
    provenance : ProvenanceLog
    is_backed : bool
        Whether the active matrix is read-only and mmap-backed.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> X = pd.DataFrame([[1, 0], [3, 4]], index=["s1", "s2"], columns=["f1", "f2"])
    >>> tdata = ThetaData(X, assay_type="taxonomy")
    >>> tdata.shape
    (2, 2)
    >>> tdata.n_obs, tdata.n_vars
    (2, 2)
    """

    __slots__ = (
        "_X",
        "_obs",
        "_var",
        "layers",
        "obsm",
        "varm",
        "obsp",
        "uns",
        "provenance",
        "assay_type",
        "name",
        "_backing_handles",
        "_backed",
        "_closed",
    )

    def __init__(
        self,
        X: pd.DataFrame | np.ndarray,
        obs: pd.DataFrame | None = None,
        var: pd.DataFrame | None = None,
        *,
        obs_names: Iterable[str] | None = None,
        var_names: Iterable[str] | None = None,
        layers: Mapping[str, pd.DataFrame] | None = None,
        obsm: Mapping[str, pd.DataFrame] | None = None,
        varm: Mapping[str, pd.DataFrame] | None = None,
        obsp: Mapping[str, pd.DataFrame] | None = None,
        uns: Mapping[str, Any] | None = None,
        assay_type: str = "feature",
        name: str | None = None,
        provenance: ProvenanceLog | None = None,
        entity_type: str | None = None,
        measurement_type: str | None = None,
        unit: str | None = None,
        schema_version: str | None = None,
    ):
        frame = self._coerce_matrix(X, obs_names, var_names)
        self._X = frame
        self._backing_handles: tuple[Any, ...] = ()
        self._backed = False
        self._closed = False
        self._obs = self._coerce_annotation(obs, frame.index, "obs")
        self._var = self._coerce_annotation(var, frame.columns, "var")

        # Canonicalise known aliases (taxa→taxonomy); unknown types warn + keep.
        self.assay_type = normalize_assay_type(assay_type)
        self.name = name
        self.uns: dict[str, Any] = dict(uns or {})
        from .spec import set_measurement

        set_measurement(
            self,
            entity_type=entity_type,
            measurement_type=measurement_type,
            unit=unit,
            schema_version=schema_version,
        )
        self.provenance = provenance.copy() if provenance is not None else ProvenanceLog()

        self.layers = AlignedMapping(self, "layers", ("obs", "var"))
        self.obsm = AlignedMapping(self, "obsm", ("obs",))
        self.varm = AlignedMapping(self, "varm", ("var",))
        self.obsp = AlignedMapping(self, "obsp", ("obs", "obs"))
        for key, value in (layers or {}).items():
            self.layers[key] = value
        for key, value in (obsm or {}).items():
            self.obsm[key] = value
        for key, value in (varm or {}).items():
            self.varm[key] = value
        for key, value in (obsp or {}).items():
            self.obsp[key] = value

    # -- construction helpers -------------------------------------------------

    @property
    def entity_type(self) -> str | None:
        """Declared observation entity; legacy undeclared axes remain unknown."""
        return self.uns.get("thetaspec_measurement", {}).get("entity_type")

    @property
    def measurement_type(self) -> str | None:
        return self.uns.get("thetaspec_measurement", {}).get("measurement_type")

    @property
    def unit(self) -> str | None:
        return self.uns.get("thetaspec_measurement", {}).get("unit")

    @property
    def schema_version(self) -> str | None:
        return self.uns.get("thetaspec_measurement", {}).get("schema_version")

    @staticmethod
    def _coerce_matrix(
        X: pd.DataFrame | np.ndarray,
        obs_names: Iterable[str] | None,
        var_names: Iterable[str] | None,
    ) -> pd.DataFrame:
        requested_obs = list(obs_names) if obs_names is not None else None
        requested_var = list(var_names) if var_names is not None else None
        if isinstance(X, pd.DataFrame):
            frame = X.copy()
        else:
            array = np.asarray(X)
            if array.ndim != 2:
                raise ValidationError(f"X must be 2-dimensional, got {array.ndim} dimension(s)")
            if requested_obs is not None and len(requested_obs) != array.shape[0]:
                raise ValidationError(
                    f"obs_names has length {len(requested_obs)}, expected {array.shape[0]}"
                )
            if requested_var is not None and len(requested_var) != array.shape[1]:
                raise ValidationError(
                    f"var_names has length {len(requested_var)}, expected {array.shape[1]}"
                )
            frame = pd.DataFrame(
                array,
                index=requested_obs
                if requested_obs is not None
                else [f"sample{i}" for i in range(array.shape[0])],
                columns=requested_var
                if requested_var is not None
                else [f"feature{i}" for i in range(array.shape[1])],
            )

        if requested_obs is not None:
            if len(requested_obs) != frame.shape[0]:
                raise ValidationError(
                    f"obs_names has length {len(requested_obs)}, expected {frame.shape[0]}"
                )
            frame.index = pd.Index(requested_obs)
        if requested_var is not None:
            if len(requested_var) != frame.shape[1]:
                raise ValidationError(
                    f"var_names has length {len(requested_var)}, expected {frame.shape[1]}"
                )
            frame.columns = pd.Index(requested_var)

        frame.index = frame.index.astype(str)
        frame.columns = frame.columns.astype(str)
        frame.index.name = frame.index.name or "sample"
        frame.columns.name = frame.columns.name or "feature"

        if frame.index.has_duplicates:
            dups = frame.index[frame.index.duplicated()].unique().tolist()
            raise ValidationError(f"Duplicate sample names in X: {dups[:5]}")
        if frame.columns.has_duplicates:
            dups = frame.columns[frame.columns.duplicated()].unique().tolist()
            raise ValidationError(f"Duplicate feature names in X: {dups[:5]}")
        return frame

    @staticmethod
    def _coerce_annotation(
        annotation: pd.DataFrame | None, index: pd.Index, axis: str
    ) -> pd.DataFrame:
        if annotation is None:
            return pd.DataFrame(index=index.copy())
        if not isinstance(annotation, pd.DataFrame):
            raise ValidationError(f"{axis} must be a DataFrame, got {type(annotation).__name__}")
        frame = annotation.copy()
        frame.index = frame.index.astype(str)
        if frame.index.has_duplicates:
            raise ValidationError(f"Duplicate labels in {axis} index")
        return frame.reindex(index)

    # -- basic properties -----------------------------------------------------

    @property
    def X(self) -> pd.DataFrame:
        """The active samples-by-features matrix."""
        self._ensure_open()
        return self._X

    @X.setter
    def X(self, value: pd.DataFrame | np.ndarray) -> None:
        self._ensure_open()
        if self.is_backed:
            raise ValidationError("Cannot replace X on a read-only backed ThetaData; copy it first")
        if isinstance(value, pd.DataFrame):
            frame = value
        else:
            array = np.asarray(value)
            if array.ndim != 2:
                raise ValidationError(f"X must be 2-dimensional, got {array.ndim} dimension(s)")
            frame = pd.DataFrame(array)
        if frame.shape != self._X.shape:
            raise ValidationError(
                f"Cannot assign X with shape {frame.shape} to a ThetaData of shape {self._X.shape}; "
                "build a new ThetaData instead"
            )
        frame = frame.copy()
        frame.index = self._X.index
        frame.columns = self._X.columns
        self._X = frame

    @property
    def obs(self) -> pd.DataFrame:
        """Sample metadata, indexed by :attr:`obs_names`."""
        self._ensure_open()
        return self._obs

    @obs.setter
    def obs(self, value: pd.DataFrame) -> None:
        self._ensure_open()
        self._obs = self._coerce_annotation(value, self._X.index, "obs")

    @property
    def var(self) -> pd.DataFrame:
        """Feature metadata, indexed by :attr:`var_names`."""
        self._ensure_open()
        return self._var

    @var.setter
    def var(self, value: pd.DataFrame) -> None:
        self._ensure_open()
        self._var = self._coerce_annotation(value, self._X.columns, "var")

    @property
    def obs_names(self) -> pd.Index:
        """Sample names (the matrix row index)."""
        self._ensure_open()
        return self._X.index

    @property
    def var_names(self) -> pd.Index:
        """Feature names (the matrix column index)."""
        self._ensure_open()
        return self._X.columns

    @property
    def n_obs(self) -> int:
        """Number of samples."""
        self._ensure_open()
        return self._X.shape[0]

    @property
    def n_vars(self) -> int:
        """Number of features."""
        self._ensure_open()
        return self._X.shape[1]

    @property
    def shape(self) -> tuple[int, int]:
        """``(n_obs, n_vars)``."""
        self._ensure_open()
        return self._X.shape

    @property
    def is_backed(self) -> bool:
        """Whether this object reads its active matrix from a mmap store."""
        return bool(self._backed and not self._closed)

    def _ensure_open(self) -> None:
        """Reject matrix operations after a backed object's logical close."""
        if self._closed:
            raise ValidationError("ThetaData is closed; reopen the saved object")

    def close(self) -> None:
        """Logically close a backed object without invalidating live views."""
        if self._closed or not self._backed:
            return
        self._closed = True
        self._backed = False

    def __enter__(self) -> ThetaData:
        if self._closed:
            raise ValidationError("Cannot enter a closed ThetaData")
        return self

    def __exit__(self, exc_type: Any, exc_value: Any, traceback: Any) -> None:
        self.close()

    def __del__(self) -> None:
        with suppress(Exception):
            self.close()

    @classmethod
    def _from_backed(
        cls,
        x: pd.DataFrame,
        *,
        obs: pd.DataFrame,
        var: pd.DataFrame,
        layers: Mapping[str, Any] | None = None,
        obsm: Mapping[str, Any] | None = None,
        varm: Mapping[str, Any] | None = None,
        obsp: Mapping[str, Any] | None = None,
        uns: Mapping[str, Any] | None = None,
        assay_type: str = "feature",
        name: str | None = None,
        provenance: ProvenanceLog | None = None,
        backing_handles: Iterable[Any] = (),
    ) -> ThetaData:
        """Build a dense object around mmap-backed labelled DataFrames."""
        if not isinstance(x, pd.DataFrame) or x.ndim != 2:
            raise ValidationError("backed X must be a two-dimensional DataFrame")
        if len(x.index) != len(obs.index) or len(x.columns) != len(var.index):
            raise ValidationError("backed X shape does not match obs/var annotations")
        obj = cls.__new__(cls)
        obj._X = x
        obj._backing_handles = tuple(backing_handles)
        obj._backed = True
        obj._closed = False
        obj._obs = cls._coerce_annotation(obs, x.index, "obs")
        obj._var = cls._coerce_annotation(var, x.columns, "var")
        obj.assay_type = normalize_assay_type(assay_type)
        obj.name = name
        obj.uns = dict(uns or {})
        obj.provenance = provenance.copy() if provenance is not None else ProvenanceLog()
        obj.layers = AlignedMapping(obj, "layers", ("obs", "var"))
        obj.obsm = AlignedMapping(obj, "obsm", ("obs",))
        obj.varm = AlignedMapping(obj, "varm", ("var",))
        obj.obsp = AlignedMapping(obj, "obsp", ("obs", "obs"))
        for key, value in (layers or {}).items():
            obj.layers[key] = value
        for key, value in (obsm or {}).items():
            obj.obsm[key] = value
        for key, value in (varm or {}).items():
            obj.varm[key] = value
        for key, value in (obsp or {}).items():
            obj.obsp[key] = value
        return obj

    @staticmethod
    def _validate_chunk_size(chunk_size: int) -> int:
        """Validate a row-chunk size shared by the matrix containers."""
        if isinstance(chunk_size, (bool, np.bool_)) or not isinstance(
            chunk_size, (int, np.integer)
        ):
            raise ValidationError("chunk_size must be a positive integer")
        value = int(chunk_size)
        if value <= 0:
            raise ValidationError("chunk_size must be a positive integer")
        return value

    def chunked_X(
        self,
        chunk_size: int = 10_000,
        *,
        layer: str | None = None,
    ) -> Iterator[tuple[pd.DataFrame, int, int]]:
        """Iterate over row chunks of ``X`` (or one named layer).

        The iterator yields ``(chunk, start, end)`` tuples, matching the
        chunked access pattern used by AnnData while retaining ThetaVerse's
        labelled pandas representation. ``chunk`` is a view-like slice with
        the original sample and feature labels; no full-table copy is made by
        the iterator.
        """
        size = self._validate_chunk_size(chunk_size)
        matrix = self.get_matrix(layer)
        for start in range(0, self.n_obs, size):
            end = min(start + size, self.n_obs)
            yield matrix.iloc[start:end], start, end

    def chunked_vars(
        self,
        chunk_size: int = 10_000,
        *,
        layer: str | None = None,
    ) -> Iterator[tuple[pd.DataFrame, int, int]]:
        """Iterate over feature/column chunks of ``X`` or one named layer.

        The iterator yields ``(chunk, start, end)`` tuples over the feature
        axis.  Dense backed matrices are sliced by columns without an eager
        full-table copy, making this useful for feature-wise summaries and
        transforms that cannot fit every feature in memory at once.  Use
        :meth:`chunked_X` for the corresponding sample-axis iteration.
        """
        size = self._validate_chunk_size(chunk_size)
        matrix = self.get_matrix(layer)
        for start in range(0, self.n_vars, size):
            end = min(start + size, self.n_vars)
            yield matrix.iloc[:, start:end], start, end

    def iter_obs_chunks(self, chunk_size: int = 10_000) -> Iterator[ThetaData]:
        """Iterate over aligned dense sample blocks.

        Each yielded object contains the corresponding ``obs`` rows, active
        matrix, all aligned layers/embeddings/distances and the original
        feature metadata. The block is materialised independently, so memory
        use is bounded by the requested observation window even when the
        source matrix is mmap-backed. Use :meth:`chunked_X` when only a matrix
        view is needed; use :meth:`SparseThetaData.iter_obs_chunks` for CSR
        blocks that must remain sparse.
        """
        self._ensure_open()
        size = self._validate_chunk_size(chunk_size)
        for start in range(0, self.n_obs, size):
            end = min(start + size, self.n_obs)
            yield self.subset(obs=slice(start, end))

    # -- layers ---------------------------------------------------------------

    def get_matrix(self, layer: str | None = None) -> pd.DataFrame:
        """Return :attr:`X`, or ``layers[layer]`` when ``layer`` is given.

        Raises
        ------
        KeyError
            If ``layer`` is not present, with the available layers listed.
        """
        self._ensure_open()
        if layer is None:
            return self._X
        if layer not in self.layers:
            raise KeyError(f"No layer {layer!r}. Available layers: {sorted(self.layers)}")
        return self.layers[layer]

    def set_layer(self, name: str, matrix: pd.DataFrame) -> ThetaData:
        """Store ``matrix`` as a layer and return ``self`` for chaining."""
        self.layers[name] = matrix
        return self

    # -- subsetting -----------------------------------------------------------

    def __getitem__(self, index: Any) -> ThetaData:
        """Subset by ``tdata[samples, features]``.

        Each element may be a label, a list of labels, a boolean mask, a slice,
        or ``slice(None)``.
        """
        if isinstance(index, tuple):
            if len(index) != 2:
                raise ValidationError("Index must be tdata[obs] or tdata[obs, var]")
            obs_idx, var_idx = index
        else:
            obs_idx, var_idx = index, slice(None)
        return self.subset(obs=obs_idx, var=var_idx)

    def _resolve(self, selector: Any, axis_index: pd.Index, axis: str) -> pd.Index:
        if selector is Ellipsis:
            return axis_index
        if isinstance(selector, slice):
            if selector == slice(None):
                return axis_index
            return axis_index[selector]
        if isinstance(selector, str):
            selector = [selector]
        if isinstance(selector, (bool, np.bool_)):
            raise ValidationError(
                f"Scalar boolean selector is not valid for {axis}; pass a boolean mask"
            )
        if isinstance(selector, (int, np.integer)):
            return axis_index.take([int(selector)])
        arr = np.asarray(selector)
        if arr.ndim != 1:
            raise ValidationError(
                f"Selector for {axis} must be one-dimensional, got {arr.ndim} dimensions"
            )
        if arr.dtype == bool:
            if arr.shape[0] != len(axis_index):
                raise ValidationError(
                    f"Boolean mask for {axis} has length {arr.shape[0]}, expected {len(axis_index)}"
                )
            return axis_index[arr]
        if np.issubdtype(arr.dtype, np.integer):
            return axis_index[arr]
        labels = [str(x) for x in arr.tolist()]
        missing = [label for label in labels if label not in axis_index]
        if missing:
            raise KeyError(f"{axis} labels not found: {missing[:5]}")
        return pd.Index(labels, name=axis_index.name)

    def subset(self, obs: Any = slice(None), var: Any = slice(None)) -> ThetaData:
        """Return a new ThetaData restricted to the selected samples and features.

        Every aligned field is carried across: layers, ``obsm``, ``varm``, ``obsp`` (both
        axes), ``obs``, ``var``, ``uns`` (detached) and provenance.
        """
        self._ensure_open()
        obs_labels = self._resolve(obs, self.obs_names, "obs")
        var_labels = self._resolve(var, self.var_names, "var")

        subset = ThetaData(
            self._X.loc[obs_labels, var_labels],
            obs=self._obs.loc[obs_labels],
            var=self._var.loc[var_labels],
            assay_type=self.assay_type,
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
        )
        for key, frame in self.layers.items():
            subset.layers[key] = frame.loc[obs_labels, var_labels]
        for key, frame in self.obsm.items():
            subset.obsm[key] = frame.loc[obs_labels]
        for key, frame in self.varm.items():
            subset.varm[key] = frame.loc[var_labels]
        for key, frame in self.obsp.items():
            subset.obsp[key] = frame.loc[obs_labels, obs_labels]
        subset.provenance.record(
            "core.subset",
            n_obs=len(obs_labels),
            n_vars=len(var_labels),
            notes=f"{self.shape} -> {subset.shape}",
        )
        return subset

    def copy(self) -> ThetaData:
        """Return a deep copy of the ThetaData."""
        self._ensure_open()

        duplicate = ThetaData(
            self._X,
            obs=self._obs,
            var=self._var,
            assay_type=self.assay_type,
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
        )
        for key, frame in self.layers.items():
            duplicate.layers[key] = frame.copy()
        for key, frame in self.obsm.items():
            duplicate.obsm[key] = frame.copy()
        for key, frame in self.varm.items():
            duplicate.varm[key] = frame.copy()
        for key, frame in self.obsp.items():
            duplicate.obsp[key] = frame.copy()
        return duplicate

    # -- provenance -----------------------------------------------------------

    def record(self, operation: str, /, **parameters: Any) -> ProvenanceRecord | None:
        """Append a provenance record describing ``operation``.

        Returns ``None`` when :attr:`thetaverse.settings.track_provenance` is
        false (see :meth:`ProvenanceLog.record`).
        """
        return self.provenance.record(operation, **parameters)

    # -- validation -----------------------------------------------------------

    def validate(self, *, allow_negative: bool = False, allow_nan: bool = False) -> ThetaData:
        """Check internal consistency and return ``self``.

        Verifies that every aligned field matches the matrix axes, that the
        matrix is numeric, and optionally that it holds no negative or missing
        values.

        Raises
        ------
        ValidationError
            On the first problem found, with a message naming the field.
        """
        self._ensure_open()
        if not self._obs.index.equals(self.obs_names):
            raise ValidationError("obs index does not match the matrix rows")
        if not self._var.index.equals(self.var_names):
            raise ValidationError("var index does not match the matrix columns")

        for label, frame in [("X", self._X), *self.layers.items()]:
            # pandas extension dtypes (categorical, nullable, string) are not
            # numpy dtypes. is_numeric_dtype handles both dtype families.
            non_numeric = [
                str(col)
                for col, dtype in frame.dtypes.items()
                if not pd.api.types.is_numeric_dtype(dtype)
            ]
            if non_numeric:
                raise ValidationError(
                    f"{label} must be numeric; non-numeric feature column(s): {non_numeric[:5]}"
                )
            values = frame.to_numpy(dtype=float, na_value=np.nan)
            if not allow_nan and np.isnan(values).any():
                count = int(np.isnan(values).sum())
                raise ValidationError(
                    f"{label} contains {count} missing value(s); pass allow_nan=True to permit them"
                )
            if not allow_negative and np.nanmin(values, initial=0.0) < 0:
                raise ValidationError(
                    f"{label} contains negative value(s); pass allow_negative=True to permit them "
                    "(expected for CLR-transformed data)"
                )

        for key, frame in self.obsp.items():
            if frame.shape[0] != frame.shape[1]:
                raise ValidationError(f"obsp[{key!r}] is not square: {frame.shape}")
        return self

    # -- serialisation --------------------------------------------------------

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-friendly nested mapping of the whole tdata.

        Matrices become ``{"index": [...], "columns": [...], "data": [[...]]}``
        so the round trip preserves labels and ordering exactly.
        """

        self._ensure_open()

        # Keep the lightweight public dictionary representation aligned with
        # the native directory serializer. In particular, analysis results in
        # ``uns`` are commonly DataFrames/Series; returning those objects
        # directly would make this method's JSON-friendly contract false.
        from ..io._serialize import _json_safe

        def frame_to_dict(frame: pd.DataFrame) -> dict[str, Any]:
            return {
                "index": [str(i) for i in frame.index],
                "columns": [str(c) for c in frame.columns],
                "index_name": _json_safe(frame.index.name),
                "columns_name": _json_safe(frame.columns.name),
                "data": frame.to_numpy().tolist(),
            }

        return {
            "thetaverse_object": "ThetaData",
            "assay_type": self.assay_type,
            "name": self.name,
            "X": frame_to_dict(self._X),
            "obs": frame_to_dict(self._obs),
            "var": frame_to_dict(self._var),
            "layers": {k: frame_to_dict(v) for k, v in self.layers.items()},
            "obsm": {k: frame_to_dict(v) for k, v in self.obsm.items()},
            "varm": {k: frame_to_dict(v) for k, v in self.varm.items()},
            "obsp": {k: frame_to_dict(v) for k, v in self.obsp.items()},
            "uns": _json_safe(self.uns),
            "provenance": self.provenance.to_list(),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ThetaData:
        """Rebuild a :class:`ThetaData` from :meth:`to_dict` output."""
        tag = data.get("thetaverse_object")
        if tag not in {None, "ThetaData", "SparseThetaData"}:
            raise ValidationError(f"Cannot rebuild ThetaData from thetaverse_object={tag!r}")
        if cls is ThetaData and tag == "SparseThetaData":
            return SparseThetaData.from_dict(data)

        def frame_from_dict(payload: Mapping[str, Any]) -> pd.DataFrame:
            return pd.DataFrame(
                payload["data"],
                index=pd.Index(payload["index"], name=_json_restore(payload.get("index_name"))),
                columns=pd.Index(
                    payload["columns"], name=_json_restore(payload.get("columns_name"))
                ),
            )

        from ..io._serialize import _json_restore

        tdata = cls(
            frame_from_dict(data["X"]),
            obs=frame_from_dict(data["obs"]),
            var=frame_from_dict(data["var"]),
            assay_type=data.get("assay_type", "feature"),
            name=data.get("name"),
            uns=_json_restore(data.get("uns") or {}),
            provenance=ProvenanceLog.from_list(list(data.get("provenance") or [])),
        )
        for key, payload in (data.get("layers") or {}).items():
            tdata.layers[key] = frame_from_dict(payload)
        for key, payload in (data.get("obsm") or {}).items():
            tdata.obsm[key] = frame_from_dict(payload)
        for key, payload in (data.get("varm") or {}).items():
            tdata.varm[key] = frame_from_dict(payload)
        for key, payload in (data.get("obsp") or {}).items():
            tdata.obsp[key] = frame_from_dict(payload)
        return tdata

    # -- display --------------------------------------------------------------

    def __repr__(self) -> str:
        label = f" {self.name!r}" if self.name else ""
        lines = [
            f"ThetaData{label} [{self.assay_type}] "
            f"{self.n_obs} sample(s) x {self.n_vars} feature(s)"
        ]
        for field_name, keys in (
            ("obs", list(self._obs.columns)),
            ("var", list(self._var.columns)),
            ("layers", sorted(self.layers)),
            ("obsm", sorted(self.obsm)),
            ("varm", sorted(self.varm)),
            ("obsp", sorted(self.obsp)),
            ("uns", sorted(self.uns)),
        ):
            if keys:
                shown = ", ".join(str(k) for k in keys[:8])
                more = f", +{len(keys) - 8} more" if len(keys) > 8 else ""
                lines.append(f"    {field_name}: {shown}{more}")
        if self.provenance:
            lines.append(f"    provenance: {len(self.provenance)} step(s)")
        return "\n".join(lines)


class SparseThetaData(ThetaData):
    """A ``ThetaData`` with CSR-backed ``X`` and aligned matrix layers.

    ``SparseThetaData`` is an opt-in storage variant for zero-heavy abundance
    tables. ``X`` and matrix layers retain CSR storage; sparse-aware count-table
    preprocessing, alpha/beta-diversity metrics and transforms whose output
    remains sparse work directly on those values, while legacy pandas-based
    routines use :meth:`get_matrix` as an explicit dense computation boundary.
    Use :meth:`to_scipy` for a zero-copy CSR view or :meth:`to_tdata` when an
    explicit dense conversion is required.

    Parameters
    ----------
    X
        A 2-D SciPy sparse matrix, dense array or DataFrame. Dense inputs are
        converted to CSR once at construction.
    obs, var, obs_names, var_names, layers, obsm, varm, obsp, uns, assay_type, name, provenance
        The same aligned fields as :class:`ThetaData`. ``layers`` and sparse
        ``obsm``/``varm``/``obsp`` values are retained as CSR when supplied
        sparsely.

    Notes
    -----
    This class does not claim that every legacy algorithm is sparse-aware:
    ``get_matrix`` and ``to_tdata`` are explicit materialisation boundaries for
    dense-only routines. The class is nevertheless accepted by ``MuThetaData``,
    preserves sparse storage through slicing/copying, and exports directly
    through the AnnData bridge. Objects loaded with the native
    ``io.load_tdata(..., backed=True)`` path expose ``is_backed`` and are
    read-only until copied; ``close``/context-manager semantics end their
    logical lifetime safely.
    """

    __slots__ = ()

    def __init__(
        self,
        X: Any,
        obs: pd.DataFrame | None = None,
        var: pd.DataFrame | None = None,
        *,
        obs_names: Iterable[str] | None = None,
        var_names: Iterable[str] | None = None,
        layers: Mapping[str, Any] | None = None,
        obsm: Mapping[str, Any] | None = None,
        varm: Mapping[str, Any] | None = None,
        obsp: Mapping[str, Any] | None = None,
        uns: Mapping[str, Any] | None = None,
        assay_type: str = "feature",
        name: str | None = None,
        provenance: ProvenanceLog | None = None,
        entity_type: str | None = None,
        measurement_type: str | None = None,
        unit: str | None = None,
        schema_version: str | None = None,
    ):
        sparse = _scipy_sparse()
        if isinstance(X, _SparseMatrixView):
            matrix = sparse.csr_matrix(X.to_scipy(), dtype=float, copy=False)
            inferred_obs = X.index
            inferred_var = X.columns
        elif isinstance(X, pd.DataFrame):
            matrix = sparse.csr_matrix(X.to_numpy(dtype=float, copy=False))
            inferred_obs = X.index
            inferred_var = X.columns
        else:
            if not sparse.issparse(X):
                array = np.asarray(X)
                if array.ndim != 2:
                    raise ValidationError(f"Sparse matrix must be 2-dimensional, got {array.ndim}")
                matrix = sparse.csr_matrix(array, dtype=float)
            else:
                matrix = sparse.csr_matrix(X, dtype=float, copy=False)
            inferred_obs = pd.Index([f"sample{i}" for i in range(matrix.shape[0])], name="sample")
            inferred_var = pd.Index([f"feature{i}" for i in range(matrix.shape[1])], name="feature")

        def labels(
            requested: Iterable[str] | None,
            inferred: pd.Index,
            axis: str,
        ) -> pd.Index:
            result = pd.Index(list(requested) if requested is not None else inferred)
            result = result.astype(str)
            result.name = result.name or axis
            if result.has_duplicates:
                duplicates = result[result.duplicated()].unique().tolist()
                raise ValidationError(f"Duplicate labels in {axis}_names: {duplicates[:5]}")
            expected = matrix.shape[0] if axis == "sample" else matrix.shape[1]
            if len(result) != expected:
                raise ValidationError(f"{axis}_names has length {len(result)}, expected {expected}")
            return result

        index = labels(obs_names, inferred_obs, "sample")
        columns = labels(var_names, inferred_var, "feature")
        self._X = _SparseMatrixView(matrix, index=index, columns=columns)
        self._backing_handles: tuple[Any, ...] = ()
        self._backed = False
        self._closed = False
        self._obs = self._coerce_annotation(obs, index, "obs")
        self._var = self._coerce_annotation(var, columns, "var")
        self.assay_type = normalize_assay_type(assay_type)
        self.name = name
        self.uns = dict(uns or {})
        from .spec import set_measurement

        set_measurement(
            self,
            entity_type=entity_type,
            measurement_type=measurement_type,
            unit=unit,
            schema_version=schema_version,
        )
        self.provenance = provenance.copy() if provenance is not None else ProvenanceLog()
        self.layers = AlignedMapping(self, "layers", ("obs", "var"), allow_sparse=True)
        self.obsm = AlignedMapping(self, "obsm", ("obs",), allow_sparse=True)
        self.varm = AlignedMapping(self, "varm", ("var",), allow_sparse=True)
        self.obsp = AlignedMapping(self, "obsp", ("obs", "obs"), allow_sparse=True)
        for key, value in (layers or {}).items():
            self.layers[key] = value
        for key, value in (obsm or {}).items():
            self.obsm[key] = value
        for key, value in (varm or {}).items():
            self.varm[key] = value
        for key, value in (obsp or {}).items():
            self.obsp[key] = value

    @property
    def X(self) -> _SparseMatrixView:
        """The labelled CSR matrix view; use ``to_scipy`` for raw CSR."""
        self._ensure_open()
        return self._X

    @X.setter
    def X(self, value: Any) -> None:
        self._ensure_open()
        if self.is_backed:
            raise ValidationError(
                "Cannot replace X on a read-only backed SparseThetaData; copy it first"
            )
        sparse = _scipy_sparse()
        if isinstance(value, _SparseMatrixView):
            matrix = value.to_scipy()
        elif sparse.issparse(value):
            matrix = sparse.csr_matrix(value, dtype=float, copy=False)
        else:
            array = (
                value.to_numpy(dtype=float)
                if isinstance(value, pd.DataFrame)
                else np.asarray(value)
            )
            if array.ndim != 2:
                raise ValidationError(f"X must be 2-dimensional, got {array.ndim} dimension(s)")
            matrix = sparse.csr_matrix(array, dtype=float)
        if matrix.shape != self._X.shape:
            raise ValidationError(
                f"Cannot assign X with shape {matrix.shape} to a SparseThetaData of shape {self.shape}; "
                "build a new object instead"
            )
        self._X = _SparseMatrixView(
            matrix, index=self.obs_names.copy(), columns=self.var_names.copy()
        )

    @property
    def is_sparse(self) -> bool:
        """Whether the active matrix is stored as CSR."""
        return isinstance(self._X, _SparseMatrixView)

    @property
    def is_backed(self) -> bool:
        """Whether this object reads CSR buffers from a native mmap store."""
        return bool(self._backed and not self._closed)

    def _ensure_open(self) -> None:
        """Reject matrix operations after a backed object's logical close."""
        if self._closed:
            raise ValidationError("SparseThetaData is closed; reopen the saved object")

    def close(self) -> None:
        """Close memory maps held by a backed object.

        A regular in-memory ``SparseThetaData`` is a no-op. Backed objects are
        logically closed immediately and reject further matrix operations. The
        underlying maps are deliberately kept alive while CSR views may still
        reference them; Python releases those mappings safely when the object
        and any exported views are collected. Call :meth:`copy` before closing
        when an in-memory result is needed.
        """
        if self._closed or not self._backed:
            return
        for value in (
            self._X,
            *self.layers.values(),
            *self.obsm.values(),
            *self.varm.values(),
            *self.obsp.values(),
        ):
            if isinstance(value, _SparseMatrixView):
                value._close()
        self._closed = True
        self._backed = False

    def __enter__(self) -> SparseThetaData:
        if self._closed:
            raise ValidationError("Cannot enter a closed SparseThetaData")
        return self

    def __exit__(self, exc_type: Any, exc_value: Any, traceback: Any) -> None:
        self.close()

    def __del__(self) -> None:
        # ``__del__`` must never mask interpreter shutdown or an earlier
        # partially-initialised constructor failure.
        with suppress(Exception):
            self.close()

    @classmethod
    def _from_backed(
        cls,
        x: _SparseMatrixView,
        *,
        obs: pd.DataFrame,
        var: pd.DataFrame,
        layers: Mapping[str, Any] | None = None,
        obsm: Mapping[str, Any] | None = None,
        varm: Mapping[str, Any] | None = None,
        obsp: Mapping[str, Any] | None = None,
        uns: Mapping[str, Any] | None = None,
        assay_type: str = "feature",
        name: str | None = None,
        provenance: ProvenanceLog | None = None,
        backing_handles: Iterable[Any] = (),
    ) -> SparseThetaData:
        """Build a sparse object around already-mapped CSR views.

        This is intentionally private and exists solely to avoid the eager
        copy performed by the public constructor when loading a backed store.
        """
        if not isinstance(x, _SparseMatrixView):
            raise ValidationError("backed X must be a labelled sparse matrix view")
        obj = cls.__new__(cls)
        obj._X = x
        obj._backing_handles = tuple(backing_handles)
        obj._backed = True
        obj._closed = False
        obj._obs = cls._coerce_annotation(obs, x.index, "obs")
        obj._var = cls._coerce_annotation(var, x.columns, "var")
        obj.assay_type = normalize_assay_type(assay_type)
        obj.name = name
        obj.uns = dict(uns or {})
        obj.provenance = provenance.copy() if provenance is not None else ProvenanceLog()
        obj.layers = AlignedMapping(obj, "layers", ("obs", "var"), allow_sparse=True)
        obj.obsm = AlignedMapping(obj, "obsm", ("obs",), allow_sparse=True)
        obj.varm = AlignedMapping(obj, "varm", ("var",), allow_sparse=True)
        obj.obsp = AlignedMapping(obj, "obsp", ("obs", "obs"), allow_sparse=True)
        for key, value in (layers or {}).items():
            obj.layers[key] = value
        for key, value in (obsm or {}).items():
            obj.obsm[key] = value
        for key, value in (varm or {}).items():
            obj.varm[key] = value
        for key, value in (obsp or {}).items():
            obj.obsp[key] = value
        return obj

    def to_scipy(self, layer: str | None = None, *, copy: bool = False) -> Any:
        """Return ``X`` or a matrix layer as a SciPy CSR matrix."""
        self._ensure_open()
        matrix = self._X if layer is None else self.layers.get(layer)
        if matrix is None:
            raise KeyError(f"No layer {layer!r}. Available: {sorted(self.layers)}")
        if isinstance(matrix, _SparseMatrixView):
            return matrix.to_scipy(copy=copy)
        if _scipy_sparse().issparse(matrix):
            return _scipy_sparse().csr_matrix(matrix, copy=copy)
        return _scipy_sparse().csr_matrix(matrix.to_numpy(dtype=float, copy=False))

    def chunked_X(
        self,
        chunk_size: int = 10_000,
        *,
        layer: str | None = None,
    ) -> Iterator[tuple[Any, int, int]]:
        """Iterate over CSR row chunks without densifying ``X``.

        Yields
        ------
        tuple
            ``(csr_chunk, start, end)`` for each half-open row interval. The
            chunk itself has no labels; use :attr:`obs_names` and
            ``obs_names[start:end]`` to recover sample labels, or use
            :meth:`iter_obs_chunks` when a fully aligned sparse object is
            preferred.

        Parameters
        ----------
        chunk_size
            Maximum number of samples in each chunk.
        layer
            Optional matrix layer. Dense layers are converted to CSR only for
            the selected observation window at this explicit boundary; the
            native ``X`` and sparse layers stay CSR.
        """
        self._ensure_open()
        size = self._validate_chunk_size(chunk_size)
        if layer is None:
            matrix: Any = self._X
        else:
            if layer not in self.layers:
                raise KeyError(f"No layer {layer!r}. Available: {sorted(self.layers)}")
            matrix = self.layers[layer]
        for start in range(0, self.n_obs, size):
            end = min(start + size, self.n_obs)
            if isinstance(matrix, _SparseMatrixView):
                yield matrix.to_scipy()[start:end], start, end
            elif _scipy_sparse().issparse(matrix):
                yield _scipy_sparse().csr_matrix(matrix[start:end], copy=False), start, end
            else:
                frame = matrix.iloc[start:end]
                yield (
                    _scipy_sparse().csr_matrix(frame.to_numpy(dtype=float, copy=False)),
                    start,
                    end,
                )

    def chunked_vars(
        self,
        chunk_size: int = 10_000,
        *,
        layer: str | None = None,
    ) -> Iterator[tuple[Any, int, int]]:
        """Iterate over feature/column chunks while retaining CSR storage.

        Native sparse ``X`` and sparse layers yield labelled CSR views without
        calling :meth:`get_matrix` (which is the explicit dense computation
        boundary).  Dense layers are converted to CSR only for their selected
        feature block.
        """
        self._ensure_open()
        size = self._validate_chunk_size(chunk_size)
        if layer is None:
            matrix: Any = self._X
        else:
            if layer not in self.layers:
                raise KeyError(f"No layer {layer!r}. Available: {sorted(self.layers)}")
            matrix = self.layers[layer]
        for start in range(0, self.n_vars, size):
            end = min(start + size, self.n_vars)
            if isinstance(matrix, _SparseMatrixView):
                chunk = matrix.slice(slice(None), slice(start, end))
            elif _scipy_sparse().issparse(matrix):
                chunk = _SparseMatrixView._from_csr(
                    _scipy_sparse().csr_matrix(matrix[:, start:end], copy=False),
                    index=self.obs_names,
                    columns=self.var_names[start:end],
                )
            else:
                frame = matrix.iloc[:, start:end]
                chunk = _SparseMatrixView._from_csr(
                    _scipy_sparse().csr_matrix(frame.to_numpy(dtype=float, copy=False)),
                    index=self.obs_names,
                    columns=self.var_names[start:end],
                )
            yield chunk, start, end

    def iter_obs_chunks(self, chunk_size: int = 10_000) -> Iterator[SparseThetaData]:
        """Iterate over aligned sparse sample blocks.

        Each yielded object contains the corresponding ``obs`` rows, ``X``,
        all aligned layers/embeddings/distances and the original feature
        metadata. This is convenient for streaming workflows that need both
        sparse values and sample annotations rather than a bare CSR block.
        """
        self._ensure_open()
        size = self._validate_chunk_size(chunk_size)
        for start in range(0, self.n_obs, size):
            end = min(start + size, self.n_obs)
            yield self.subset(obs=slice(start, end))

    @staticmethod
    def _as_frame(matrix: Any) -> pd.DataFrame:
        return matrix.to_frame() if isinstance(matrix, _SparseMatrixView) else matrix

    def get_matrix(self, layer: str | None = None) -> pd.DataFrame:
        """Return a labelled dense frame for an explicit compute boundary."""
        self._ensure_open()
        if layer is None:
            return self._X.to_frame()
        if layer not in self.layers:
            raise KeyError(f"No layer {layer!r}. Available layers: {sorted(self.layers)}")
        return self._as_frame(self.layers[layer])

    def set_layer(self, name: str, matrix: Any) -> SparseThetaData:
        """Store a layer (CSR values remain sparse) and return ``self``."""
        self.layers[name] = matrix
        return self

    def subset(self, obs: Any = slice(None), var: Any = slice(None)) -> SparseThetaData:
        """Return a sparse subset without densifying ``X`` or matrix layers."""
        self._ensure_open()
        obs_labels = self._resolve(obs, self.obs_names, "obs")
        var_labels = self._resolve(var, self.var_names, "var")
        layers: dict[str, Any] = {}
        for key, frame in self.layers.items():
            layers[key] = (
                frame.slice(obs_labels, var_labels)
                if isinstance(frame, _SparseMatrixView)
                else frame.loc[obs_labels, var_labels]
            )
        obsm: dict[str, Any] = {}
        for key, frame in self.obsm.items():
            obsm[key] = (
                frame.slice(obs_labels)
                if isinstance(frame, _SparseMatrixView)
                else frame.loc[obs_labels]
            )
        varm: dict[str, Any] = {}
        for key, frame in self.varm.items():
            varm[key] = (
                frame.slice(var_labels)
                if isinstance(frame, _SparseMatrixView)
                else frame.loc[var_labels]
            )
        obsp: dict[str, Any] = {}
        for key, frame in self.obsp.items():
            obsp[key] = (
                frame.slice(obs_labels, obs_labels)
                if isinstance(frame, _SparseMatrixView)
                else frame.loc[obs_labels, obs_labels]
            )
        result = SparseThetaData(
            self._X.slice(obs_labels, var_labels),
            obs=self.obs.loc[obs_labels],
            var=self.var.loc[var_labels],
            layers=layers,
            obsm=obsm,
            varm=varm,
            obsp=obsp,
            assay_type=self.assay_type,
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
        )
        result.provenance.record(
            "core.subset",
            n_obs=len(obs_labels),
            n_vars=len(var_labels),
            notes=f"{self.shape} -> {result.shape}",
        )
        return result

    def copy(self) -> SparseThetaData:
        """Return an independent sparse copy."""
        self._ensure_open()

        layers = {key: value.copy() for key, value in self.layers.items()}
        obsm = {key: value.copy() for key, value in self.obsm.items()}
        varm = {key: value.copy() for key, value in self.varm.items()}
        obsp = {key: value.copy() for key, value in self.obsp.items()}
        return SparseThetaData(
            self._X,
            obs=self.obs,
            var=self.var,
            layers=layers,
            obsm=obsm,
            varm=varm,
            obsp=obsp,
            assay_type=self.assay_type,
            name=self.name,
            uns=detached_value(self.uns),
            provenance=self.provenance,
        )

    def validate(self, *, allow_negative: bool = False, allow_nan: bool = False) -> SparseThetaData:
        """Validate labels and sparse numeric values without densifying matrices."""
        self._ensure_open()
        if not self.obs.index.equals(self.obs_names):
            raise ValidationError("obs index does not match the matrix rows")
        if not self.var.index.equals(self.var_names):
            raise ValidationError("var index does not match the matrix columns")

        for label, matrix in [("X", self._X), *self.layers.items()]:
            if isinstance(matrix, _SparseMatrixView):
                values = matrix.data
                if not allow_nan and not np.isfinite(values).all():
                    raise ValidationError(f"{label} contains non-finite value(s)")
                if not allow_negative and values.size and float(values.min()) < 0:
                    raise ValidationError(
                        f"{label} contains negative value(s); pass allow_negative=True to permit them"
                    )
                continue
            frame = matrix
            non_numeric = [
                str(col)
                for col, dtype in frame.dtypes.items()
                if not pd.api.types.is_numeric_dtype(dtype)
            ]
            if non_numeric:
                raise ValidationError(
                    f"{label} must be numeric; non-numeric feature column(s): {non_numeric[:5]}"
                )
            values = frame.to_numpy(dtype=float, na_value=np.nan)
            if not allow_nan and np.isnan(values).any():
                raise ValidationError(f"{label} contains missing value(s)")
            if not allow_negative and np.nanmin(values, initial=0.0) < 0:
                raise ValidationError(
                    f"{label} contains negative value(s); pass allow_negative=True to permit them"
                )

        for key, frame in self.obsp.items():
            if frame.shape[0] != frame.shape[1]:
                raise ValidationError(f"obsp[{key!r}] is not square: {frame.shape}")
        return self

    def to_tdata(self) -> ThetaData:
        """Materialise a standalone dense :class:`ThetaData` explicitly."""
        self._ensure_open()
        return ThetaData(
            self.get_matrix(),
            obs=self.obs.copy(),
            var=self.var.copy(),
            layers={key: self._as_frame(value).copy() for key, value in self.layers.items()},
            obsm={key: self._as_frame(value).copy() for key, value in self.obsm.items()},
            varm={key: self._as_frame(value).copy() for key, value in self.varm.items()},
            obsp={key: self._as_frame(value).copy() for key, value in self.obsp.items()},
            uns=self.uns.copy(),
            assay_type=self.assay_type,
            name=self.name,
            provenance=self.provenance,
        )

    def to_dict(self) -> dict[str, Any]:
        """Return the standard JSON shape, tagged as a sparse object.

        JSON has no sparse matrix primitive, so this convenience method
        materialises the same labelled tables as ``ThetaData.to_dict``. Use
        ``save_tdata`` for a CSR-preserving disk representation.
        """
        payload = super().to_dict()
        payload["thetaverse_object"] = "SparseThetaData"
        return payload

    def __repr__(self) -> str:
        """Show the storage variant while retaining ThetaData's compact summary."""
        summary = super().__repr__()
        return summary.replace("ThetaData", "SparseThetaData", 1)
