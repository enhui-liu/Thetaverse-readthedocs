"""Native CSR storage tests for :class:`thetaverse.core.SparseThetaData`."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import (
    MuThetaData,
    ParserError,
    SparseThetaData,
    ThetaData,
    ValidationError,
)
from thetaverse.core.lazy import is_available
from thetaverse.differential import differential_abundance
from thetaverse.diversity import (
    alpha_diversity,
    beta_diversity,
    core_microbiome,
    rarefaction_curve,
    top_features,
)
from thetaverse.io import (
    from_anndata,
    from_mudata,
    load_mtdata,
    load_tdata,
    read_h5ad,
    save_mtdata,
    save_tdata,
    to_anndata,
    to_mudata,
    write_h5ad,
)
from thetaverse.ordination import pca, pcoa, pcoa_biplot
from thetaverse.pp import (
    clr,
    drop_empty,
    feature_stats,
    filter_features,
    filter_samples,
    highly_variable_features,
    log_transform,
    normalize_total,
    prevalence,
    quality_report,
    rarefy,
    relative_abundance,
    scale_features,
    validate,
)
from thetaverse.taxonomy import collapse_features


def _sparse_data() -> SparseThetaData:
    index = pd.Index(["s1", "s2", "s3"], name="sample")
    columns = pd.Index(["f1", "f2", "f3"], name="feature")
    X = sparse.csr_matrix([[1.0, 0.0, 2.0], [0.0, 3.0, 0.0], [4.0, 0.0, 0.0]])
    tdata = SparseThetaData(
        X,
        obs=pd.DataFrame({"group": ["A", "B", "A"]}, index=index),
        var=pd.DataFrame({"taxonomy": ["x", "y", "z"]}, index=columns),
        obs_names=index,
        var_names=columns,
        layers={"counts": X.copy()},
        obsm={"embedding": sparse.csr_matrix([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])},
        obsp={"distance": sparse.eye(3, format="csr")},
        assay_type="taxonomy",
    )
    return tdata


def test_sparse_core_retains_csr_and_labels() -> None:
    raw = sparse.csr_matrix([[1.0, 0.0], [0.0, 2.0]])
    independent = SparseThetaData(raw)
    independent.to_scipy().data[0] = 99.0
    assert raw.data[0] == 1.0

    tdata = _sparse_data()

    assert tdata.is_sparse
    assert repr(tdata).startswith("SparseThetaData")
    assert sparse.isspmatrix_csr(tdata.X.to_scipy())
    assert tdata.X.shape == (3, 3)
    assert tdata.X.index.equals(tdata.obs_names)
    assert tdata.X.columns.equals(tdata.var_names)
    tdata.X.loc["s1", "f2"] = 7.0
    assert tdata.X.iloc[0, 1] == 7.0
    tdata.X["f2"] = 8.0
    assert tdata.X["f2"].tolist() == [8.0, 8.0, 8.0]
    assert tdata.to_scipy(layer="counts").nnz == 4
    assert tdata.get_matrix().loc["s1", "f3"] == 2.0
    assert sparse.isspmatrix_csr(tdata.obsm["embedding"].to_scipy())
    assert sparse.isspmatrix_csr(tdata.obsp["distance"].to_scipy())

    dense_layer = np.asarray([[1.0, 0.0, 2.0], [0.0, 3.0, 0.0], [4.0, 0.0, 0.0]])
    tdata.layers["dense"] = dense_layer
    assert tdata.layers["dense"].index.equals(tdata.obs_names)


def test_sparse_aligned_views_reorder_permuted_labels_instead_of_relabeling() -> None:
    source = SparseThetaData(
        sparse.csr_matrix([[1.0, 2.0], [3.0, 4.0]]),
        obs_names=["s2", "s1"],
        var_names=["f2", "f1"],
    )
    target = SparseThetaData(
        sparse.csr_matrix([[0.0, 0.0], [0.0, 0.0]]),
        obs_names=["s1", "s2"],
        var_names=["f1", "f2"],
    )

    target.layers["counts"] = source.X
    target.obsm["embedding"] = source.X

    np.testing.assert_array_equal(
        target.layers["counts"].to_scipy().toarray(), [[4.0, 3.0], [2.0, 1.0]]
    )
    assert target.layers["counts"].index.equals(target.obs_names)
    assert target.layers["counts"].columns.equals(target.var_names)
    np.testing.assert_array_equal(
        target.obsm["embedding"].to_scipy().toarray(), [[3.0, 4.0], [1.0, 2.0]]
    )
    assert target.obsm["embedding"].columns.tolist() == ["f2", "f1"]


def test_sparse_aligned_views_reject_nonmatching_labels() -> None:
    source = SparseThetaData(
        sparse.csr_matrix([[1.0, 2.0], [3.0, 4.0]]),
        obs_names=["s2", "s3"],
        var_names=["f2", "f3"],
    )
    target = SparseThetaData(
        sparse.csr_matrix([[0.0, 0.0], [0.0, 0.0]]),
        obs_names=["s1", "s2"],
        var_names=["f1", "f2"],
    )

    with pytest.raises(ValidationError, match="row labels do not match"):
        target.layers["counts"] = source.X
    with pytest.raises(ValidationError, match="row labels do not match"):
        target.obsm["embedding"] = source.X


def test_sparse_subset_and_copy_do_not_densify() -> None:
    tdata = _sparse_data()
    subset = tdata[["s3", "s1"], ["f3", "f1"]]

    assert isinstance(subset, SparseThetaData)
    assert sparse.isspmatrix_csr(subset.to_scipy())
    np.testing.assert_allclose(subset.to_scipy().toarray(), [[0.0, 4.0], [2.0, 1.0]])
    assert list(subset.obs_names) == ["s3", "s1"]
    assert list(subset.var_names) == ["f3", "f1"]
    assert subset.obsp["distance"].shape == (2, 2)

    duplicate = tdata.copy()
    duplicate.to_scipy().data[0] = 99.0
    assert tdata.to_scipy().data[0] != 99.0


@pytest.mark.parametrize(
    "rows",
    [slice(None), slice(None, None, -1), slice(1, 1), [2, 0], [True, False, True], -1],
)
@pytest.mark.parametrize("columns", [slice(None), slice(None, None, -1), [2, 0], []])
def test_sparse_view_slices_match_dense_and_own_their_buffers(rows, columns) -> None:
    tdata = _sparse_data()
    source = tdata.to_scipy()
    expected = tdata.get_matrix().iloc[[rows] if isinstance(rows, int) else rows, columns]

    result = tdata.X.slice(rows, columns)

    pd.testing.assert_frame_equal(result.to_frame(), expected)
    assert result.to_scipy().has_canonical_format
    for buffer in ("data", "indices", "indptr"):
        assert not np.shares_memory(getattr(source, buffer), getattr(result.to_scipy(), buffer))


def test_sparse_feature_chunks_do_not_allocate_full_source_csr(monkeypatch) -> None:
    tdata = _sparse_data()
    source = tdata.to_scipy()
    original_getitem = sparse.csr_matrix.__getitem__

    def bounded_getitem(matrix, key):
        result = original_getitem(matrix, key)
        if matrix is source:
            assert result.shape[1] <= 2, "feature chunk copied the full source matrix"
        return result

    monkeypatch.setattr(sparse.csr_matrix, "__getitem__", bounded_getitem)
    chunks = list(tdata.chunked_vars(2))
    np.testing.assert_array_equal(
        sparse.hstack([chunk.to_scipy() for chunk, _, _ in chunks]).toarray(),
        source.toarray(),
    )


@pytest.mark.parametrize("copy", [False, True])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_sparse_numpy_conversion_is_independent(copy, dtype) -> None:
    tdata = _sparse_data()
    expected = tdata.get_matrix().to_numpy(dtype=dtype)
    result = tdata.X.to_numpy(copy=copy, dtype=dtype)

    assert result.dtype == dtype
    np.testing.assert_array_equal(result, expected)
    result[:] = -1
    np.testing.assert_array_equal(tdata.to_scipy().toarray(), expected)


def test_backed_sparse_chunks_survive_source_close_and_remain_writable(tmp_path) -> None:
    destination = save_tdata(_sparse_data(), tmp_path / "chunk-lifetime", backed=True)
    with load_tdata(destination, backed=True) as backed:
        row_chunk, _, _ = next(backed.chunked_X(2))
        column_chunk, _, _ = next(backed.chunked_vars(2))
        duplicate = backed.copy()

    np.testing.assert_array_equal(row_chunk.toarray(), [[1, 0, 2], [0, 3, 0]])
    np.testing.assert_array_equal(column_chunk.toarray(), [[1, 0], [0, 3], [4, 0]])
    row_chunk.data[:] = 9
    column_chunk.to_scipy().data[:] = 8
    duplicate.to_scipy().data[:] = 7
    with load_tdata(destination, backed=True) as reopened:
        np.testing.assert_array_equal(reopened.to_scipy().toarray(), _sparse_data().X.toarray())


def test_chunked_x_matches_scverse_pattern_without_dense_conversion(monkeypatch) -> None:
    """CSR chunks expose offsets and remain independent of the dense boundary."""
    tdata = _sparse_data()

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked_X unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    chunks = list(tdata.chunked_X(chunk_size=2))

    assert [(start, end) for _, start, end in chunks] == [(0, 2), (2, 3)]
    assert all(sparse.isspmatrix_csr(chunk) for chunk, _, _ in chunks)
    np.testing.assert_allclose(
        sparse.vstack([chunk for chunk, _, _ in chunks]).toarray(),
        tdata.to_scipy().toarray(),
    )

    aligned = list(tdata.iter_obs_chunks(chunk_size=2))
    assert [block.obs_names.tolist() for block in aligned] == [["s1", "s2"], ["s3"]]
    assert all(isinstance(block, SparseThetaData) for block in aligned)
    assert all(sparse.isspmatrix_csr(block.to_scipy(layer="counts")) for block in aligned)


def test_chunked_vars_keeps_sparse_feature_blocks_without_dense_conversion(monkeypatch) -> None:
    """Feature-axis chunks mirror row chunks and never cross ``get_matrix``."""
    tdata = _sparse_data()

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked_vars unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    chunks = list(tdata.chunked_vars(chunk_size=2))

    assert [(start, end) for _, start, end in chunks] == [(0, 2), (2, 3)]
    assert all(chunk.index.equals(tdata.obs_names) for chunk, _, _ in chunks)
    assert [chunk.columns.tolist() for chunk, _, _ in chunks] == [["f1", "f2"], ["f3"]]
    assert all(sparse.isspmatrix_csr(chunk.to_scipy()) for chunk, _, _ in chunks)
    reconstructed = sparse.hstack([chunk.to_scipy() for chunk, _, _ in chunks], format="csr")
    np.testing.assert_allclose(reconstructed.toarray(), tdata.to_scipy().toarray())

    tdata.layers["dense"] = tdata.to_scipy().toarray()
    dense_layer_chunks = list(tdata.chunked_vars(chunk_size=2, layer="dense"))
    assert all(sparse.isspmatrix_csr(chunk.to_scipy()) for chunk, _, _ in dense_layer_chunks)
    np.testing.assert_allclose(
        sparse.hstack([chunk.to_scipy() for chunk, _, _ in dense_layer_chunks]).toarray(),
        tdata.to_scipy().toarray(),
    )


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_chunked_x_rejects_invalid_chunk_size(chunk_size) -> None:
    tdata = _sparse_data()
    with pytest.raises(ValidationError, match="chunk_size"):
        list(tdata.chunked_X(chunk_size))
    with pytest.raises(ValidationError, match="chunk_size"):
        list(tdata.chunked_vars(chunk_size))


def test_dense_thetadata_exposes_labelled_chunked_x() -> None:
    tdata = ThetaData(
        pd.DataFrame([[1, 0], [0, 2], [3, 4]], index=["s1", "s2", "s3"], columns=["f1", "f2"])
    )
    chunks = list(tdata.chunked_X(chunk_size=2))
    assert [(start, end) for _, start, end in chunks] == [(0, 2), (2, 3)]
    assert chunks[0][0].index.tolist() == ["s1", "s2"]
    assert chunks[1][0].columns.tolist() == ["f1", "f2"]


def test_dense_thetadata_exposes_labelled_feature_chunks() -> None:
    tdata = ThetaData(
        pd.DataFrame(
            [[1, 0, 3], [0, 2, 4], [5, 6, 0]],
            index=["s1", "s2", "s3"],
            columns=["f1", "f2", "f3"],
        )
    )
    chunks = list(tdata.chunked_vars(chunk_size=2))
    assert [(start, end) for _, start, end in chunks] == [(0, 2), (2, 3)]
    assert [chunk.index.tolist() for chunk, _, _ in chunks] == [
        ["s1", "s2", "s3"],
        ["s1", "s2", "s3"],
    ]
    assert [chunk.columns.tolist() for chunk, _, _ in chunks] == [["f1", "f2"], ["f3"]]
    frames = [chunk for chunk, _, _ in chunks]
    pd.testing.assert_frame_equal(pd.concat(frames, axis=1), tdata.X)


def test_sparse_validation_checks_stored_values_without_dense_conversion() -> None:
    tdata = _sparse_data()
    tdata.validate()

    tdata.X.to_scipy().data[0] = -1.0
    with pytest.raises(ValidationError, match="X contains negative"):
        tdata.validate()
    tdata.validate(allow_negative=True)


def test_sparse_explicit_dense_boundary_and_mu_data() -> None:
    tdata = _sparse_data()
    dense = tdata.to_tdata()
    assert not isinstance(dense, SparseThetaData)
    assert isinstance(dense.X, pd.DataFrame)
    assert np.allclose(dense.X.to_numpy(), tdata.to_scipy().toarray())

    project = MuThetaData(assays={"taxonomy": tdata})
    assert project.assays["taxonomy"] is tdata

    restored = SparseThetaData.from_dict(tdata.to_dict())
    assert isinstance(restored, SparseThetaData)
    np.testing.assert_allclose(restored.to_scipy().toarray(), tdata.to_scipy().toarray())


def test_sparse_preprocessing_matches_dense_without_materialising(monkeypatch) -> None:
    """Core abundance preprocessing should operate on CSR values directly."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()

    dense_ra = relative_abundance(dense_data)
    dense_prevalence = prevalence(dense_data)
    dense_stats = feature_stats(dense_data)
    dense_features = filter_features(dense_data, min_prevalence=0.5)
    dense_samples = filter_samples(dense_data, min_features=2)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse preprocessing unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)

    sparse_ra = relative_abundance(sparse_data)
    assert sparse.isspmatrix_csr(sparse_ra.to_scipy())
    np.testing.assert_allclose(sparse_ra.to_scipy().toarray(), dense_ra.X.to_numpy())

    pd.testing.assert_series_equal(prevalence(sparse_data), dense_prevalence)
    sparse_stats = feature_stats(sparse_data)
    pd.testing.assert_frame_equal(sparse_stats, dense_stats)

    sparse_features = filter_features(sparse_data, min_prevalence=0.5)
    sparse_samples = filter_samples(sparse_data, min_features=2)
    assert isinstance(sparse_features, SparseThetaData)
    assert isinstance(sparse_samples, SparseThetaData)
    assert sparse_features.var_names.tolist() == dense_features.var_names.tolist()
    assert sparse_samples.obs_names.tolist() == dense_samples.obs_names.tolist()


def test_sparse_featurewise_statistics_chunked_matches_dense_without_materialising(
    monkeypatch,
) -> None:
    """Feature-axis QC and HVF use CSR blocks when chunked explicitly."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()

    dense_prevalence = prevalence(dense_data, chunk_size=2)
    dense_stats = feature_stats(dense_data, chunk_size=2)
    dense_filtered = filter_features(
        dense_data, min_prevalence=1 / 3, min_abundance=2, chunk_size=2
    )
    dense_samples = filter_samples(
        dense_data, min_depth=3.0, min_features=1, detection=0.5, chunk_size=2
    )
    dense_hvf = highly_variable_features(
        dense_data, flavor="dispersion", n_top_features=None, chunk_size=2
    )
    dense_normalized = normalize_total(
        dense_data, target_sum=10.0, key_added="size_factor", chunk_size=2
    )
    dense_relative = relative_abundance(dense_data, percent=True, chunk_size=2)
    dense_log = log_transform(dense_data, base=2, chunk_size=2)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked sparse featurewise QC requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    pd.testing.assert_series_equal(prevalence(sparse_data, chunk_size=2), dense_prevalence)
    pd.testing.assert_frame_equal(feature_stats(sparse_data, chunk_size=2), dense_stats)
    sparse_filtered = filter_features(
        sparse_data, min_prevalence=1 / 3, min_abundance=2, chunk_size=2
    )
    assert sparse_filtered.var_names.tolist() == dense_filtered.var_names.tolist()
    sparse_samples = filter_samples(
        sparse_data, min_depth=3.0, min_features=1, detection=0.5, chunk_size=2
    )
    assert isinstance(sparse_samples, SparseThetaData)
    assert sparse_samples.obs_names.tolist() == dense_samples.obs_names.tolist()
    sparse_hvf = highly_variable_features(
        sparse_data, flavor="dispersion", n_top_features=None, chunk_size=2
    )
    pd.testing.assert_frame_equal(sparse_hvf.var, dense_hvf.var)
    sparse_normalized = normalize_total(
        sparse_data, target_sum=10.0, key_added="size_factor", chunk_size=2
    )
    assert isinstance(sparse_normalized, SparseThetaData)
    np.testing.assert_allclose(
        sparse_normalized.to_scipy().toarray(), dense_normalized.X.to_numpy()
    )
    pd.testing.assert_series_equal(
        sparse_normalized.obs["size_factor"], dense_normalized.obs["size_factor"]
    )
    sparse_relative = relative_abundance(sparse_data, percent=True, chunk_size=2)
    assert isinstance(sparse_relative, SparseThetaData)
    np.testing.assert_allclose(sparse_relative.to_scipy().toarray(), dense_relative.X.to_numpy())
    sparse_log = log_transform(sparse_data, base=2, chunk_size=2)
    assert isinstance(sparse_log, SparseThetaData)
    np.testing.assert_allclose(sparse_log.to_scipy().toarray(), dense_log.X.to_numpy())
    dense_log_shifted = log_transform(dense_data, base=2, pseudocount=2.0, chunk_size=2)
    sparse_log_shifted = log_transform(sparse_data, base=2, pseudocount=2.0, chunk_size=2)
    assert isinstance(sparse_log_shifted, ThetaData)
    np.testing.assert_allclose(sparse_log_shifted.X.to_numpy(), dense_log_shifted.X.to_numpy())

    positive_sparse = SparseThetaData(
        sparse.csr_matrix([[1.0, 2.0, 4.0], [2.0, 4.0, 8.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c"],
    )
    positive_dense = ThetaData(
        pd.DataFrame(
            [[1.0, 2.0, 4.0], [2.0, 4.0, 8.0]],
            index=["s1", "s2"],
            columns=["a", "b", "c"],
        )
    )
    expected_clr = clr(positive_dense, pseudocount=0.0)
    chunked_clr = clr(positive_sparse, pseudocount=0.0, chunk_size=2)
    assert isinstance(chunked_clr, SparseThetaData)
    np.testing.assert_allclose(chunked_clr.to_scipy().toarray(), expected_clr.X.to_numpy())

    expected_clr_zero = clr(dense_data, pseudocount=1.0)
    chunked_clr_zero = clr(sparse_data, pseudocount=1.0, chunk_size=2)
    np.testing.assert_allclose(
        chunked_clr_zero.to_scipy().toarray(), expected_clr_zero.X.to_numpy()
    )


def test_sparse_quality_validation_and_empty_filter_match_dense(monkeypatch) -> None:
    """Quality gates and empty-row pruning should also stay on the CSR path."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[1, 0, 2], [0, 0, 0], [4, 0, 0]]),
        obs_names=["s1", "s2", "s3"],
        var_names=["f1", "f2", "f3"],
    )
    dense_data = sparse_data.to_tdata()

    pd.testing.assert_frame_equal(quality_report(sparse_data), quality_report(dense_data))
    dense_dropped = drop_empty(dense_data)
    sparse_dropped = drop_empty(sparse_data)
    assert isinstance(sparse_dropped, SparseThetaData)
    assert sparse_dropped.obs_names.tolist() == dense_dropped.obs_names.tolist()
    assert sparse_dropped.var_names.tolist() == dense_dropped.var_names.tolist()

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse validation unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    assert validate(sparse_data, require_counts=True) is sparse_data
    pd.testing.assert_frame_equal(
        quality_report(sparse_data, chunk_size=2), quality_report(dense_data, chunk_size=2)
    )
    chunked_dropped = drop_empty(sparse_data, chunk_size=2)
    assert isinstance(chunked_dropped, SparseThetaData)
    assert chunked_dropped.obs_names.tolist() == sparse_dropped.obs_names.tolist()
    assert chunked_dropped.var_names.tolist() == sparse_dropped.var_names.tolist()


def test_sparse_rarefy_and_noncentred_scaling_preserve_csr(monkeypatch) -> None:
    """Rarefaction and its sparse-safe scaling mode avoid dense expansion."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[5, 5, 0], [10, 10, 10], [1, 0, 0]]),
        obs_names=["s1", "s2", "s3"],
        var_names=["a", "b", "c"],
    )
    dense_data = sparse_data.to_tdata()
    dense_scaled = scale_features(dense_data, center=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse preprocessing unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    scaled = scale_features(sparse_data, center=False)
    assert sparse.isspmatrix_csr(scaled.to_scipy())
    np.testing.assert_allclose(scaled.to_scipy().toarray(), dense_scaled.X.to_numpy())
    dense_scaled_chunked = scale_features(dense_data, center=False, chunk_size=2)
    scaled_chunked = scale_features(sparse_data, center=False, chunk_size=2)
    assert sparse.isspmatrix_csr(scaled_chunked.to_scipy())
    np.testing.assert_allclose(
        scaled_chunked.to_scipy().toarray(), dense_scaled_chunked.X.to_numpy()
    )

    dense_centered_chunked = scale_features(dense_data, chunk_size=2)
    centered_chunked = scale_features(sparse_data, chunk_size=2)
    np.testing.assert_allclose(
        centered_chunked.to_scipy().toarray(), dense_centered_chunked.X.to_numpy()
    )

    rarefied = rarefy(sparse_data, depth=3, seed=0)
    assert sparse.isspmatrix_csr(rarefied.to_scipy())
    np.testing.assert_allclose(np.asarray(rarefied.to_scipy().sum(axis=1)).ravel(), [3.0, 3.0])
    assert sparse.isspmatrix_csr(rarefied.layers["counts"].to_scipy())


def test_sparse_rarefy_observation_chunked_matches_dense_and_stays_csr(monkeypatch) -> None:
    """CSR rarefaction can stream sample windows without a dense fallback."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[5, 5, 0], [10, 10, 10], [1, 0, 0]]),
        obs_names=["s1", "s2", "s3"],
        var_names=["a", "b", "c"],
    )
    expected = rarefy(sparse_data.to_tdata(), depth=10, seed=12345)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked sparse rarefaction unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = rarefy(sparse_data, depth=10, seed=12345, chunk_size=1)
    assert sparse.isspmatrix_csr(result.to_scipy())
    np.testing.assert_allclose(result.to_scipy().toarray(), expected.X.to_numpy())
    record = next(r for r in result.provenance if r.operation == "pp.rarefy")
    assert record.parameters["chunk_size"] == 1


def test_sparse_chunked_x_converts_dense_layer_one_window_at_a_time(monkeypatch) -> None:
    """Dense layers on a sparse object do not cross a full-table conversion."""
    dense_layer = pd.DataFrame(
        [[5, 5, 0], [10, 10, 10], [1, 0, 0]],
        index=["s1", "s2", "s3"],
        columns=["a", "b", "c"],
        dtype=float,
    )
    data = SparseThetaData(
        sparse.csr_matrix(dense_layer.to_numpy()),
        obs_names=dense_layer.index,
        var_names=dense_layer.columns,
        layers={"dense_counts": dense_layer},
    )

    def fail_full_conversion(self, layer=None, *, copy=False):  # pragma: no cover
        raise AssertionError("dense layer was converted before row chunking")

    monkeypatch.setattr(SparseThetaData, "to_scipy", fail_full_conversion)
    blocks = list(data.chunked_X(1, layer="dense_counts"))
    assert len(blocks) == 3
    np.testing.assert_allclose(blocks[1][0].toarray(), [[10, 10, 10]])


def test_sparse_log1p_preserves_csr_and_matches_dense(monkeypatch) -> None:
    """The default log1p path transforms stored values without expanding zeros."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[0.0, 3.0, 0.0], [7.0, 1.0, 0.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c"],
    )
    dense_data = sparse_data.to_tdata()
    expected = log_transform(dense_data, base=2)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse log_transform unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = log_transform(sparse_data, base=2)
    assert isinstance(result, SparseThetaData)
    assert sparse.isspmatrix_csr(result.to_scipy())
    np.testing.assert_allclose(result.to_scipy().toarray(), expected.X.to_numpy())
    assert result.to_scipy().nnz == sparse_data.to_scipy().nnz
    assert sparse.isspmatrix_csr(result.layers["counts"].to_scipy())


def test_sparse_clr_strictly_positive_pseudocount_zero_preserves_csr(monkeypatch) -> None:
    """CLR can stay on CSR when every feature is explicitly positive."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[1.0, 3.0], [7.0, 1.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b"],
    )
    dense_data = sparse_data.to_tdata()
    expected = clr(dense_data, pseudocount=0)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse CLR unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = clr(sparse_data, pseudocount=0)
    assert isinstance(result, SparseThetaData)
    assert sparse.isspmatrix_csr(result.to_scipy())
    np.testing.assert_allclose(result.to_scipy().toarray(), expected.X.to_numpy())
    np.testing.assert_allclose(result.to_scipy().sum(axis=1), 0.0, atol=1e-12)
    assert sparse.isspmatrix_csr(result.layers["counts"].to_scipy())


def test_sparse_clr_zero_pseudocount_rejects_implicit_zeros() -> None:
    tdata = SparseThetaData(
        sparse.csr_matrix([[1.0, 0.0], [2.0, 3.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b"],
    )
    with pytest.raises(ValidationError, match="implicit zeros remain"):
        clr(tdata, pseudocount=0)


@pytest.mark.parametrize("bad", [-1.0, float("nan"), float("inf")])
def test_log_transform_rejects_invalid_pseudocount(bad: float) -> None:
    tdata = SparseThetaData(sparse.csr_matrix([[1.0, 0.0]]), obs_names=["s1"], var_names=["a", "b"])
    with pytest.raises(ValidationError, match="finite non-negative"):
        log_transform(tdata, pseudocount=bad)


@pytest.mark.parametrize("bad", [0.0, 1.0, float("nan"), float("inf")])
def test_log_transform_rejects_invalid_log_base(bad: float) -> None:
    tdata = SparseThetaData(sparse.csr_matrix([[1.0, 0.0]]), obs_names=["s1"], var_names=["a", "b"])
    with pytest.raises(ValidationError, match="log base must be positive"):
        log_transform(tdata, base=bad)


def test_sparse_alpha_diversity_matches_dense_without_materialising(monkeypatch) -> None:
    """All built-in alpha metrics should consume CSR rows directly."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()
    metrics = ["shannon", "simpson", "invsimpson", "chao1", "observed", "pielou"]
    dense = alpha_diversity(dense_data, metric=metrics, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse diversity unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_result = alpha_diversity(sparse_data, metric=metrics, inplace=False)
    pd.testing.assert_frame_equal(sparse_result, dense, check_exact=False, rtol=1e-12, atol=1e-12)


def test_sparse_alpha_diversity_chunked_matches_dense_without_dense_boundary(monkeypatch) -> None:
    """Observation-chunked alpha metrics keep CSR storage and match dense values."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()
    metrics = ["shannon", "simpson", "invsimpson", "chao1", "observed", "pielou"]
    expected = alpha_diversity(dense_data, metric=metrics, chunk_size=2, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked sparse diversity requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = alpha_diversity(sparse_data, metric=metrics, chunk_size=2, inplace=False)
    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    "metric", ["braycurtis", "jaccard", "euclidean", "aitchison", "canberra", "cosine"]
)
def test_sparse_beta_diversity_matches_dense_without_materialising(
    monkeypatch, metric: str
) -> None:
    """Common beta distances compare CSR rows directly."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()
    dense = beta_diversity(dense_data, metric=metric, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse diversity unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_result = beta_diversity(sparse_data, metric=metric, inplace=False)
    pd.testing.assert_frame_equal(
        sparse_result, dense, check_exact=False, check_names=True, rtol=1e-12, atol=1e-12
    )


@pytest.mark.parametrize(
    "metric", ["braycurtis", "jaccard", "euclidean", "aitchison", "canberra", "cosine"]
)
def test_sparse_beta_diversity_feature_chunked_matches_without_dense_boundary(
    monkeypatch, metric: str
) -> None:
    """Feature blocks remain CSR while reproducing the whole sparse distance."""
    sparse_data = _sparse_data()
    expected = beta_diversity(sparse_data, metric=metric, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked sparse beta diversity requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = beta_diversity(sparse_data, metric=metric, chunk_size=2, inplace=False)
    pd.testing.assert_frame_equal(
        actual, expected, check_exact=False, check_names=True, rtol=1e-12, atol=1e-12
    )


def test_sparse_pca_matches_dense_without_materialising(monkeypatch) -> None:
    """Centered PCA uses a sparse linear operator and deterministic signs."""
    sparse_data = _sparse_data()
    dense_data = sparse_data.to_tdata()
    dense = pca(dense_data, n_components=2, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse PCA unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_result = pca(sparse_data, n_components=2, inplace=False)
    np.testing.assert_allclose(
        np.abs(sparse_result.to_numpy()), np.abs(dense.to_numpy()), rtol=1e-10, atol=1e-10
    )

    pca(sparse_data, n_components=2)
    pca(dense_data, n_components=2)
    assert sparse_data.obsm["pca"].shape == (sparse_data.n_obs, 2)
    assert sparse_data.uns["pca_loadings"].shape == (sparse_data.n_vars, 2)
    assert sparse_data.varm["pca_loadings"].shape == (sparse_data.n_vars, 2)
    pd.testing.assert_frame_equal(sparse_data.varm["pca_loadings"], sparse_data.uns["pca_loadings"])
    np.testing.assert_allclose(
        sparse_data.uns["pca_variance"].to_numpy(),
        dense_data.uns["pca_variance"].to_numpy(),
        rtol=1e-10,
        atol=1e-10,
    )


def test_sparse_pcoa_biplot_matches_dense_without_materialising(monkeypatch) -> None:
    values = np.array(
        [
            [0.7, 0.2, 0.1],
            [0.6, 0.1, 0.3],
            [0.2, 0.7, 0.1],
            [0.1, 0.6, 0.3],
            [0.3, 0.2, 0.5],
        ]
    )
    samples = pd.Index([f"s{i}" for i in range(5)])
    features = pd.Index(["taxon_a", "taxon_b", "taxon_c"])
    dense_data = ThetaData(pd.DataFrame(values, index=samples, columns=features))
    sparse_data = SparseThetaData(sparse.csr_matrix(values), obs_names=samples, var_names=features)
    for data in (dense_data, sparse_data):
        beta_diversity(data, metric="euclidean")
        pcoa(data, distance_key="euclidean", n_components=2)
    dense = pcoa_biplot(dense_data, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse PCoA biplot unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    observed = pcoa_biplot(sparse_data)
    pd.testing.assert_frame_equal(observed, dense, rtol=1e-12, atol=1e-12)
    pd.testing.assert_frame_equal(sparse_data.varm["pcoa_biplot"], observed)


def test_sparse_pca_can_use_highly_variable_features_without_dense_boundary(monkeypatch) -> None:
    """Feature selection and PCA stay on the CSR path when requested explicitly."""
    dense_data = _sparse_data().to_tdata()
    sparse_data = _sparse_data()
    highly_variable_features(dense_data, n_top_features=1, copy=False)
    highly_variable_features(sparse_data, n_top_features=1, copy=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("selected sparse PCA unexpectedly requested a dense feature table")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_result = pca(
        sparse_data,
        n_components=1,
        use_highly_variable=True,
        inplace=True,
    )
    dense_result = pca(dense_data, n_components=1, use_highly_variable=True, inplace=False)

    np.testing.assert_allclose(
        np.abs(sparse_result.to_numpy()),
        np.abs(dense_result.to_numpy()),
        rtol=1e-10,
        atol=1e-10,
    )
    assert sparse_data.uns["pca_loadings"].shape == (1, 1)


def test_sparse_beta_diversity_can_use_highly_variable_features(monkeypatch) -> None:
    """Selected sparse distance calculations do not request a dense feature view."""
    data = _sparse_data()
    highly_variable_features(data, n_top_features=1, copy=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("selected sparse beta diversity requested dense feature data")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = beta_diversity(data, metric="braycurtis", use_highly_variable=True, inplace=False)

    assert result.shape == (data.n_obs, data.n_obs)
    assert np.isfinite(result.to_numpy()).all()


@pytest.mark.parametrize("method", ["welch", "kruskal"])
def test_sparse_differential_abundance_reads_one_feature_at_a_time(
    monkeypatch, method: str
) -> None:
    """Non-CLR differential tests avoid materialising the full feature table."""
    values = np.asarray(
        [[1, 2, 0], [2, 2, 0], [1, 3, 0], [9, 2, 1], [8, 3, 1], [9, 2, 2]],
        dtype=float,
    )
    samples = pd.Index([f"s{i}" for i in range(values.shape[0])])
    obs = pd.DataFrame({"group": ["a"] * 3 + ["b"] * 3}, index=samples)
    sparse_data = SparseThetaData(
        sparse.csr_matrix(values),
        obs=obs,
        obs_names=samples,
        var_names=["up", "flat", "rare"],
    )
    dense_data = sparse_data.to_tdata()
    dense = differential_abundance(
        dense_data, group_key="group", method=method, min_group_size=3, inplace=False
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse differential abundance unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_result = differential_abundance(
        sparse_data, group_key="group", method=method, min_group_size=3, inplace=False
    )
    pd.testing.assert_frame_equal(sparse_result, dense, check_exact=False, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("agg", ["sum", "mean", "max"])
def test_sparse_feature_collapse_preserves_csr_and_annotations(monkeypatch, agg: str) -> None:
    """Taxonomic regrouping can aggregate sparse features without expansion."""
    values = np.asarray([[1, 2, 0, 4], [5, 6, 7, 8]], dtype=float)
    features = pd.Index(["f0", "f1", "f2", "f3"])
    var = pd.DataFrame(
        {"genus": ["G1", "G1", "G2", "G2"], "domain": ["Bacteria"] * 4},
        index=features,
    )
    sparse_data = SparseThetaData(
        sparse.csr_matrix(values),
        obs_names=["s0", "s1"],
        var_names=features,
        var=var,
    )
    dense = collapse_features(sparse_data.to_tdata(), by="genus", agg=agg)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse collapse unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    result = collapse_features(sparse_data, by="genus", agg=agg, chunk_size=1)
    assert isinstance(result, SparseThetaData)
    assert sparse.isspmatrix_csr(result.to_scipy())
    assert result.obs_names.tolist() == ["s0", "s1"]
    assert result.var_names.tolist() == ["G1", "G2"]
    assert result.var["domain"].tolist() == ["Bacteria", "Bacteria"]
    np.testing.assert_allclose(result.to_scipy().toarray(), dense.X.to_numpy())


def test_sparse_community_helpers_match_dense_without_materialising(monkeypatch) -> None:
    """Core-microbiome and feature ranking helpers consume CSR statistics directly."""
    values = np.asarray(
        [[1, 0, 2, 0], [0, 3, 0, 0], [4, 0, 0, 1], [0, 0, 5, 0]],
        dtype=float,
    )
    samples = pd.Index(["s0", "s1", "s2", "s3"], name="sample")
    features = pd.Index(["f0", "f1", "f2", "f3"], name="feature")
    obs = pd.DataFrame({"group": ["A", "B", "A", "B"]}, index=samples)
    sparse_data = SparseThetaData(
        sparse.csr_matrix(values), obs=obs, obs_names=samples, var_names=features
    )
    dense_data = sparse_data.to_tdata()

    dense_core = core_microbiome(dense_data, prevalence=0.5, group_key="group", inplace=False)
    dense_top = {
        by: top_features(dense_data, n=4, by=by, inplace=False)
        for by in ["mean", "sum", "prevalence", "variance", "max"]
    }

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse community helper unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    sparse_core = core_microbiome(
        sparse_data, prevalence=0.5, group_key="group", chunk_size=2, inplace=False
    )
    pd.testing.assert_frame_equal(sparse_core, dense_core)
    for by, expected in dense_top.items():
        actual = top_features(sparse_data, n=4, by=by, chunk_size=2, inplace=False)
        pd.testing.assert_frame_equal(actual, expected)


@pytest.mark.parametrize("metric", ["observed", "shannon", "simpson"])
def test_sparse_rarefaction_curve_uses_nonzero_support(monkeypatch, metric: str) -> None:
    """Rarefaction samples only each CSR row's non-zero feature support."""
    sparse_data = SparseThetaData(
        sparse.csr_matrix([[5, 0, 0, 5], [0, 3, 0, 7], [2, 0, 8, 0]]),
        obs_names=["s0", "s1", "s2"],
        var_names=["f0", "f1", "f2", "f3"],
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse rarefaction unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    table = rarefaction_curve(
        sparse_data,
        depths=[2, 5],
        n_iter=4,
        metric=metric,
        seed=0,
        inplace=False,
    )
    assert len(table) == sparse_data.n_obs * 2
    assert table["value"].notna().all()
    assert table["value_sd"].notna().all()
    assert table["sample"].tolist()[:2] == ["s0", "s0"]


def test_sparse_rarefaction_matches_dense_without_replacement(monkeypatch) -> None:
    values = np.array([[5, 0, 0, 5], [0, 3, 0, 7], [2, 0, 8, 0]])
    dense_data = ThetaData(
        pd.DataFrame(
            values,
            index=["s0", "s1", "s2"],
            columns=["f0", "f1", "f2", "f3"],
        )
    )
    sparse_data = SparseThetaData(
        sparse.csr_matrix(values),
        obs_names=dense_data.obs_names,
        var_names=dense_data.var_names,
    )
    expected = rarefaction_curve(
        dense_data,
        depths=[2, 5],
        n_iter=7,
        metric=("observed", "shannon", "chao1", "pielou"),
        confidence_level=0.8,
        seed=19,
        inplace=False,
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("sparse rarefaction unexpectedly requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = rarefaction_curve(
        sparse_data,
        depths=[2, 5],
        n_iter=7,
        metric=("observed", "shannon", "chao1", "pielou"),
        confidence_level=0.8,
        seed=19,
        inplace=False,
    )
    pd.testing.assert_frame_equal(actual, expected)


def test_sparse_rarefaction_curve_observation_chunked_matches_dense(monkeypatch) -> None:
    """Repeated alpha rarefaction streams CSR row windows without densifying."""
    values = np.array([[5, 0, 0, 5], [0, 3, 0, 7], [2, 0, 8, 0]])
    dense_data = ThetaData(
        pd.DataFrame(values, index=["s0", "s1", "s2"], columns=["f0", "f1", "f2", "f3"])
    )
    sparse_data = SparseThetaData(
        sparse.csr_matrix(values), obs_names=dense_data.obs_names, var_names=dense_data.var_names
    )
    expected = rarefaction_curve(
        dense_data,
        depths=[2, 5],
        n_iter=5,
        metric=("observed", "shannon"),
        seed=19,
        inplace=False,
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked sparse rarefaction curve requested a full table")

    monkeypatch.setattr(SparseThetaData, "to_scipy", fail_dense_conversion)
    actual = rarefaction_curve(
        sparse_data,
        depths=[2, 5],
        n_iter=5,
        metric=("observed", "shannon"),
        seed=19,
        chunk_size=1,
        inplace=False,
    )
    pd.testing.assert_frame_equal(actual, expected)


def test_sparse_persistence_roundtrip_keeps_csr(tmp_path) -> None:
    destination = save_tdata(_sparse_data(), tmp_path / "sparse")
    assert (destination / "X.npz").is_file()
    loaded = load_tdata(destination)
    assert isinstance(loaded, SparseThetaData)
    assert sparse.isspmatrix_csr(loaded.to_scipy())
    assert sparse.isspmatrix_csr(loaded.layers["counts"].to_scipy())
    np.testing.assert_allclose(loaded.to_scipy().toarray(), _sparse_data().to_scipy().toarray())


def test_sparse_backed_roundtrip_maps_raw_csr_and_is_read_only(tmp_path) -> None:
    destination = save_tdata(_sparse_data(), tmp_path / "backed", backed=True)
    loaded = load_tdata(destination, backed=True)

    assert isinstance(loaded, SparseThetaData)
    assert loaded.is_backed
    assert loaded.to_scipy().data.flags.writeable is False
    assert any(isinstance(array, np.memmap) for array in loaded._backing_handles)
    assert sparse.isspmatrix_csr(loaded.to_scipy(layer="counts"))
    assert list(loaded.obsm["embedding"].columns) == [0, 1]
    assert loaded.obsm["embedding"].columns.name == "dimension"
    np.testing.assert_allclose(loaded.to_scipy().toarray(), _sparse_data().to_scipy().toarray())

    with pytest.raises(ValidationError, match="read-only backed"):
        loaded.X.loc["s1", "f1"] = 99.0
    with pytest.raises(ValidationError, match="read-only backed"):
        loaded.X = loaded.to_scipy()

    counts_view = loaded.layers["counts"]
    chunks = list(loaded.chunked_X(chunk_size=2))
    assert [(start, end) for _, start, end in chunks] == [(0, 2), (2, 3)]
    with loaded:
        assert loaded.is_backed
    assert not loaded.is_backed
    with pytest.raises(ValidationError, match="Sparse matrix view is closed"):
        counts_view.to_scipy()


def test_sparse_backed_rarefy_observation_chunked(tmp_path) -> None:
    """Backed CSR views support the same seeded observation-window draw."""
    destination = save_tdata(_sparse_data(), tmp_path / "backed-rarefy", backed=True)
    loaded = load_tdata(destination, backed=True)
    try:
        result = rarefy(loaded, depth=1, seed=0, chunk_size=1)
        assert isinstance(result, SparseThetaData)
        assert sparse.isspmatrix_csr(result.to_scipy())
        np.testing.assert_allclose(
            np.asarray(result.to_scipy().sum(axis=1)).ravel(), [1.0, 1.0, 1.0]
        )
    finally:
        loaded.close()


def test_backed_save_remains_readable_through_default_in_memory_loader(tmp_path) -> None:
    destination = save_tdata(_sparse_data(), tmp_path / "backed", backed=True)
    loaded = load_tdata(destination)
    assert isinstance(loaded, SparseThetaData)
    assert not loaded.is_backed
    assert loaded.to_scipy().data.flags.writeable is True


def test_backed_load_rejects_legacy_sparse_npz_save(tmp_path) -> None:
    destination = save_tdata(_sparse_data(), tmp_path / "legacy")
    with pytest.raises(ParserError, match="backed=True requires"):
        load_tdata(destination, backed=True)


def test_dense_backed_roundtrip_maps_dataframe_and_is_read_only(tmp_path) -> None:
    dense = ThetaData(
        pd.DataFrame(
            [[1.0, 0.0], [0.0, 2.0], [3.0, 4.0]],
            index=["s1", "s2", "s3"],
            columns=["f1", "f2"],
        ),
        layers={
            "relative": pd.DataFrame(
                [[0.5, 0.0], [0.0, 1.0], [0.4, 0.6]],
                index=["s1", "s2", "s3"],
                columns=["f1", "f2"],
            )
        },
        obsm={
            "pca": pd.DataFrame(
                [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
                index=["s1", "s2", "s3"],
                columns=["PC1", "PC2"],
            )
        },
    )
    destination = save_tdata(dense, tmp_path / "dense", backed=True)
    loaded = load_tdata(destination, backed=True)

    assert isinstance(loaded, ThetaData)
    assert not isinstance(loaded, SparseThetaData)
    assert loaded.is_backed
    assert any(isinstance(array, np.memmap) for array in loaded._backing_handles)
    np.testing.assert_allclose(loaded.X.to_numpy(), dense.X.to_numpy())
    np.testing.assert_allclose(
        loaded.layers["relative"].to_numpy(), dense.layers["relative"].to_numpy()
    )
    assert list(loaded.obsm["pca"].columns) == ["PC1", "PC2"]
    np.testing.assert_allclose(loaded.obsm["pca"].to_numpy(), dense.obsm["pca"].to_numpy())
    assert loaded.X.to_numpy(copy=False).flags.writeable is False
    assert [(start, end) for _, start, end in loaded.chunked_X(2)] == [(0, 2), (2, 3)]
    expected_alpha = alpha_diversity(dense, metric=["shannon", "observed"], inplace=False)
    chunked_alpha = alpha_diversity(
        loaded,
        metric=["shannon", "observed"],
        chunk_size=2,
        inplace=False,
    )
    pd.testing.assert_frame_equal(
        chunked_alpha, expected_alpha, check_exact=False, rtol=1e-12, atol=1e-12
    )
    expected_beta = beta_diversity(dense, metric="braycurtis", inplace=False)
    chunked_beta = beta_diversity(loaded, metric="braycurtis", chunk_size=1, inplace=False)
    pd.testing.assert_frame_equal(
        chunked_beta, expected_beta, check_exact=False, rtol=1e-12, atol=1e-12
    )

    with pytest.raises(ValidationError, match="read-only backed"):
        loaded.X = dense.X
    loaded.close()
    assert not loaded.is_backed
    with pytest.raises(ValidationError, match="ThetaData is closed"):
        loaded.get_matrix()

    plain = load_tdata(destination)
    assert isinstance(plain, ThetaData)
    assert not plain.is_backed
    plain.X.iloc[0, 0] = 9.0
    assert plain.X.iloc[0, 0] == 9.0


def test_sparse_backed_project_roundtrip_keeps_assay_mmaps(tmp_path) -> None:
    project = MuThetaData(assays={"taxonomy": _sparse_data()})
    destination = save_mtdata(project, tmp_path / "project", backed=True)

    loaded = load_mtdata(destination, backed=True)
    assay = loaded.assays["taxonomy"]
    assert isinstance(assay, SparseThetaData)
    assert assay.is_backed
    np.testing.assert_allclose(assay.to_scipy().toarray(), _sparse_data().to_scipy().toarray())
    assay.close()


def test_backed_project_maps_mixed_dense_and_sparse_assays(tmp_path) -> None:
    sparse_assay = _sparse_data()
    dense_assay = ThetaData(
        pd.DataFrame(
            [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]],
            index=sparse_assay.obs_names,
            columns=["score_a", "score_b"],
        ),
        assay_type="feature",
    )
    project = MuThetaData(assays={"taxonomy": sparse_assay, "scores": dense_assay})

    destination = save_mtdata(project, tmp_path / "mixed", backed=True)
    loaded = load_mtdata(destination, backed=True)

    assert loaded.assays["taxonomy"].is_backed
    assert isinstance(loaded.assays["scores"], ThetaData)
    assert not isinstance(loaded.assays["scores"], SparseThetaData)
    assert loaded.assays["scores"].is_backed
    pd.testing.assert_frame_equal(loaded.assays["scores"].X, dense_assay.X)
    loaded.assays["taxonomy"].close()
    loaded.assays["scores"].close()


def test_backed_project_context_closes_every_assay(tmp_path) -> None:
    project = MuThetaData(
        assays={
            "taxonomy": _sparse_data(),
            "scores": ThetaData(
                pd.DataFrame(
                    [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
                    index=["s1", "s2", "s3"],
                    columns=["a", "b"],
                )
            ),
        }
    )
    destination = save_mtdata(project, tmp_path / "lifecycle", backed=True)

    with load_mtdata(destination, backed=True) as loaded:
        assert loaded.is_backed
        assert all(assay.is_backed for assay in loaded.assays.values())
    assert not loaded.is_backed
    for assay in loaded.assays.values():
        with pytest.raises(ValidationError, match="closed"):
            assay.get_matrix()


@pytest.mark.skipif(not is_available("anndata"), reason="anndata not installed")
def test_anndata_bridge_roundtrips_native_sparse() -> None:
    tdata = _sparse_data()
    adata = to_anndata(tdata, sparse=True)
    assert sparse.isspmatrix_csr(adata.X)
    assert sparse.isspmatrix_csr(adata.layers["counts"])

    back = from_anndata(adata, sparse=True)
    assert isinstance(back, SparseThetaData)
    np.testing.assert_allclose(back.to_scipy().toarray(), tdata.to_scipy().toarray())
    assert list(back.obs_names) == list(tdata.obs_names)


@pytest.mark.skipif(not is_available("anndata"), reason="anndata not installed")
def test_h5ad_read_can_restore_native_sparse(tmp_path) -> None:
    path = write_h5ad(_sparse_data(), tmp_path / "sparse.h5ad", sparse=True)
    loaded = read_h5ad(path, sparse=True)
    assert isinstance(loaded, SparseThetaData)
    assert sparse.isspmatrix_csr(loaded.to_scipy())


@pytest.mark.skipif(not is_available("mudata"), reason="mudata not installed")
def test_mudata_bridge_preserves_sparse_modalities() -> None:
    project = MuThetaData(assays={"taxonomy": _sparse_data()})
    mdata = to_mudata(project, sparse=True)
    assert sparse.isspmatrix_csr(mdata.mod["taxonomy"].X)
    back = from_mudata(mdata, sparse=True)
    assert isinstance(back.assays["taxonomy"], SparseThetaData)
