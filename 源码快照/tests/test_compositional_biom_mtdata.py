"""CoDA helpers, BIOM JSON round-trip, project-level multi-assay."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from thetaverse import diversity, integrate, io, pp
from thetaverse.core import SparseThetaData, ThetaData, ValidationError
from thetaverse.datasets import toy_mtdata, toy_taxonomy
from thetaverse.integrate._muthetadata import default_beta_metric


def test_multiplicative_replacement_removes_zeros() -> None:
    tdata = toy_taxonomy(n_samples=8, n_features=12, seed=7)
    # Force some zeros
    tdata.X.iloc[0, 0] = 0.0
    out = pp.multiplicative_replacement(tdata, copy=True)
    assert (out.X.to_numpy() > 0).all()
    assert np.allclose(out.X.sum(axis=1), 1.0)


def test_ilr_shape() -> None:
    tdata = toy_taxonomy(n_samples=6, n_features=8, seed=8)
    closed = pp.multiplicative_replacement(tdata)
    transformed = pp.ilr(closed, copy=True)
    # n-1 balances for n features under full SBP (at least 1)
    assert transformed.n_vars == tdata.n_vars - 1
    assert transformed.n_obs == tdata.n_obs
    assert transformed.uns["ilr_source_features"] == list(closed.var_names)
    assert "counts" not in transformed.layers  # feature axis changed from n to n-1


def test_ilr_accepts_custom_orthonormal_sbp_and_records_membership() -> None:
    table = pd.DataFrame(
        [[1.0, 2.0, 4.0, 8.0], [8.0, 4.0, 2.0, 1.0]],
        index=["s1", "s2"],
        columns=["butyrate", "acetate", "lactate", "succinate"],
    )
    sbp = [
        [1, 1, -1, -1],  # short-chain fatty acids vs. organic acids
        [1, -1, 0, 0],
        [0, 0, 1, -1],
    ]
    transformed = pp.ilr(ThetaData(table), sbp=sbp)

    assert transformed.var_names.tolist() == ["ilr1", "ilr2", "ilr3"]
    assert transformed.uns["ilr_sbp"] == sbp
    assert transformed.var.loc["ilr1", "positive"] == "butyrate;acetate"
    assert transformed.var.loc["ilr1", "negative"] == "lactate;succinate"
    assert transformed.var.loc["ilr2", "positive_count"] == 1
    assert transformed.provenance[-1].parameters["custom_sbp"] is True
    clr = pp.clr(ThetaData(table), pseudocount=0.0)
    np.testing.assert_allclose(
        np.linalg.norm(transformed.X.iloc[0].to_numpy() - transformed.X.iloc[1].to_numpy()),
        np.linalg.norm(clr.X.iloc[0].to_numpy() - clr.X.iloc[1].to_numpy()),
        rtol=1e-12,
        atol=1e-12,
    )


def test_ilr_custom_sbp_roundtrips_through_native_storage(tmp_path: Path) -> None:
    source = ThetaData(pd.DataFrame([[1.0, 2.0, 4.0, 8.0]], columns=list("abcd"), index=["s1"]))
    sbp = [[1, 1, -1, -1], [1, -1, 0, 0], [0, 0, 1, -1]]
    transformed = pp.ilr(source, sbp=sbp)
    path = io.save_tdata(transformed, tmp_path / "ilr")
    reloaded = io.load_tdata(path)

    assert reloaded.uns["ilr_sbp"] == sbp
    pd.testing.assert_frame_equal(reloaded.var, transformed.var)
    pd.testing.assert_frame_equal(reloaded.layers["ilr"], transformed.layers["ilr"])


@pytest.mark.parametrize("sbp", [None, [[1, 1, -1, -1], [1, -1, 0, 0], [0, 0, 1, -1]]])
def test_ilr_feature_chunked_matches_whole_matrix(sbp) -> None:
    """Feature-window ILR preserves coordinates, SBP and balance metadata."""
    table = pd.DataFrame(
        [[1.0, 2.0, 4.0, 8.0], [8.0, 4.0, 2.0, 1.0]],
        index=["s1", "s2"],
        columns=["a", "b", "c", "d"],
    )
    source = ThetaData(table)
    whole = pp.ilr(source, sbp=sbp)
    chunked = pp.ilr(source, sbp=sbp, chunk_size=2)
    np.testing.assert_allclose(chunked.X.to_numpy(), whole.X.to_numpy(), rtol=1e-12, atol=1e-12)
    pd.testing.assert_frame_equal(chunked.var, whole.var)
    assert chunked.uns["ilr_sbp"] == whole.uns["ilr_sbp"]
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


def test_ilr_feature_chunked_rejects_invalid_size() -> None:
    """ILR validates a feature window before copying the source object."""
    source = ThetaData(pd.DataFrame([[1.0, 2.0]], columns=["a", "b"]))
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        pp.ilr(source, chunk_size=0)


def test_ilr_feature_chunked_sparse_avoids_dense_accessor(monkeypatch) -> None:
    """Chunked ILR reads CSR feature blocks without calling get_matrix."""
    sparse_source = SparseThetaData(
        [[1.0, 2.0, 4.0, 8.0], [8.0, 4.0, 2.0, 1.0]],
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c", "d"],
    )

    def fail_dense_accessor(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked ILR requested a dense accessor")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_accessor)
    result = pp.ilr(sparse_source, chunk_size=2)
    assert result.shape == (2, 3)
    assert result.provenance[-1].parameters["chunk_size"] == 2


@pytest.mark.parametrize(
    "sbp, message",
    [
        ([[1, -1], [1, -1]], "shape"),
        ([[1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, -1]], "at least one"),
        ([[1, 1, -1, -1], [1, -1, 0, 0], [1, -1, 0, 0]], "orthonormal"),
        ([[1, 1, 2, -1], [1, -1, 0, 0], [0, 0, 1, -1]], "only -1"),
    ],
)
def test_ilr_rejects_invalid_custom_sbp(sbp: list[list[int]], message: str) -> None:
    table = pd.DataFrame([[1.0, 2.0, 4.0, 8.0]], columns=list("abcd"))
    with pytest.raises(ValidationError, match=message):
        pp.ilr(ThetaData(table), sbp=sbp)


def test_rclr_matches_scikit_bio_and_preserves_zero_mask() -> None:
    backend = pytest.importorskip("skbio.stats.composition")
    table = pd.DataFrame(
        [[1.0, 0.0, 3.0], [2.0, 2.0, 0.0]],
        index=["s1", "s2"],
        columns=["a", "b", "c"],
    )
    data = ThetaData(table)
    observed = pp.rclr(data)
    expected = backend.rclr(table.to_numpy(), axis=1)
    np.testing.assert_allclose(
        observed.X.to_numpy(), expected, equal_nan=True, rtol=1e-12, atol=1e-12
    )
    assert np.isnan(observed.X.loc["s1", "b"])
    assert observed.X.loc["s1", "a"] == pytest.approx(-observed.X.loc["s1", "c"])
    assert "counts" in observed.layers
    assert observed.provenance[-1].operation == "pp.rclr"
    assert observed.provenance[-1].parameters["zero_as_nan"] is True


def test_rclr_feature_chunked_matches_scikit_bio() -> None:
    """Feature-window rCLR preserves scikit-bio values and NaN masks."""
    backend = pytest.importorskip("skbio.stats.composition")
    table = pd.DataFrame(
        [[1.0, 0.0, 3.0, np.nan], [2.0, 2.0, 0.0, 4.0]],
        index=["s1", "s2"],
        columns=["a", "b", "c", "d"],
    )
    observed = pp.rclr(ThetaData(table), chunk_size=2)
    expected = backend.rclr(table.to_numpy(), axis=1)
    np.testing.assert_allclose(
        observed.X.to_numpy(), expected, equal_nan=True, rtol=1e-12, atol=1e-12
    )
    assert observed.provenance[-1].parameters["chunk_size"] == 2


def test_rclr_feature_chunked_rejects_invalid_size() -> None:
    """rCLR rejects non-positive feature windows before executing the backend."""
    pytest.importorskip("skbio.stats.composition")
    data = ThetaData(pd.DataFrame([[1.0, 2.0]], columns=["a", "b"]))
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        pp.rclr(data, chunk_size=0)


def test_rclr_feature_chunked_preserves_all_missing_rows() -> None:
    """Rows containing only missing/zero entries follow scikit-bio's NaN policy."""
    backend = pytest.importorskip("skbio.stats.composition")
    table = pd.DataFrame([[np.nan, np.nan, 0.0], [1.0, 0.0, np.nan]])
    observed = pp.rclr(ThetaData(table), chunk_size=2)
    # thetaverse accepts all-missing rows, so the parity baseline is computed
    # with the backend's input validation switched off (0.7.4 rejects them).
    with np.errstate(invalid="ignore", divide="ignore"):
        expected = backend.rclr(table.to_numpy(), axis=1, validate=False)
    np.testing.assert_allclose(
        observed.X.to_numpy(), expected, equal_nan=True, rtol=1e-12, atol=1e-12
    )


def test_rclr_accepts_missing_values_but_rejects_negative_and_all_zero() -> None:
    pytest.importorskip("skbio.stats.composition")
    table = pd.DataFrame([[1.0, np.nan, 3.0]], columns=["a", "b", "c"], index=["s1"])
    observed = pp.rclr(ThetaData(table))
    assert np.isnan(observed.X.loc["s1", "b"])
    with pytest.raises(ValidationError, match="non-negative"):
        pp.rclr(ThetaData(pd.DataFrame([[1.0, -1.0]], columns=["a", "b"])))
    with pytest.raises(ValidationError, match="all zeros"):
        pp.rclr(ThetaData(pd.DataFrame([[0.0, 0.0]], columns=["a", "b"])))


def test_rclr_materialises_sparse_input_and_rejects_in_place() -> None:
    pytest.importorskip("skbio.stats.composition")
    sparse_data = SparseThetaData(
        [[1.0, 0.0, 3.0], [0.0, 2.0, 2.0]],
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c"],
    )
    observed = pp.rclr(sparse_data, copy=True)
    assert isinstance(observed, ThetaData)
    assert not isinstance(observed, SparseThetaData)
    assert np.isnan(observed.X.loc["s1", "b"])
    with pytest.raises(ValidationError, match="cannot mutate SparseThetaData"):
        pp.rclr(sparse_data, copy=False)


def test_rclr_feature_chunked_sparse_matches_backend() -> None:
    """Sparse input still materialises a dense NaN mask under chunked execution."""
    backend = pytest.importorskip("skbio.stats.composition")
    sparse_data = SparseThetaData(
        [[1.0, 0.0, 3.0], [0.0, 2.0, 2.0]],
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c"],
    )
    observed = pp.rclr(sparse_data, chunk_size=2)
    expected = backend.rclr(sparse_data.to_tdata().X.to_numpy(), axis=1)
    assert isinstance(observed, ThetaData)
    np.testing.assert_allclose(
        observed.X.to_numpy(), expected, equal_nan=True, rtol=1e-12, atol=1e-12
    )


def test_rclr_reports_missing_backend(monkeypatch: pytest.MonkeyPatch) -> None:
    import importlib

    module = importlib.import_module("thetaverse.pp._compositional")

    class Backend:
        pass

    monkeypatch.setattr(module, "require", lambda *args, **kwargs: Backend())
    data = ThetaData(pd.DataFrame([[1.0, 2.0]], columns=["a", "b"]))
    with pytest.raises(ValidationError, match="does not expose rclr"):
        module.rclr(data, copy=False)


def test_biom_json_roundtrip(tmp_path: Path) -> None:
    tdata = toy_taxonomy(n_samples=5, n_features=6, seed=9)
    path = tmp_path / "table.biom.json"
    io.write_biom(tdata, path, format="json")
    back = io.read_biom(path, assay_type="taxonomy")
    assert back.shape == tdata.shape
    assert np.allclose(back.X.values, tdata.X.values)
    assert back.assay_type == "taxonomy"


def test_biom_json_sparse_roundtrip_preserves_csr(tmp_path: Path) -> None:
    from thetaverse.core import SparseThetaData

    tdata = toy_taxonomy(n_samples=5, n_features=6, seed=9)
    path = tmp_path / "table.biom.json"
    io.write_biom(tdata, path, format="json")
    back = io.read_biom(path, assay_type="taxonomy", sparse=True)
    assert isinstance(back, SparseThetaData)
    assert back.shape == tdata.shape
    assert np.allclose(back.to_scipy().toarray(), tdata.X.values)
    assert back.obs_names.equals(tdata.obs_names)
    assert back.var_names.equals(tdata.var_names)


def test_biom_hdf5_sparse_roundtrip_avoids_dense_boundary(tmp_path: Path) -> None:
    from thetaverse.core import SparseThetaData

    source = SparseThetaData(
        [[1.0, 0.0, 2.0], [0.0, 3.0, 0.0]],
        obs_names=["s1", "s2"],
        var_names=["f1", "f2", "f3"],
    )
    path = tmp_path / "table.biom"
    io.write_biom(source, path, format="hdf5")
    back = io.read_biom(path, sparse=True)

    assert isinstance(back, SparseThetaData)
    assert np.array_equal(back.to_scipy().toarray(), source.to_scipy().toarray())


def test_mtdata_summary_and_associate() -> None:
    mtdata = toy_mtdata(n_samples=12, seed=10)
    summary = integrate.mtdata_summary(mtdata)
    assert set(summary.index) >= {"taxonomy", "arg"}
    assert "default_beta" in summary.columns

    # Need positive shared structure for mantel
    for tdata in mtdata.assays.values():
        pp.relative_abundance(tdata, copy=False)
        metric = default_beta_metric(tdata.assay_type)
        diversity.beta_diversity(tdata, metric=metric, inplace=True)

    frame = integrate.associate_all(mtdata, method="mantel", inplace=True)
    assert len(frame) >= 1
    pair = frame.query("assay_a == 'taxonomy' and assay_b == 'arg'").iloc[0]
    assert pair["metric"] == "braycurtis"
    assert pair["right_metric"] == "jaccard"
    assert "assay_association" in mtdata.uns or any(k for k in mtdata.uns if "associat" in k)


def test_associate_all_non_inplace_isolates_auto_distances() -> None:
    """Automatic Mantel distances must not leak into a non-mutating call."""
    mtdata = toy_mtdata(n_samples=6, seed=12)
    assert all(not assay.obsp for assay in mtdata.assays.values())

    result = integrate.associate_all(mtdata, method="mantel", inplace=False)

    assert not result.empty
    assert all(not assay.obsp for assay in mtdata.assays.values())
    assert not mtdata.uns


def test_pl_plotting_aliases() -> None:
    from thetaverse import pl

    assert callable(pl.ordination)
    assert callable(pl.alpha_diversity)


def test_read_mtdata_empty(tmp_path: Path) -> None:
    mtdata = io.read_mtdata(tmp_path)
    assert len(mtdata.assays) == 0
