"""Cross-assay Mantel / Procrustes / correlate_tdata."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse as scipy_sparse

from thetaverse.core import MuThetaData, SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.core.lazy import is_available
from thetaverse.integrate import correlate_tdata, mantel, procrustes


def _paired_assays(n: int = 12, seed: int = 0) -> tuple[ThetaData, ThetaData]:
    """Two assays over the same samples with related structure."""
    rng = np.random.default_rng(seed)
    base = rng.poisson(5, size=(n, 8)).astype(float) + 1.0
    noise = rng.normal(0, 0.5, size=base.shape)
    related = np.clip(base + noise, 0, None)

    samples = [f"s{i}" for i in range(n)]
    taxa = ThetaData(
        pd.DataFrame(base, index=samples, columns=[f"t{i}" for i in range(8)]),
        assay_type="taxonomy",
        name="taxonomy",
    )
    arg = ThetaData(
        pd.DataFrame(related, index=samples, columns=[f"a{i}" for i in range(8)]),
        assay_type="arg",
        name="arg",
    )
    return taxa, arg


def test_mantel_between_assays_returns_statistic() -> None:
    taxa, arg = _paired_assays()
    result = mantel(taxa, arg, permutations=49, seed=0)
    assert "statistic" in result.index
    assert "pvalue" in result.index
    assert result["n_samples"] == 12
    assert -1.0 <= result["statistic"] <= 1.0
    assert 0.0 <= result["pvalue"] <= 1.0


def test_mantel_via_project_names() -> None:
    taxa, arg = _paired_assays()
    mtdata = MuThetaData(assays={"taxonomy": taxa, "arg": arg}, name="demo")
    result = mantel(mtdata, left="taxonomy", right="arg", permutations=19, seed=1)
    assert result["n_samples"] == 12


def test_mantel_accepts_a_distinct_right_metric() -> None:
    taxa, arg = _paired_assays()
    arg.X = arg.X.mask(arg.X < 5.0, 0.0)
    result = mantel(
        taxa,
        arg,
        metric="braycurtis",
        right_metric="jaccard",
        permutations=0,
    )
    assert result["metric"] == "braycurtis"
    assert result["right_metric"] == "jaccard"


@pytest.mark.parametrize("metric", ["braycurtis", "aitchison"])
def test_mantel_sparse_inputs_keep_the_feature_table_out_of_dense_pandas(
    monkeypatch: pytest.MonkeyPatch,
    metric: str,
) -> None:
    """Cross-assay distances use the CSR path before producing sample distances."""
    taxa, arg = _paired_assays(n=5)
    sparse_taxa = SparseThetaData(
        scipy_sparse.csr_matrix(taxa.X.to_numpy()),
        obs=taxa.obs,
        var=taxa.var,
        obs_names=taxa.obs_names,
        var_names=taxa.var_names,
        assay_type=taxa.assay_type,
    )
    sparse_arg = SparseThetaData(
        scipy_sparse.csr_matrix(arg.X.to_numpy()),
        obs=arg.obs,
        var=arg.var,
        obs_names=arg.obs_names,
        var_names=arg.var_names,
        assay_type=arg.assay_type,
    )

    def no_dense_boundary(*_args: object, **_kwargs: object) -> pd.DataFrame:
        raise AssertionError("sparse Mantel unexpectedly called get_matrix()")

    monkeypatch.setattr(SparseThetaData, "get_matrix", no_dense_boundary)
    result = mantel(sparse_taxa, sparse_arg, metric=metric, permutations=0)

    assert result["n_samples"] == 5
    assert np.isfinite(float(result["statistic"]))


def test_mantel_requires_shared_samples() -> None:
    taxa, arg = _paired_assays(n=4)
    arg_renamed = ThetaData(
        arg.X.set_axis([f"x{i}" for i in range(4)], axis=0),
        assay_type="arg",
    )
    with pytest.raises(Exception, match="shared samples"):
        mantel(taxa, arg_renamed, permutations=0)


def test_procrustes_between_assays() -> None:
    taxa, arg = _paired_assays()
    result = procrustes(taxa, arg, permutations=49, seed=0, n_components=2)
    assert "disparity" in result.index
    assert "statistic" in result.index
    assert result["n_samples"] == 12
    assert result["disparity"] >= 0.0


def test_correlate_tdata_stores_uns_and_provenance() -> None:
    taxa, arg = _paired_assays()
    mtdata = MuThetaData(assays={"taxonomy": taxa, "arg": arg}, name="demo")
    result = correlate_tdata(mtdata, "taxonomy", "arg", method="mantel", permutations=29, seed=0)
    assert result["left"] == "taxonomy"
    assert "assay_association" in mtdata.uns
    table = mtdata.uns["assay_association"]
    assert isinstance(table, pd.DataFrame)
    assert "tl.correlate_tdata" in mtdata.provenance.operations()


def test_correlate_tdata_procrustes_method() -> None:
    taxa, arg = _paired_assays()
    mtdata = MuThetaData(assays={"taxonomy": taxa, "arg": arg})
    result = correlate_tdata(
        mtdata, "taxonomy", "arg", method="procrustes", permutations=19, seed=2
    )
    assert result["test"] == "procrustes"
    assert "disparity" in result.index


def test_correlate_tdata_rejects_an_unknown_method() -> None:
    taxa, arg = _paired_assays()
    mtdata = MuThetaData(assays={"taxonomy": taxa, "arg": arg})
    with pytest.raises(ValidationError, match="method must be"):
        correlate_tdata(mtdata, "taxonomy", "arg", method="mentel")  # type: ignore[arg-type]


@pytest.mark.skipif(not is_available("mudata"), reason="mudata not installed")
def test_correlate_tdata_on_mudata() -> None:
    from thetaverse.io import to_mudata

    taxa, arg = _paired_assays()
    mtdata = MuThetaData(assays={"taxonomy": taxa, "arg": arg}, name="demo")
    mdata = to_mudata(mtdata)
    result = correlate_tdata(mdata, "taxonomy", "arg", method="mantel", permutations=19, seed=0)
    assert result["n_samples"] == 12
    assert "assay_association" in mdata.uns
