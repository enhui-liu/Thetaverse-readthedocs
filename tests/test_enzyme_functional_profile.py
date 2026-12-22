"""Contract tests for explicit feature-to-function profile aggregation."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import SparseThetaData, ThetaData, ValidationError
from thetaverse.enzyme import functional_profile


@pytest.fixture
def genes() -> ThetaData:
    data = ThetaData(
        pd.DataFrame(
            [[2, 3, 5, 7], [1, 4, 2, 0]],
            index=["s1", "s2"],
            columns=["g1", "g2", "g3", "g4"],
        ),
        assay_type="gene",
    )
    data.layers["relative"] = data.X.div(data.X.sum(axis=1), axis=0)
    return data


def test_dict_mapping_aggregates_and_records_auditable_sources(genes: ThetaData) -> None:
    result = functional_profile(
        genes,
        {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"},
        inplace=False,
    )

    expected = pd.DataFrame([[5, 12], [5, 2]], index=["s1", "s2"], columns=["carbon", "nitrogen"])
    expected.index.name = "sample"
    expected.columns.name = "pathway"
    pd.testing.assert_frame_equal(result.X, expected)
    assert result.assay_type == "pathway"
    assert result.var.loc["carbon", "n_source_features"] == 2
    assert result.var.loc["carbon", "source_features"] == "g1,g2"
    assert result.uns["functional_profile"]["n_unmapped_features"] == 0
    assert len(result.uns["functional_profile"]["mapping_sha256"]) == 64
    assert result.uns["functional_profile"]["n_mapping_rows"] == 4
    reordered = functional_profile(
        genes,
        {"g4": "nitrogen", "g2": "carbon", "g1": "carbon", "g3": "nitrogen"},
        inplace=False,
    )
    assert (
        reordered.uns["functional_profile"]["mapping_sha256"]
        == result.uns["functional_profile"]["mapping_sha256"]
    )
    assert result.provenance[-1].operation == "tl.functional_profile"


def test_series_dataframe_and_layer_inputs_are_supported(genes: ThetaData) -> None:
    series = pd.Series(
        ["carbon", "carbon", "nitrogen", "nitrogen"],
        index=["g1", "g2", "g3", "g4"],
        name="pathway",
    )
    from_series = functional_profile(genes, series, layer="relative", agg="mean", inplace=False)
    assert from_series.X.loc["s1", "carbon"] == pytest.approx(2.5 / 17)

    table = pd.DataFrame({"gene_id": ["g1", "g2", "g3", "g4"], "module": ["m1", "m1", "m2", "m2"]})
    from_table = functional_profile(
        genes,
        table,
        feature_col="gene_id",
        category_col="module",
        agg="max",
        inplace=False,
    )
    assert from_table.X.loc["s1", "m1"] == 3
    assert from_table.X.loc["s2", "m2"] == 2
    assert from_table.var.index.name == "module"


@pytest.mark.parametrize("agg", ["sum", "mean", "max"])
def test_chunked_functional_profile_matches_whole_matrix(genes: ThetaData, agg: str) -> None:
    mapping = {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"}
    expected = functional_profile(genes, mapping, agg=agg, inplace=False)
    actual = functional_profile(genes, mapping, agg=agg, chunk_size=1, inplace=False)
    pd.testing.assert_frame_equal(actual.X, expected.X)
    pd.testing.assert_frame_equal(actual.var, expected.var)
    assert actual.uns["functional_profile"]["chunk_size"] == 1


def test_sparse_chunked_functional_profile_avoids_dense_boundary(
    genes: ThetaData, monkeypatch
) -> None:
    sparse = SparseThetaData(
        genes.X.to_numpy(),
        obs=genes.obs.copy(),
        var=genes.var.copy(),
        obs_names=genes.obs_names,
        var_names=genes.var_names,
        assay_type="gene",
    )
    mapping = {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"}
    expected = functional_profile(sparse.to_tdata(), mapping, chunk_size=2, inplace=False)

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked functional profile requested a dense sparse matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = functional_profile(sparse, mapping, chunk_size=2, inplace=False)
    pd.testing.assert_frame_equal(actual.X, expected.X)
    pd.testing.assert_frame_equal(actual.var, expected.var)


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_functional_profile_rejects_invalid_chunk_size(
    genes: ThetaData, chunk_size: object
) -> None:
    with pytest.raises(ValidationError, match="chunk_size"):
        functional_profile(
            genes,
            {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"},
            chunk_size=chunk_size,
            inplace=False,
        )


def test_unmapped_features_require_an_explicit_policy(genes: ThetaData) -> None:
    mapping = {"g1": "carbon", "g2": "carbon"}
    with pytest.raises(ValidationError, match="lack a functional mapping"):
        functional_profile(genes, mapping, inplace=False)

    dropped = functional_profile(genes, mapping, unmapped="drop", inplace=False)
    assert dropped.X.columns.tolist() == ["carbon"]
    assert dropped.uns["functional_profile"]["n_unmapped_features"] == 2

    assigned = functional_profile(genes, mapping, unmapped="unassigned", inplace=False)
    assert assigned.X.columns.tolist() == ["carbon", "Unassigned"]
    assert assigned.X.loc["s1", "Unassigned"] == 12
    assert assigned.var.loc["Unassigned", "n_source_features"] == 2


def test_inplace_attaches_a_real_functional_assay(genes: ThetaData) -> None:
    returned = functional_profile(
        genes,
        {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"},
    )
    assert returned is not genes
    assert genes.uns["functional_profile_assay"] is returned
    assert returned.X.shape == (2, 2)


def test_anndata_bridge_returns_a_new_functional_assay(genes: ThetaData) -> None:
    ad = pytest.importorskip("anndata")
    adata = ad.AnnData(genes.X.to_numpy(), obs=genes.obs.copy(), var=genes.var.copy())
    result = functional_profile(
        adata,
        {"g1": "carbon", "g2": "carbon", "g3": "nitrogen", "g4": "nitrogen"},
        inplace=False,
    )
    assert isinstance(result, ad.AnnData)
    assert result.shape == (2, 2)
    assert result.var_names.tolist() == ["carbon", "nitrogen"]


def test_invalid_mapping_or_threshold_is_rejected(genes: ThetaData) -> None:
    with pytest.raises(ValidationError, match="missing"):
        functional_profile(
            genes,
            {"g1": "a", "g2": None, "g3": "b", "g4": "b"},
            inplace=False,
        )

    # A valid mapping still rejects an impossible category threshold.
    with pytest.raises(ValidationError, match="No functional category"):
        functional_profile(
            genes,
            {"g1": "a", "g2": "a", "g3": "b", "g4": "b"},
            min_features=3,
            inplace=False,
        )

    bad = genes.copy()
    bad.X.iloc[0, 0] = -1
    with pytest.raises(ValidationError, match="non-negative"):
        functional_profile(bad, dict.fromkeys(bad.var_names, "a"), inplace=False)


def test_duplicate_source_mapping_and_colliding_unassigned_label_are_rejected(
    genes: ThetaData,
) -> None:
    duplicate = pd.DataFrame(
        {"feature": ["g1", "g1", "g2", "g3", "g4"], "pathway": ["a", "b", "a", "b", "b"]}
    )
    with pytest.raises(ValidationError, match="duplicate mapping"):
        functional_profile(genes, duplicate, inplace=False)

    non_scalar = pd.DataFrame(
        {
            "feature": ["g1", "g2", "g3", "g4"],
            "pathway": [["a"], "a", "b", "b"],
        }
    )
    with pytest.raises(ValidationError, match="scalar"):
        functional_profile(genes, non_scalar, inplace=False)

    with pytest.raises(ValidationError, match="collides"):
        functional_profile(
            genes,
            {"g1": "Unassigned"},
            unmapped="unassigned",
            unassigned_label="Unassigned",
            inplace=False,
        )

    with pytest.raises(ValidationError, match="positive integer"):
        functional_profile(
            genes,
            {"g1": "a", "g2": "a", "g3": "b", "g4": "b"},
            min_features="2",  # type: ignore[arg-type]
            inplace=False,
        )


def test_nonfinite_values_are_rejected(genes: ThetaData) -> None:
    bad = genes.copy()
    bad.X.iloc[0, 0] = np.nan
    with pytest.raises(ValidationError, match="finite"):
        functional_profile(bad, dict.fromkeys(bad.var_names, "a"), inplace=False)
