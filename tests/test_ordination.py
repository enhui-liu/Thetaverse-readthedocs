"""Tests for :mod:`thetaverse.ordination` — ordination (PCoA / PCA).

Values are pinned analytically wherever a closed form exists (ln 2 for an even
two-feature Shannon, 0.5 for its Simpson, 5.0 for a 3-4-5 Euclidean distance,
and so on) so that a subtly wrong implementation fails rather than passes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import pdist, squareform

from thetaverse.core import ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.diversity import beta_diversity
from thetaverse.ordination import pca, pcoa, pcoa_biplot
from thetaverse.pp import highly_variable_features

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def make_tdata(
    values: list[list[float]],
    *,
    obs: pd.DataFrame | None = None,
    var: pd.DataFrame | None = None,
    features: list[str] | None = None,
) -> ThetaData:
    """Build a ThetaData with deterministic s0..sN / f0..fM labels."""
    array = np.asarray(values, dtype=float)
    index = [f"s{i}" for i in range(array.shape[0])]
    columns = features or [f"f{j}" for j in range(array.shape[1])]
    frame = pd.DataFrame(array, index=index, columns=columns)
    return ThetaData(frame, obs=obs, var=var)


def separated_assay() -> ThetaData:
    """Two tight, far-apart clusters of six samples with a 'g' grouping."""
    low = np.full((6, 4), 1.0) + np.arange(24, dtype=float).reshape(6, 4) * 0.001
    high = np.full((6, 4), 100.0) + np.arange(24, dtype=float).reshape(6, 4) * 0.001
    frame = pd.DataFrame(
        np.vstack([low, high]),
        index=[f"s{i}" for i in range(12)],
        columns=list("abcd"),
    )
    obs = pd.DataFrame({"g": ["A"] * 6 + ["B"] * 6}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")
    return tdata


# ==========================================================================
# ordination — PCoA
# ==========================================================================


def euclidean_points_assay() -> ThetaData:
    """Five planar points whose Euclidean distances PCoA must reproduce exactly."""
    points = np.array([[0.0, 0.0], [3.0, 0.0], [0.0, 4.0], [3.0, 4.0], [1.0, 2.0]])
    frame = pd.DataFrame(points, index=[f"s{i}" for i in range(5)], columns=["x", "y"])
    tdata = ThetaData(frame)
    beta_diversity(tdata, metric="euclidean")
    return tdata


def test_pcoa_reproduces_the_original_pairwise_distances() -> None:
    """The defining property: PCoA of a Euclidean matrix recovers those distances."""
    tdata = euclidean_points_assay()
    coordinates = pcoa(tdata, distance_key="euclidean", n_components=2)

    recovered = squareform(pdist(coordinates.to_numpy()))
    original = tdata.obsp["euclidean"].to_numpy()
    np.testing.assert_allclose(recovered, original, atol=1e-8)


def test_pcoa_stores_coordinates_and_explained_variance() -> None:
    """Coordinates land in obsm and the variance proportions in uns."""
    tdata = euclidean_points_assay()
    result = pcoa(tdata, distance_key="euclidean", n_components=2)

    assert list(result.columns) == ["PCo1", "PCo2"]
    assert result.index.tolist() == [f"s{i}" for i in range(5)]
    pd.testing.assert_frame_equal(tdata.obsm["pcoa"], result)

    explained = tdata.uns["pcoa_variance"]
    assert list(explained.index) == ["PCo1", "PCo2"]
    assert explained.sum() <= 1.0 + 1e-12
    assert (explained >= 0).all()
    assert explained.iloc[0] >= explained.iloc[1]
    eigenvalues = tdata.uns["pcoa_eigenvalues"]
    assert list(eigenvalues.index) == ["PCo1", "PCo2"]
    assert (eigenvalues > 0).all()


def test_pcoa_explained_variance_matches_the_known_planar_spread() -> None:
    """For the 3x4 rectangle plus centre point, axis 1 explains 40/63 of the spread."""
    tdata = euclidean_points_assay()
    pcoa(tdata, distance_key="euclidean", n_components=2)
    explained = tdata.uns["pcoa_variance"]

    # Centroid is (1.4, 2.0); centred sums of squares are 16.0 along y and 9.2
    # along x. Those are the two eigenvalues, so the shares are 16/25.2 = 40/63
    # and 9.2/25.2 = 23/63. The configuration is exactly planar, so they sum to 1.
    assert explained.sum() == pytest.approx(1.0)
    assert explained["PCo1"] == pytest.approx(40.0 / 63.0)
    assert explained["PCo2"] == pytest.approx(23.0 / 63.0)


def test_pcoa_rejects_more_components_than_samples() -> None:
    """PCoA needs strictly more samples than requested axes."""
    tdata = make_tdata([[1.0, 0.0], [0.0, 1.0]])
    beta_diversity(tdata, metric="braycurtis")
    with pytest.raises(ValidationError, match="needs more than 2 samples"):
        pcoa(tdata, distance_key="braycurtis", n_components=2)


def test_pcoa_missing_distance_key_raises_keyerror_naming_available() -> None:
    """A missing obsp key is a KeyError that points at beta_diversity."""
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    beta_diversity(tdata, metric="braycurtis")
    with pytest.raises(KeyError, match="beta_diversity"):
        pcoa(tdata, distance_key="jaccard")


def test_pcoa_centres_its_coordinates() -> None:
    """Double-centring means the recovered configuration has a zero centroid."""
    tdata = euclidean_points_assay()
    coordinates = pcoa(tdata, distance_key="euclidean", n_components=2)
    np.testing.assert_allclose(coordinates.to_numpy().mean(axis=0), 0.0, atol=1e-10)


def relative_biplot_assay() -> ThetaData:
    table = pd.DataFrame(
        [
            [0.70, 0.20, 0.10],
            [0.60, 0.10, 0.30],
            [0.20, 0.70, 0.10],
            [0.10, 0.60, 0.30],
            [0.30, 0.20, 0.50],
        ],
        index=[f"s{i}" for i in range(5)],
        columns=["taxon_a", "taxon_b", "taxon_c"],
    )
    tdata = ThetaData(table, assay_type="taxonomy")
    beta_diversity(tdata, metric="euclidean")
    pcoa(tdata, distance_key="euclidean", n_components=2)
    return tdata


def test_pcoa_biplot_matches_the_legendre_projection_and_records_evidence() -> None:
    tdata = relative_biplot_assay()
    result = pcoa_biplot(tdata)

    coordinates = tdata.obsm["pcoa"].to_numpy(dtype=float)
    standardized = (coordinates - coordinates.mean(axis=0)) / coordinates.std(axis=0, ddof=1)
    covariance = tdata.X.to_numpy(dtype=float).T @ standardized / (tdata.n_obs - 1)
    eigenvalues = tdata.uns["pcoa_eigenvalues"].to_numpy(dtype=float)
    expected = np.sqrt(tdata.n_obs - 1) * covariance / np.sqrt(eigenvalues)[None, :]
    expected = pd.DataFrame(expected, index=tdata.var_names, columns=["PCo1", "PCo2"])

    pd.testing.assert_frame_equal(result, expected, rtol=1e-12, atol=1e-12)
    pd.testing.assert_frame_equal(tdata.varm["pcoa_biplot"], result)
    metadata = tdata.uns["pcoa_biplot_metadata"]
    assert metadata["method"] == "legendre_pcoa_biplot"
    assert metadata["relative_frequency_required"] is True
    assert metadata["sample_alignment"] == "exact"
    assert tdata.provenance[-1].operation == "tl.pcoa_biplot"


def test_pcoa_biplot_inplace_false_is_side_effect_free() -> None:
    tdata = relative_biplot_assay()
    result = pcoa_biplot(tdata, inplace=False)
    assert result.shape == (3, 2)
    assert "pcoa_biplot" not in tdata.varm
    assert "pcoa_biplot_metadata" not in tdata.uns
    assert all(record.operation != "tl.pcoa_biplot" for record in tdata.provenance)


def test_pcoa_biplot_rejects_counts_and_unverified_or_misaligned_pcoa() -> None:
    counts = euclidean_points_assay()
    pcoa(counts, distance_key="euclidean", n_components=2)
    with pytest.raises(ValidationError, match="relative-frequency table"):
        pcoa_biplot(counts)

    missing_eigenvalues = relative_biplot_assay()
    del missing_eigenvalues.uns["pcoa_eigenvalues"]
    with pytest.raises(KeyError, match="arbitrary embeddings"):
        pcoa_biplot(missing_eigenvalues)

    misaligned = relative_biplot_assay()
    misaligned.obsm["pcoa"].index = misaligned.obs_names[::-1]
    with pytest.raises(ValidationError, match="sample labels"):
        pcoa_biplot(misaligned)


def test_pcoa_biplot_matches_scikit_bio_when_available() -> None:
    skbio_ordination = pytest.importorskip("skbio.stats.ordination")
    tdata = relative_biplot_assay()
    result = pcoa_biplot(tdata, inplace=False)
    reference = skbio_ordination.OrdinationResults(
        short_method_name="PCoA",
        long_method_name="Principal Coordinate Analysis",
        eigvals=tdata.uns["pcoa_eigenvalues"].copy(),
        samples=tdata.obsm["pcoa"].copy(),
        proportion_explained=tdata.uns["pcoa_variance"].copy(),
    )
    expected = skbio_ordination.pcoa_biplot(reference, tdata.X.copy()).features
    pd.testing.assert_frame_equal(result, expected, rtol=1e-12, atol=1e-12)


# ==========================================================================
# ordination — PCA
# ==========================================================================


def test_pca_recovers_a_rank_one_structure() -> None:
    """Data lying on one line has all its variance on PC1 and none on PC2."""
    scores = np.arange(1.0, 11.0).reshape(10, 1)
    loading = np.array([[1.0, 2.0, -1.0, 0.5]])
    frame = pd.DataFrame(scores @ loading, index=[f"s{i}" for i in range(10)], columns=list("abcd"))
    tdata = ThetaData(frame)
    pca(tdata, n_components=2)

    explained = tdata.uns["pca_variance"]
    assert explained["PC1"] == pytest.approx(1.0, abs=1e-10)
    assert explained["PC2"] == pytest.approx(0.0, abs=1e-10)


def test_pca_coordinates_are_collinear_for_rank_one_data() -> None:
    """PC1 scores of rank-one data are an affine image of the generating scores."""
    scores = np.arange(1.0, 11.0).reshape(10, 1)
    loading = np.array([[1.0, 2.0, -1.0, 0.5]])
    frame = pd.DataFrame(scores @ loading, index=[f"s{i}" for i in range(10)], columns=list("abcd"))
    result = pca(ThetaData(frame), n_components=2, inplace=False)

    pc1 = result["PC1"].to_numpy()
    correlation = np.corrcoef(pc1, scores.ravel())[0, 1]
    assert abs(correlation) == pytest.approx(1.0, abs=1e-10)
    np.testing.assert_allclose(result["PC2"].to_numpy(), 0.0, atol=1e-8)


def test_pca_explained_variance_proportions_sum_to_at_most_one() -> None:
    """Proportions are shares of the total, so a truncated set cannot exceed 1."""
    rng = np.random.default_rng(0)
    frame = pd.DataFrame(
        rng.normal(size=(8, 5)), index=[f"s{i}" for i in range(8)], columns=list("abcde")
    )
    tdata = ThetaData(frame)
    pca(tdata, n_components=3)

    explained = tdata.uns["pca_variance"]
    assert 0.0 < explained.sum() <= 1.0 + 1e-12
    assert (explained.to_numpy()[:-1] >= explained.to_numpy()[1:] - 1e-12).all()


def test_pca_chunked_feature_pass_matches_default_svd() -> None:
    """Feature-block PCA keeps coordinates/loadings numerically equivalent."""
    rng = np.random.default_rng(42)
    frame = pd.DataFrame(
        rng.normal(size=(12, 11)),
        index=[f"s{i}" for i in range(12)],
        columns=[f"f{i}" for i in range(11)],
    )
    regular = ThetaData(frame)
    chunked = ThetaData(frame)
    pca(regular, n_components=5)
    pca(chunked, n_components=5, chunk_size=3)

    np.testing.assert_allclose(
        np.abs(regular.obsm["pca"].to_numpy()),
        np.abs(chunked.obsm["pca"].to_numpy()),
        atol=1e-9,
    )
    np.testing.assert_allclose(
        np.abs(regular.varm["pca_loadings"].to_numpy()),
        np.abs(chunked.varm["pca_loadings"].to_numpy()),
        atol=1e-9,
    )
    np.testing.assert_allclose(
        regular.uns["pca_variance"].to_numpy(),
        chunked.uns["pca_variance"].to_numpy(),
        atol=1e-12,
    )
    assert chunked.provenance[-1].parameters["chunk_size"] == 3


def test_pca_chunk_size_is_explicitly_validated() -> None:
    data = make_tdata([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        pca(data, chunk_size=0)
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        pca(data, chunk_size=True)


def test_pca_chunked_highly_variable_selection_keeps_excluded_loadings_missing() -> None:
    frame = pd.DataFrame(
        np.arange(48.0).reshape(8, 6),
        columns=[f"f{i}" for i in range(6)],
    )
    data = ThetaData(frame)
    data.var["selected"] = [True, False, True, False, True, False]
    pca(data, n_components=2, use_highly_variable=True, feature_key="selected", chunk_size=2)
    assert data.varm["pca_loadings"].loc[data.var["selected"]].notna().all().all()
    assert data.varm["pca_loadings"].loc[~data.var["selected"]].isna().all().all()


def test_pca_loadings_have_feature_by_component_shape() -> None:
    """Loadings are features x components, indexed by feature name."""
    rng = np.random.default_rng(1)
    frame = pd.DataFrame(
        rng.normal(size=(8, 5)), index=[f"s{i}" for i in range(8)], columns=list("abcde")
    )
    tdata = ThetaData(frame)
    pca(tdata, n_components=3)

    loadings = tdata.uns["pca_loadings"]
    pd.testing.assert_frame_equal(tdata.varm["pca_loadings"], loadings)
    assert loadings.shape == (5, 3)
    assert loadings.index.tolist() == list("abcde")
    assert loadings.columns.tolist() == ["PC1", "PC2", "PC3"]
    # SVD right-singular vectors are orthonormal.
    np.testing.assert_allclose(loadings.to_numpy().T @ loadings.to_numpy(), np.eye(3), atol=1e-10)


def test_pca_can_restrict_to_highly_variable_features() -> None:
    """PCA consumes the explicit ``var`` selection and reports selected loadings."""
    frame = pd.DataFrame(
        [
            [1.0, 0.0, 1.0, 10.0],
            [1.0, 0.0, 2.0, 0.0],
            [1.0, 0.0, 3.0, 10.0],
            [1.0, 0.0, 4.0, 0.0],
            [1.0, 0.0, 5.0, 10.0],
            [1.0, 0.0, 6.0, 0.0],
        ],
        columns=["stable", "absent", "trend", "alternating"],
    )
    data = highly_variable_features(ThetaData(frame), n_top_features=2)
    selected = data.var.index[data.var["highly_variable"]].tolist()

    result = pca(data, n_components=2, use_highly_variable=True)

    assert result.shape == (6, 2)
    assert data.uns["pca_loadings"].index.tolist() == selected
    assert data.varm["pca_loadings"].index.tolist() == list(data.var_names)
    assert data.varm["pca_loadings"].loc[selected].notna().all().all()
    assert data.varm["pca_loadings"].drop(index=selected).isna().all().all()
    assert data.provenance[-1].parameters["use_highly_variable"] is True
    assert data.provenance[-1].parameters["n_features_used"] == 2


def test_pca_rejects_missing_or_non_boolean_feature_annotation() -> None:
    data = make_tdata([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    with pytest.raises(ValidationError, match=r"Run pp\.highly_variable_features"):
        pca(data, use_highly_variable=True)
    data.var["selected"] = ["yes", "no"]
    with pytest.raises(ValidationError, match="must be boolean"):
        pca(data, use_highly_variable=True, feature_key="selected")


def test_pca_centering_removes_a_constant_offset() -> None:
    """With center=True, translating every sample leaves the coordinates unchanged."""
    rng = np.random.default_rng(2)
    base = rng.normal(size=(8, 4))
    index = [f"s{i}" for i in range(8)]
    first = pca(
        ThetaData(pd.DataFrame(base, index=index, columns=list("abcd"))),
        n_components=2,
        inplace=False,
    )
    shifted = pca(
        ThetaData(pd.DataFrame(base + 100.0, index=index, columns=list("abcd"))),
        n_components=2,
        inplace=False,
    )
    np.testing.assert_allclose(np.abs(first.to_numpy()), np.abs(shifted.to_numpy()), atol=1e-8)


def test_pca_rejects_too_many_components() -> None:
    """n_components cannot exceed min(n_samples, n_features)."""
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    with pytest.raises(ValidationError, match="the maximum is 2"):
        pca(tdata, n_components=3)
