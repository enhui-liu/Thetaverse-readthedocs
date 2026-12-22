"""Independent numerical references on declared constructed inputs.

Passing these cases establishes only the listed numerical contracts. It is not
biological validation, not universal vegan parity, and not a workflow benchmark.
"""

import importlib
import os
from itertools import permutations

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from scipy.linalg import svd
from scipy.spatial.distance import pdist, squareform

import thetaverse as tv
from thetaverse.core import SparseThetaData, ThetaData

VALUES = np.array([[1, 4, 0], [2, 0, 1], [3, 3, 2], [8, 0, 4], [7, 1, 2], [9, 2, 3]], dtype=float)


def data(*, sparse_input=False):
    ids = pd.Index([f"s{i}" for i in range(6)])
    obs = pd.DataFrame({"group": ["a"] * 3 + ["b"] * 3}, index=ids)
    kwargs = {
        "obs": obs,
        "entity_type": "Sample",
        "measurement_type": "count",
        "unit": "read_count",
    }
    if sparse_input:
        from scipy import sparse

        return SparseThetaData(
            sparse.csr_matrix(VALUES), obs_names=ids, var_names=["f0", "f1", "f2"], **kwargs
        )
    return ThetaData(pd.DataFrame(VALUES, index=ids, columns=["f0", "f1", "f2"]), **kwargs)


@pytest.mark.parametrize("method", ["wilcoxon", "welch", "ttest", "kruskal"])
@pytest.mark.parametrize("sparse_input,chunk_size", [(False, None), (False, 2), (True, 2)])
def test_differential_reference_and_effect_intervals(
    method, sparse_input, chunk_size, record_property
):
    obj = data(sparse_input=sparse_input)
    out = tv.stats.differential_abundance(
        obj,
        group_key="group",
        group_a="a",
        group_b="b",
        method=method,
        min_group_size=2,
        chunk_size=chunk_size,
        inplace=False,
    ).set_index("feature")
    observed = []
    expected = []
    for i in range(3):
        a, b = VALUES[:3, i], VALUES[3:, i]
        reference = (
            stats.mannwhitneyu(a, b, alternative="two-sided")
            if method == "wilcoxon"
            else stats.kruskal(a, b)
            if method == "kruskal"
            else stats.ttest_ind(a, b, equal_var=method == "ttest")
        )
        row = out.loc[f"f{i}"]
        observed.extend([row.statistic, row.pvalue])
        expected.extend([reference.statistic, reference.pvalue])
        if method in {"welch", "ttest"}:
            ci = reference.confidence_interval()
            np.testing.assert_allclose(
                [row.ci_low, row.ci_high], [ci.low, ci.high], rtol=1e-12, atol=1e-12
            )
            assert row.mean_difference == pytest.approx(a.mean() - b.mean())
    np.testing.assert_allclose(observed, expected, rtol=1e-12, atol=1e-12)
    record_property("max_abs_error", float(np.max(np.abs(np.array(observed) - expected))))


@pytest.mark.parametrize("metric", ["braycurtis", "jaccard", "euclidean", "canberra", "cosine"])
@pytest.mark.parametrize("sparse_input", [False, True])
def test_beta_reference_scipy(metric, sparse_input, record_property):
    values = VALUES > 0 if metric == "jaccard" else VALUES
    reference = squareform(pdist(values, metric=metric))
    actual = tv.stats.beta_diversity(
        data(sparse_input=sparse_input), metric=metric, inplace=False
    ).to_numpy()
    np.testing.assert_allclose(actual, reference, rtol=1e-12, atol=1e-12)
    record_property("max_abs_error", float(np.max(np.abs(actual - reference))))


def test_enrichment_reference_fisher_and_explicit_background(record_property):
    obj = data()
    obj.var["category"] = ["A", "A", "B"]
    actual = tv.function.enrichment(
        obj, ["f0"], category_key="category", background=["f0", "f1", "f2"], min_category_size=1
    ).set_index("category")
    reference = stats.fisher_exact([[1, 0], [1, 1]], alternative="greater")
    assert actual.loc["A", "pvalue"] == pytest.approx(reference.pvalue, abs=1e-14)
    record_property("max_abs_error", abs(actual.loc["A", "pvalue"] - reference.pvalue))


@pytest.mark.parametrize("sparse_input,chunk_size", [(False, None), (False, 2), (True, None)])
def test_pca_geometry_reference_scipy_svd(sparse_input, chunk_size, record_property):
    obj = data(sparse_input=sparse_input)
    actual = tv.stats.pca(
        obj, n_components=2, chunk_size=chunk_size, accelerator="cpu", inplace=False
    ).to_numpy()
    centered = VALUES - VALUES.mean(axis=0)
    u, s, _ = svd(centered, full_matrices=False)
    expected = u[:, :2] * s[:2]
    np.testing.assert_allclose(actual @ actual.T, expected @ expected.T, rtol=1e-9, atol=1e-9)
    record_property(
        "max_abs_gram_error", float(np.max(np.abs(actual @ actual.T - expected @ expected.T)))
    )


@pytest.mark.parametrize("sparse_input", [False, True])
def test_clr_aitchison_and_clr_welch_reference(sparse_input, record_property):
    obj = data(sparse_input=sparse_input)
    transformed = tv.pp.clr(obj, pseudocount=0.5)
    log = np.log(VALUES + 0.5)
    expected = log - log.mean(axis=1, keepdims=True)
    actual = transformed.layers["clr"]
    actual = actual.to_numpy() if isinstance(actual, pd.DataFrame) else actual.toarray()
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-12)
    distance = tv.stats.beta_diversity(obj, metric="aitchison", inplace=False)
    # This fixture's auto pseudocount is min positive / 2 = 0.5.
    np.testing.assert_allclose(distance, squareform(pdist(expected)), atol=1e-12, rtol=1e-12)
    result = tv.stats.differential_abundance(
        obj,
        group_key="group",
        group_a="a",
        group_b="b",
        method="clr_welch",
        pseudocount=0.5,
        min_group_size=2,
        inplace=False,
    ).set_index("feature")
    for i in range(3):
        ref = stats.ttest_ind(expected[:3, i], expected[3:, i], equal_var=False)
        assert result.loc[f"f{i}", "pvalue"] == pytest.approx(ref.pvalue, abs=1e-12)
        assert result.loc[f"f{i}", "clr_mean_difference"] == pytest.approx(
            expected[:3, i].mean() - expected[3:, i].mean()
        )
    record_property("max_abs_clr_error", float(np.max(np.abs(actual - expected))))


def test_constructed_null_pilot_does_not_claim_biological_calibration(record_property):
    rng = np.random.default_rng(337)
    trials, features = 100, 20
    raw_false = 0
    any_bh_false = 0
    for _ in range(trials):
        values = rng.normal(size=(24, features))
        ids = pd.Index([f"s{i}" for i in range(24)])
        obj = ThetaData(
            pd.DataFrame(values, index=ids),
            obs=pd.DataFrame({"group": ["a"] * 12 + ["b"] * 12}, index=ids),
            entity_type="Sample",
            measurement_type="constructed_gaussian_null",
            unit="dimensionless",
        )
        out = tv.stats.differential_abundance(
            obj, group_key="group", method="welch", group_a="a", group_b="b", inplace=False
        )
        raw_false += int((out.pvalue < 0.05).sum())
        any_bh_false += bool(out.significant.any())
    raw_rate = raw_false / (trials * features)
    # A deterministic software pilot under an independent Gaussian global
    # null; these bounds do not validate microbiome compositional FDR.
    assert 0.02 < raw_rate < 0.08
    assert any_bh_false / trials < 0.12
    interval = stats.binomtest(any_bh_false, trials).proportion_ci()
    record_property("raw_false_positive_rate", raw_rate)
    record_property("global_null_any_BH_rejection_rate", any_bh_false / trials)
    record_property("global_null_95pct_interval_low", float(interval.low))
    record_property("global_null_95pct_interval_high", float(interval.high))


def skbio():
    if os.environ.get("THETAVERSE_REQUIRE_REFERENCE") == "1":
        return importlib.import_module("skbio")
    return pytest.importorskip("skbio", reason="independent scikit-bio reference extra is required")


@pytest.mark.parametrize(
    "metric,reference_name",
    [
        ("shannon", "shannon"),
        ("simpson", "simpson"),
        ("invsimpson", "inv_simpson"),
        ("observed", "observed_features"),
        ("pielou", "pielou_e"),
        ("chao1", "chao1"),
    ],
)
@pytest.mark.parametrize("sparse_input", [False, True])
def test_alpha_reference_skbio(metric, reference_name, sparse_input, record_property):
    skbio()
    from skbio.diversity import alpha

    fn = getattr(alpha, reference_name)
    kwargs = {"bias_corrected": False} if metric == "chao1" else {}
    expected = np.array([fn(row, **kwargs) for row in VALUES])
    actual = tv.stats.alpha_diversity(
        data(sparse_input=sparse_input), metric=metric, inplace=False
    )[metric].to_numpy()
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
    record_property("max_abs_error", float(np.max(np.abs(actual - expected))))


def test_pcoa_reference_geometry_skbio(record_property):
    skbio()
    from skbio import DistanceMatrix
    from skbio.stats.ordination import pcoa

    obj = data()
    distance = tv.stats.beta_diversity(obj, metric="euclidean")
    actual = tv.stats.pcoa(obj, distance_key="euclidean", n_components=3, inplace=False).to_numpy()
    expected = (
        pcoa(DistanceMatrix(distance.to_numpy(), ids=list(distance.index)))
        .samples.iloc[:, :3]
        .to_numpy()
    )
    # Eigenvector signs and bases within tied eigenspaces are not identifiable.
    np.testing.assert_allclose(actual @ actual.T, expected @ expected.T, rtol=1e-10, atol=1e-10)
    record_property(
        "max_abs_gram_error", float(np.max(np.abs(actual @ actual.T - expected @ expected.T)))
    )


@pytest.mark.parametrize(
    "method,test",
    [("permanova", None), ("anosim", None), ("permdisp", "centroid"), ("permdisp", "median")],
)
def test_group_statistic_and_shared_null_reference_skbio(method, test, record_property):
    skbio()
    from skbio import DistanceMatrix
    from skbio.stats import distance as reference

    obj = data()
    distance = tv.stats.beta_diversity(obj, metric="euclidean")
    dm = DistanceMatrix(distance.to_numpy(), ids=list(distance.index))
    labels = np.array([0, 0, 0, 1, 1, 1])
    fn = getattr(reference, method)
    kwargs = {"test": test} if test else {}
    if method == "permdisp":
        # scikit-bio 0.7.0 gave permdisp a ``dimensions`` parameter defaulting
        # to 10, which no longer fits small fixtures; the pre-0.7 default was
        # every dimension. Ask for the full space explicitly so the reference
        # geometry matches what ThetaVerse computes, under either spelling.
        import inspect

        parameters = inspect.signature(fn).parameters
        dimension_arg = "dimensions" if "dimensions" in parameters else "number_of_dimensions"
        kwargs[dimension_arg] = 0
    expected = fn(dm, labels, permutations=0, **kwargs)["test statistic"]
    call_kwargs = {"test": test} if test else {}
    observed = getattr(tv.stats, method)(
        obj,
        group_key="group",
        distance_key="euclidean",
        permutations=0,
        inplace=False,
        **call_kwargs,
    )
    # scikit-bio 0.7.0 geomedian_axis_one has eps=1e-7; median geometry
    # therefore has a separate, documented propagated numerical tolerance.
    tolerance = 1e-6 if test == "median" else 1e-9
    assert observed.test_statistic == pytest.approx(expected, rel=tolerance, abs=tolerance)
    assert np.isnan(observed.pvalue)
    # Evaluate the same seeded label draws with the independent reference.
    rng = np.random.default_rng(17)
    working = labels.copy()
    null = []
    for _ in range(19):
        rng.shuffle(working)
        null.append(fn(dm, working, permutations=0, **kwargs)["test statistic"])
    threshold = expected - (
        tolerance if test == "median" else 100 * np.finfo(float).eps * abs(expected)
    )
    p = (sum(value >= threshold for value in null) + 1) / 20
    actual = getattr(tv.stats, method)(
        obj,
        group_key="group",
        distance_key="euclidean",
        permutations=19,
        seed=17,
        inplace=False,
        **call_kwargs,
    )
    assert actual.pvalue == pytest.approx(p, abs=1e-14)
    record_property("statistic_abs_error", abs(actual.test_statistic - expected))
    record_property("pvalue_abs_error", abs(actual.pvalue - p))
    record_property("reference_tolerance", tolerance)


@pytest.mark.parametrize("method", ["pearson", "spearman"])
def test_mantel_reference_with_all_sample_permutations(method, record_property):
    skbio()
    from skbio import DistanceMatrix
    from skbio.stats.distance import mantel

    obj = data()
    other = data()
    other.X.iloc[:, :] = VALUES[:, [2, 0, 1]] * np.array([2, 3, 1])
    da = tv.stats.beta_diversity(obj, metric="euclidean")
    db = tv.stats.beta_diversity(other, metric="euclidean")
    expected = mantel(
        DistanceMatrix(da.to_numpy()), DistanceMatrix(db.to_numpy()), method=method, permutations=0
    )[0]
    observed = tv.stats.mantel(
        obj, other, key="euclidean", method=method, compute=False, permutations=0
    )
    assert observed.statistic == pytest.approx(expected, abs=1e-12)
    # Explicit exhaustive 6! space documents the reference null, without
    # claiming a Monte Carlo run has the same p as exhaustive enumeration.
    upper = np.triu_indices(6, 1)
    corr = stats.pearsonr if method == "pearson" else stats.spearmanr
    null = [
        corr(da.to_numpy()[np.ix_(order, order)][upper], db.to_numpy()[upper]).statistic
        for order in permutations(range(6))
    ]
    exact = sum(abs(x) >= abs(expected) - 1e-12 for x in null) / len(null)
    assert 0 <= exact <= 1
    record_property("statistic_abs_error", abs(observed.statistic - expected))
    record_property("exhaustive_two_sided_p", exact)


def test_partial_permanova_matches_euclidean_partial_linear_model(record_property):
    obj = data()
    obj.obs["depth"] = [1, 2, 4, 3, 5, 7]
    tv.stats.beta_diversity(obj, metric="euclidean")
    actual = tv.stats.permanova(
        obj,
        group_key="group",
        distance_key="euclidean",
        covariates=["depth"],
        permutations=0,
        inplace=False,
    )
    reduced = np.column_stack([np.ones(6), obj.obs.depth.to_numpy()])
    full = np.column_stack([reduced, [0, 0, 0, 1, 1, 1]])
    residual_reduced = VALUES - reduced @ np.linalg.lstsq(reduced, VALUES, rcond=None)[0]
    residual_full = VALUES - full @ np.linalg.lstsq(full, VALUES, rcond=None)[0]
    gain = np.square(residual_reduced).sum() - np.square(residual_full).sum()
    expected = gain / (np.square(residual_full).sum() / 3)
    assert actual.test_statistic == pytest.approx(expected, rel=1e-10, abs=1e-10)
    record_property("statistic_abs_error", abs(actual.test_statistic - expected))
