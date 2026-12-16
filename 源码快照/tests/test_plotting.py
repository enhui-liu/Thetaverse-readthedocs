"""Contracts for the task-oriented plotting and theme layer."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import ThetaData


@pytest.mark.parametrize("kind", ["composition", "heatmap"])
def test_quantitative_plots_do_not_turn_unmeasured_values_into_absence(kind):
    """An unmeasured abundance must not be displayed as a measured zero."""
    import numpy as np

    from thetaverse.core import ValidationError

    data = ThetaData(
        pd.DataFrame([[1.0, np.nan], [2.0, 3.0]], index=["s1", "s2"], columns=["a", "b"]),
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
    )
    original = data.X.copy()
    with pytest.raises(ValidationError, match="missing"):
        tv.pl.spec(kind).render(data)
    pd.testing.assert_frame_equal(data.X, original)


@pytest.mark.parametrize("adapter_name", ["card", "eggnog", "vfdb"])
def test_summary_adapters_use_primary_heatmap(tmp_path, monkeypatch, adapter_name) -> None:
    import importlib

    pytest.importorskip("matplotlib")
    pytest.importorskip("seaborn")
    from thetaverse.pl import common

    adapter = importlib.import_module(f"thetaverse.pl.{adapter_name}")
    counts = pd.DataFrame([[1, 2], [3, 1]], index=["s1", "s2"], columns=["a", "b"])
    heatmap = common.plot_heatmap
    heatmaps = []

    def record_heatmap(*args, **kwargs):
        result = heatmap(*args, **kwargs)
        heatmaps.append(result)
        return result

    def fail_fallback(*args, **kwargs):
        pytest.fail("summary unexpectedly fell back after its primary heatmap failed")

    monkeypatch.setattr(common, "plot_heatmap", record_heatmap)
    monkeypatch.setattr(adapter, "_fallback_heatmap", fail_fallback)
    output = getattr(adapter, f"plot_{adapter_name}_summary")(counts, tmp_path)

    assert heatmaps
    assert output["heatmap"].is_file()
    assert output["clustermap"].is_file()
    pd.testing.assert_frame_equal(heatmaps[0].data, counts.astype(float))


def test_annotation_colors_handle_categories_missing_values_and_overrides() -> None:
    pytest.importorskip("seaborn")
    from thetaverse.pl.common import _annotation_to_colors

    annotations = pd.DataFrame(
        {
            "group": pd.Categorical(["a", "b", None]),
            "site": ["b", None, "a"],
        },
        index=["s1", "s2", "s3"],
    )
    result = _annotation_to_colors(
        annotations, annotations.index, palette_dict={"a": "#ff0000", "b": "#0000ff"}
    )
    expected = pd.DataFrame(
        {
            "group": ["#ff0000", "#0000ff", "#e0e0e0"],
            "site": ["#0000ff", "#e0e0e0", "#ff0000"],
        },
        index=annotations.index,
    )
    pd.testing.assert_frame_equal(result, expected)


def _tdata() -> ThetaData:
    counts = pd.DataFrame(
        [[10, 2, 0, 4], [8, 4, 1, 0], [1, 9, 4, 3], [2, 8, 6, 2]],
        index=["s1", "s2", "s3", "s4"],
        columns=["f1", "f2", "f3", "f4"],
        dtype=float,
    )
    obs = pd.DataFrame({"group": ["control", "control", "treated", "treated"]}, index=counts.index)
    return ThetaData(counts, obs=obs, assay_type="taxonomy", name="demo")


def _pathways() -> ThetaData:
    matrix = pd.DataFrame(
        [[2, 3, 1, 0], [1, 4, 0, 2], [5, 1, 2, 1], [4, 2, 3, 0]],
        index=["s1", "s2", "s3", "s4"],
        columns=["carbon", "nitrogen", "stress", "transport"],
        dtype=float,
    )
    obs = pd.DataFrame({"group": ["control", "control", "treated", "treated"]}, index=matrix.index)
    var = pd.DataFrame({"n_source_features": [4, 3, 2, 1]}, index=matrix.columns)
    return ThetaData(matrix, obs=obs, var=var, assay_type="pathway", name="pathways")


def _ordination_3d_data() -> ThetaData:
    samples = [f"s{i}" for i in range(8)]
    counts = pd.DataFrame(
        [
            [5, 1, 0],
            [4, 2, 1],
            [6, 0, 1],
            [5, 1, 2],
            [1, 5, 3],
            [2, 4, 3],
            [0, 6, 4],
            [1, 5, 5],
        ],
        index=samples,
        columns=["f1", "f2", "f3"],
        dtype=float,
    )
    data = ThetaData(
        counts,
        obs=pd.DataFrame(
            {"group": ["control"] * 4 + ["treated"] * 4},
            index=samples,
        ),
    )
    data.obsm["pcoa"] = pd.DataFrame(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [3.0, 3.0, 3.0],
            [4.0, 3.0, 3.0],
            [3.0, 4.0, 3.0],
            [3.0, 3.0, 4.0],
        ],
        index=samples,
        columns=["PCo1", "PCo2", "PCo3"],
    )
    data.uns["pcoa_variance"] = pd.Series([0.5, 0.3, 0.2], index=["PCo1", "PCo2", "PCo3"])
    return data


def _pcoa_biplot_data() -> ThetaData:
    counts = pd.DataFrame(
        [
            [7, 2, 1, 0],
            [6, 1, 3, 0],
            [2, 7, 1, 0],
            [1, 6, 3, 0],
            [3, 2, 4, 1],
            [2, 1, 3, 4],
        ],
        index=[f"s{i}" for i in range(6)],
        columns=["taxon_a", "taxon_b", "taxon_c", "taxon_d"],
        dtype=float,
    )
    obs = pd.DataFrame(
        {"group": ["control", "control", "treated", "treated", "other", "other"]},
        index=counts.index,
    )
    var = pd.DataFrame(
        {"genus": ["Akkermansia", "Bacteroides", "Faecalibacterium", "Roseburia"]},
        index=counts.columns,
    )
    data = tv.pp.relative_abundance(ThetaData(counts, obs=obs, var=var))
    tv.diversity.beta_diversity(data, metric="euclidean")
    tv.ordination.pcoa(data, distance_key="euclidean", n_components=3)
    tv.ordination.pcoa_biplot(data)
    return data


def _beta_rarefaction_data() -> ThetaData:
    data = _tdata()
    tv.diversity.beta_rarefaction(
        data,
        sampling_depth=10,
        iterations=4,
        metric="braycurtis",
        seed=12,
    )
    return data


def test_theme_is_public_and_lazy() -> None:
    assert tv.pl.get_theme("publication").dpi == 300
    assert tv.pl.get_theme("colorblind").categorical[0] == "#0072B2"


@pytest.mark.parametrize("kind", ["composition", "dotplot", "heatmap", "qc_summary"])
def test_advanced_plots_return_axes(kind: str) -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    if kind == "composition":
        result = tv.pl.plot_composition(tdata, group_key="group")
    elif kind == "dotplot":
        result = tv.pl.plot_feature_dotplot(tdata, group_key="group", top_n=3)
    elif kind == "heatmap":
        result = tv.pl.plot_feature_heatmap(tdata, group_key="group", top_n=3)
    else:
        result = tv.pl.plot_qc_summary(tdata, group_key="group")
    assert result is not None
    import matplotlib.pyplot as plt

    plt.close("all")


def test_taxa_barplot_collapses_taxonomy_and_supports_alias() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.var["phylum"] = ["Bacillota", "Bacillota", "Pseudomonadota", "Actinomycetota"]

    ax = tv.pl.plot_taxa_barplot(tdata, rank="phylum", group_key="group", top_n=2)
    assert ax.get_title() == "Taxonomic composition at phylum"
    assert ax.get_ylabel() == "relative abundance"
    assert len(ax.patches) == 2 * 3  # two group bars, two taxa plus Other
    assert tv.pl.taxa_barplot(tdata, rank="phylum", top_n=2) is not None
    assert tv.pl.spec("taxa_barplot", rank="phylum", top_n=2).kind == "taxa_barplot"

    import matplotlib.pyplot as plt

    plt.close("all")


def test_taxa_barplot_parses_lineage_and_rejects_missing_taxonomy() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.var["taxonomy"] = [
        "d__Bacteria;p__Bacillota",
        "d__Bacteria;p__Bacillota",
        "d__Bacteria;p__Pseudomonadota",
        "d__Bacteria;p__Actinomycetota",
    ]
    ax = tv.pl.plot_taxa_barplot(tdata, rank="phylum", taxonomy_key="taxonomy")
    assert "phylum" in ax.get_title()
    tdata.var = tdata.var.drop(columns="taxonomy")
    with pytest.raises(Exception, match="No taxonomy rank"):
        tv.pl.plot_taxa_barplot(tdata, rank="phylum")

    import matplotlib.pyplot as plt

    plt.close("all")


def test_ranked_features_plot_reads_tidy_result_and_supports_alias() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.ml.rank_features_groups(tdata, group_key="group", n_top_features=3, min_group_size=2)
    ax = tv.pl.plot_ranked_features(tdata, top_n=2)
    assert ax.get_xlabel() == "signed ranking score"
    assert len(ax.patches) == 4
    alias_ax = tv.pl.ranked_features(tdata, group="control", top_n=2)
    assert len(alias_ax.patches) == 2
    import matplotlib.pyplot as plt

    plt.close("all")


def test_pca_variance_ratio_plot_exposes_individual_and_cumulative_components() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.ordination.pca(tdata, n_components=3)

    ax = tv.pl.pca_variance_ratio(tdata, n_pcs=3)
    assert ax.get_xlabel() == "principal component"
    assert ax.get_ylabel() == "variance explained (%)"
    assert len(ax.patches) == 3
    assert len(ax.figure.axes) == 2
    assert ax.figure.axes[1].get_ylabel() == "cumulative variance explained (%)"
    assert tv.pl.spec("pca_variance_ratio", n_pcs=2).kind == "pca_variance_ratio"


def test_pca_loadings_plot_consumes_varm_and_preserves_sign_and_labels() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.var["taxon"] = ["Taxon A", "Taxon B", "Taxon C", "Taxon D"]
    tv.ordination.pca(tdata, n_components=3)

    ax = tv.pl.pca_loadings(tdata, component="PC1", n_top=3, label_key="taxon")
    assert ax.get_xlabel() == "loading (PC1)"
    assert ax.get_ylabel() == "feature"
    assert "PCA loadings" in ax.get_title()
    assert len(ax.patches) == 3
    assert {tick.get_text() for tick in ax.get_yticklabels()} <= {
        "Taxon A",
        "Taxon B",
        "Taxon C",
        "Taxon D",
    }
    assert tv.pl.spec("pca_loadings", component=0, n_top=2).kind == "pca_loadings"
    import matplotlib.pyplot as plt

    plt.close("all")


def test_pca_loadings_plot_rejects_missing_or_invalid_component() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    with pytest.raises(KeyError, match="feature loadings"):
        tv.pl.pca_loadings(tdata)
    tv.ordination.pca(tdata, n_components=2)
    with pytest.raises(KeyError, match="Component"):
        tv.pl.pca_loadings(tdata, component="PC9")
    with pytest.raises(Exception, match="positive integer"):
        tv.pl.pca_loadings(tdata, n_top=0)


def test_ordination_group_ellipses_and_centroids_are_explicit() -> None:
    pytest.importorskip("matplotlib")
    counts = pd.DataFrame(
        [[4, 1], [5, 2], [3, 3], [1, 5], [2, 4], [3, 6]],
        index=[f"s{i}" for i in range(6)],
        columns=["f1", "f2"],
        dtype=float,
    )
    data = ThetaData(
        counts,
        obs=pd.DataFrame(
            {"group": ["control", "control", "control", "treated", "treated", "treated"]},
            index=counts.index,
        ),
    )
    data.obsm["pca"] = pd.DataFrame(
        {
            "PC1": [-2.0, -1.0, -1.5, 1.0, 2.0, 1.5],
            "PC2": [-1.0, 1.0, 0.5, -1.0, 1.0, 0.4],
        },
        index=counts.index,
    )
    ax = tv.pl.plot_ordination(
        data,
        key="pca",
        color="group",
        ellipse="confidence",
        ellipse_level=0.9,
        show_centroids=True,
    )
    assert len(ax.patches) == 2
    assert len(ax.collections) == 4  # two group clouds plus two centroid markers
    assert "confidence group ellipses" in ax.get_title()

    data.obs["numeric"] = range(data.n_obs)
    with pytest.raises(Exception, match="categorical color"):
        tv.pl.plot_ordination(data, key="pca", color="numeric", ellipse="sd")
    with pytest.raises(Exception, match="ellipse must"):
        tv.pl.plot_ordination(data, key="pca", color="group", ellipse="bad")
    import matplotlib.pyplot as plt

    plt.close("all")


def test_ordination_three_components_render_true_3d_group_ellipsoids() -> None:
    pytest.importorskip("matplotlib")
    data = _ordination_3d_data()
    ax = tv.pl.plot_ordination(
        data,
        components=(0, 1, 2),
        color="group",
        ellipse="confidence",
        ellipse_level=0.9,
        show_centroids=True,
    )
    assert hasattr(ax, "zaxis")
    assert ax.get_zlabel() == "PCo3 (20.0%)"
    assert "confidence group ellipsoids" in ax.get_title()
    assert len(ax.collections) >= 6  # clouds, centroids and wireframe envelopes

    with pytest.raises(Exception, match="distinct"):
        tv.pl.plot_ordination(data, components=(0, 0, 1))
    with pytest.raises(Exception, match="two or three"):
        tv.pl.plot_ordination(data, components=(0,))

    import matplotlib.pyplot as plt

    _, flat_ax = plt.subplots()
    with pytest.raises(Exception, match="3D matplotlib axes"):
        tv.pl.plot_ordination(data, components=(0, 1, 2), ax=flat_ax)
    plt.close("all")


def test_ordination_biplot_uses_persisted_feature_scores_and_labels() -> None:
    pytest.importorskip("matplotlib")
    data = _pcoa_biplot_data()
    ax = tv.pl.plot_ordination_biplot(
        data,
        color="group",
        top_n=3,
        label_key="genus",
    )
    labels = {text.get_text() for text in ax.texts if text.get_text()}
    assert labels <= set(data.var["genus"])
    assert len(labels) == 3
    assert "feature biplot · top 3" in ax.get_title()
    assert tv.pl.ordination_biplot(data, top_n=2) is not None
    assert tv.pl.spec("ordination_biplot", top_n=2).kind == "ordination_biplot"

    missing = _pcoa_biplot_data()
    del missing.varm["pcoa_biplot"]
    with pytest.raises(Exception, match=r"Run ordination\.pcoa_biplot"):
        tv.pl.ordination_biplot(missing)
    with pytest.raises(Exception, match="positive integer"):
        tv.pl.ordination_biplot(data, top_n=0)
    with pytest.raises(KeyError, match="label_key"):
        tv.pl.ordination_biplot(data, label_key="missing")

    import matplotlib.pyplot as plt

    plt.close("all")


def test_ordination_biplot_supports_three_dimensional_static_projection() -> None:
    pytest.importorskip("matplotlib")
    data = _pcoa_biplot_data()
    ax = tv.pl.ordination_biplot(data, components=(0, 1, 2), top_n=2)
    assert hasattr(ax, "zaxis")
    assert ax.get_zlabel().startswith("PCo3")
    labels = [text.get_text() for text in ax.texts if text.get_text()]
    assert len(labels) == 2

    import matplotlib.pyplot as plt

    plt.close("all")


def test_core_metrics_overview_reads_manifest_and_plot_spec() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata = tv.diversity.core_metrics(
        tdata,
        alpha_metrics=["observed", "shannon"],
        beta_metrics=["braycurtis"],
        seed=7,
    )
    axes = tv.pl.plot_core_metrics(tdata, group_key="group")
    assert axes.shape == (1, 3)
    assert axes[0, 0].get_ylabel() == "observed"
    assert axes[0, 2].get_title() == "PCoA · braycurtis"
    rendered = tv.pl.spec("core_metrics", group_key="group").render(tdata)
    assert rendered.shape == (1, 3)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_core_metrics_plot_consumes_phylogenetic_manifest() -> None:
    pytest.importorskip("skbio")
    pytest.importorskip("matplotlib")
    data = tv.phylogeny.core_metrics_phylogenetic(
        _tdata(),
        "((f1:1,f2:1):1,f3:1);",
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        seed=7,
    )
    axes = tv.pl.plot_core_metrics(
        data,
        key="core_metrics_phylogenetic",
        group_key="group",
    )
    titles = {axis.get_title() for axis in axes.flat}
    assert "PCoA · weighted_unifrac" in titles
    assert "PCoA · unweighted_unifrac" in titles
    rendered = tv.pl.spec(
        "core_metrics",
        key="core_metrics_phylogenetic",
        group_key="group",
    ).render(data)
    assert rendered.shape == axes.shape
    dedicated = tv.pl.core_metrics_phylogenetic(data, group_key="group")
    assert dedicated.shape == axes.shape
    dedicated_spec = tv.pl.spec("core_metrics_phylogenetic", group_key="group")
    assert dedicated_spec.render(data).shape == axes.shape
    import matplotlib.pyplot as plt

    plt.close("all")


def test_plotly_core_metrics_phylogenetic_section_consumes_tree_manifest() -> None:
    pytest.importorskip("plotly")
    data = tv.phylogeny.core_metrics_phylogenetic(
        _tdata(),
        "((f1:1,f2:1):1,f3:1);",
        sampling_depth=10,
        alpha_metrics=("observed", "shannon"),
        seed=7,
    )
    figure = tv.pl.spec("core_metrics_phylogenetic", group_key="group").render(
        data,
        backend="plotly",
    )
    assert type(figure).__name__ == "Figure"
    assert figure.layout.title.text == "Phylogenetic core metrics"
    assert len(figure.data) >= 4


def test_beta_group_significance_plot_keeps_global_pairwise_evidence() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.diversity.beta_diversity(tdata, metric="braycurtis")
    tv.diversity.beta_group_significance(
        tdata,
        group_key="group",
        distance_key="braycurtis",
        permutations=9,
        seed=4,
    )

    ax = tv.pl.beta_group_significance(tdata)
    assert "Beta-group significance" in ax.get_title()
    assert "global p=" in ax.get_title()
    assert ax.get_xlabel() == "r_squared"
    assert len(ax.lines) >= 1  # zero reference line
    assert len(ax.collections) >= 4  # one stem and marker collection per comparison
    replayed = tv.pl.spec("beta_group_significance", alpha=0.1).render(tdata)
    assert replayed.get_xlabel() == "r_squared"

    with pytest.raises(Exception, match="missing"):
        tdata.uns["broken_beta"] = tdata.uns["beta_group_significance"].drop(columns=["qvalue"])
        tv.pl.plot_beta_group_significance(tdata, key="broken_beta")
    import matplotlib.pyplot as plt

    plt.close("all")

    with pytest.raises(Exception, match="finite numeric"):
        tdata.uns["pca_variance"] = pd.Series([0.2, float("nan")], index=["PC1", "PC2"])
        tv.pl.pca_variance_ratio(tdata)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_alpha_group_significance_plot_keeps_mixed_effect_scales() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.diversity.alpha_group_significance(tdata, group_key="group", metric="shannon")

    ax = tv.pl.alpha_group_significance(tdata)
    assert "Alpha-group significance" in ax.get_title()
    assert "global kruskal p=" in ax.get_title()
    assert ax.get_xlabel() == "effect size (row-specific scale)"
    assert any("rank_biserial" in label.get_text() for label in ax.get_yticklabels())
    assert len(ax.lines) >= 1
    assert len(ax.collections) >= 4
    replayed = tv.pl.spec("alpha_group_significance", show_global=False).render(tdata)
    assert replayed.get_xlabel() == "rank_biserial"

    with pytest.raises(Exception, match="missing"):
        tdata.uns["broken_alpha"] = tdata.uns["alpha_group_significance"].drop(
            columns=["effect_size_name"]
        )
        tv.pl.plot_alpha_group_significance(tdata, key="broken_alpha")
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_coefficients_plot_reads_verified_portable_artifact() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.ml.fit_classifier(
        tdata,
        group_key="group",
        normalization="relative_abundance",
        scale=True,
        estimator_kwargs={"max_iter": 200},
    )
    ax = tv.pl.classifier_coefficients(tdata, top_n=3)
    assert len(ax.patches) == 3
    assert ax.get_ylabel() == "feature"
    assert "Classifier feature effects" in ax.get_title()
    assert tv.pl.spec("classifier_coefficients", top_n=2).kind == "classifier_coefficients"

    tdata.uns["classifier_model"]["coef"][0][0] = 999.0
    with pytest.raises(Exception, match="integrity check"):
        tv.pl.classifier_coefficients(tdata)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_coefficients_plot_supports_linear_svm_artifact() -> None:
    pytest.importorskip("matplotlib")
    pytest.importorskip("sklearn")
    tdata = _tdata()
    tv.ml.fit_classifier(
        tdata,
        group_key="group",
        method="svm",
        normalization="relative_abundance",
        scale=True,
        estimator_kwargs={"C": 1.0},
    )
    ax = tv.pl.classifier_coefficients(tdata, top_n=3)
    assert len(ax.patches) == 3
    assert "Linear SVM" in ax.get_xlabel()
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_coefficients_plot_rejects_rbf_svm_without_coefficients() -> None:
    pytest.importorskip("matplotlib")
    pytest.importorskip("sklearn")
    tdata = _tdata()
    tv.ml.fit_classifier(
        tdata,
        group_key="group",
        method="svm",
        normalization="relative_abundance",
        scale=True,
        estimator_kwargs={"C": 1.0, "kernel": "rbf"},
    )
    with pytest.raises(Exception, match="RBF SVM artifacts do not expose"):
        tv.pl.classifier_coefficients(tdata, top_n=3)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_coefficients_plot_rejects_polynomial_svm_without_coefficients() -> None:
    pytest.importorskip("matplotlib")
    pytest.importorskip("sklearn")
    tdata = _tdata()
    tv.ml.fit_classifier(
        tdata,
        group_key="group",
        method="svm",
        normalization="relative_abundance",
        scale=True,
        estimator_kwargs={"C": 1.0, "kernel": "poly", "degree": 2},
    )
    with pytest.raises(Exception, match="Poly SVM artifacts do not expose"):
        tv.pl.classifier_coefficients(tdata, top_n=3)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_permutation_importance_plot_supports_rbf_artifact() -> None:
    pytest.importorskip("matplotlib")
    pytest.importorskip("sklearn")
    tdata = _tdata()
    tv.ml.fit_classifier(
        tdata,
        group_key="group",
        method="svm",
        normalization="none",
        estimator_kwargs={"C": 1.0, "kernel": "rbf", "gamma": "scale"},
        seed=0,
    )
    tv.ml.classifier_permutation_importance(
        tdata,
        group_key="group",
        n_repeats=2,
        seed=0,
    )
    ax = tv.pl.classifier_permutation_importance(tdata, top_n=2)
    assert len(ax.patches) == 2
    assert "permutation importance" in ax.get_title()
    assert tv.pl.spec("classifier_permutation_importance", top_n=1).kind == (
        "classifier_permutation_importance"
    )
    import matplotlib.pyplot as plt

    plt.close("all")


def test_classifier_coefficients_plot_supports_multiclass_selection() -> None:
    pytest.importorskip("matplotlib")
    counts = pd.DataFrame(
        [[10, 1, 2], [9, 2, 1], [1, 10, 2], [2, 9, 1], [2, 1, 10], [1, 2, 9]],
        index=[f"s{i}" for i in range(6)],
        columns=["f1", "f2", "f3"],
        dtype=float,
    )
    obs = pd.DataFrame(
        {"group": ["a", "a", "b", "b", "c", "c"]},
        index=counts.index,
    )
    tdata = ThetaData(counts, obs=obs)
    tv.ml.fit_classifier(tdata, group_key="group", normalization="none")

    auto = tv.pl.classifier_coefficients(tdata, top_n=2)
    selected = tv.pl.classifier_coefficients(tdata, class_name="b", top_n=2)
    assert len(auto.patches) == len(selected.patches) == 2
    assert "largest class-specific effect" in auto.get_title()
    assert "class: b" in selected.get_title()
    import matplotlib.pyplot as plt

    plt.close("all")


def _hurdle_plot_fixture() -> ThetaData:
    counts = pd.DataFrame(
        {
            "f1": [10, 12, 11, 9, 8, 10, 4, 5, 3, 4, 6, 5],
            "f2": [8, 9, 7, 10, 9, 8, 1, 0, 2, 0, 1, 0],
            "f3": [0.0] * 12,
            "f4": [3, 2, 4, 3, 2, 3, 0, 1, 0, 1, 0, 1],
        },
        index=[f"s{i}" for i in range(12)],
        columns=["f1", "f2", "f3", "f4"],
        dtype=float,
    )
    obs = pd.DataFrame({"group": ["group_0"] * 6 + ["group_1"] * 6}, index=counts.index)
    data = ThetaData(counts, obs=obs, assay_type="taxonomy")
    data.X.iloc[:, 2] = [30, 31, 29, 32, 33, 30, 28, 35, 31, 30, 34, 32]
    tv.differential.differential_abundance(
        data,
        group_key="group",
        group_a="group_0",
        group_b="group_1",
        method="hurdle_glm",
        min_group_size=3,
    )
    return data


def test_hurdle_components_plot_keeps_both_model_parts_auditable() -> None:
    pytest.importorskip("matplotlib")
    data = _hurdle_plot_fixture()
    axes = tv.pl.hurdle_components(data, top_n=2)

    assert axes.shape == (2,)
    assert axes[0].figure is axes[1].figure
    assert axes[0].get_ylabel() == "feature"
    assert axes[0].get_xlabel().startswith("presence log-odds")
    assert axes[1].get_xlabel().startswith("positive-count log effect")
    assert "2/2 valid shown" in axes[0].figure._suptitle.get_text()
    assert len(axes[0].collections) == 2
    import matplotlib.pyplot as plt

    plt.close("all")


def test_hurdle_components_plot_rejects_incomplete_or_unplottable_tables() -> None:
    pytest.importorskip("matplotlib")
    data = _tdata()
    data.uns["differential_abundance"] = pd.DataFrame({"feature": ["f1"]})
    with pytest.raises(Exception, match="missing column"):
        tv.pl.plot_hurdle_components(data)

    data.uns["differential_abundance"] = pd.DataFrame(
        {
            "feature": ["f1"],
            "qvalue": [float("nan")],
            "presence_coefficient": [float("nan")],
            "presence_pvalue": [float("nan")],
            "positive_coefficient": [float("nan")],
            "positive_pvalue": [float("nan")],
            "fit_status": ["all_zero"],
        }
    )
    with pytest.raises(Exception, match="no finite features"):
        tv.pl.plot_hurdle_components(data)


def test_hurdle_components_plot_spec_is_serializable_and_renderable() -> None:
    pytest.importorskip("matplotlib")
    data = _hurdle_plot_fixture()
    plot_spec = tv.pl.spec("hurdle_components", top_n=2, alpha=0.1)

    assert plot_spec.to_dict() == {
        "kind": "hurdle_components",
        "params": {"top_n": 2, "alpha": 0.1},
    }
    axes = plot_spec.render(data)
    assert axes.shape == (2,)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_functional_profile_plot_keeps_pathway_and_source_metadata_visible() -> None:
    pytest.importorskip("matplotlib")
    ax = tv.pl.functional_profile(_pathways(), group_key="group", top_n=3)
    assert ax.get_title() == "Functional pathway profile by group"
    assert ax.get_xlabel() == "pathway / functional category"
    assert [label.get_text() for label in ax.get_yticklabels()] == ["control", "treated"]
    assert all("(n=" in label.get_text() for label in ax.get_xticklabels())
    assert len(ax.images) == 1
    assert len(ax.figure.axes) == 2  # main axis + colour bar
    import matplotlib.pyplot as plt

    plt.close("all")


def test_functional_profile_plot_spec_and_validation() -> None:
    pytest.importorskip("matplotlib")
    rendered = tv.pl.spec("functional_profile", top_n=2, sort="alphabetical").render(_pathways())
    assert rendered.get_title() == "Functional pathway profile"
    with pytest.raises(Exception, match="requires a pathway assay"):
        tv.pl.functional_profile(_tdata())
    with pytest.raises(Exception, match="sort must"):
        tv.pl.functional_profile(_pathways(), sort="other")
    with pytest.raises(Exception, match="no non-missing"):
        empty = _pathways()
        empty.obs["empty"] = None
        tv.pl.functional_profile(empty, group_key="empty")
    import matplotlib.pyplot as plt

    plt.close("all")


def test_feature_scores_plot_keeps_target_control_direction_and_points() -> None:
    pytest.importorskip("matplotlib")
    data = _tdata()
    tv.ml.score_features(
        data,
        {"target": ["f1", "f2"], "marker": ["f3"]},
        control_sets={"target": ["f4"]},
        normalization="none",
    )
    ax = tv.pl.feature_scores(data, group_key="group")
    assert ax.get_title() == "Feature-set scores by group"
    assert ax.get_ylabel() == "score (target − control)"
    assert len(ax.collections) == 4  # two score sets × two group point clouds
    assert len(ax.patches) == 4  # one box for each score/group combination
    assert [text.get_text() for text in ax.get_legend().get_texts()] == ["control", "treated"]
    import matplotlib.pyplot as plt

    plt.close("all")


def test_feature_scores_plot_spec_and_validation() -> None:
    pytest.importorskip("matplotlib")
    data = _tdata()
    tv.ml.score_features(data, {"target": ["f1", "f2"]}, normalization="none")
    rendered = tv.pl.spec("feature_scores", score_names=["target"]).render(data)
    assert rendered.get_xlabel() == "feature-set score"
    assert rendered.get_ylabel() == "score (target mean)"

    data.uns["feature_scores"] = pd.DataFrame({"target": [1.0]}, index=["other"])
    with pytest.raises(Exception, match="sample index"):
        tv.pl.feature_scores(data)
    import matplotlib.pyplot as plt

    plt.close("all")


def test_composition_rejects_negative_layer() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.layers["clr"] = tdata.X - 5.0
    with pytest.raises(Exception, match="non-negative"):
        tv.pl.plot_composition(tdata, layer="clr")


def test_grouped_plots_reject_all_missing_groups() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.obs["empty"] = None
    with pytest.raises(Exception, match="no non-missing"):
        tv.pl.plot_composition(tdata, group_key="empty")
    with pytest.raises(Exception, match="no non-missing"):
        tv.pl.plot_feature_dotplot(tdata, group_key="empty")
    with pytest.raises(Exception, match="no non-missing"):
        tv.pl.plot_qc_summary(tdata, group_key="empty")


def test_plot_spec_round_trips_and_renders(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    specification = tv.pl.spec("composition", group_key="group", top_n=2)
    encoded = specification.to_json()
    assert isinstance(encoded, str)
    restored = tv.pl.PlotSpec.from_json(encoded)
    assert restored.to_dict() == specification.to_dict()
    path = restored.to_json(tmp_path / "composition.plot.json")
    assert path == tmp_path / "composition.plot.json"
    assert json.loads(path.read_text(encoding="utf-8"))["kind"] == "composition"
    ax = restored.render(_tdata())
    assert ax.get_title() == "Community composition"
    import matplotlib.pyplot as plt

    plt.close("all")


def test_plot_spec_plotly_backend_renders_core_sections_and_self_contained_html(
    tmp_path: Path,
) -> None:
    """The optional Plotly backend replays core specs and embeds its JS payload."""
    pytest.importorskip("plotly")
    tdata = _tdata()
    tv.diversity.alpha_diversity(tdata, metric="shannon")
    tv.diversity.alpha_group_significance(tdata, group_key="group", metric="shannon")
    tv.diversity.beta_diversity(tdata, metric="braycurtis")
    tv.diversity.beta_group_significance(
        tdata, group_key="group", distance_key="braycurtis", permutations=0
    )
    tv.ordination.pcoa(tdata, distance_key="braycurtis")
    tv.ordination.pca(tdata, n_components=3)
    tv.differential.differential_abundance(tdata, group_key="group", min_group_size=2)
    tv.ml.score_features(tdata, {"marker_set": ["f1", "f2"]}, normalization="none")
    tdata.var["phylum"] = ["Bacillota", "Bacillota", "Pseudomonadota", "Actinomycetota"]
    tdata = tv.diversity.core_metrics(
        tdata,
        alpha_metrics=["observed", "shannon"],
        beta_metrics=["braycurtis"],
        seed=7,
    )

    for kind, params in (
        ("alpha_diversity", {"group_key": "group"}),
        ("alpha_group_significance", {}),
        ("beta_group_significance", {}),
        ("core_metrics", {"group_key": "group"}),
        ("ordination", {"color": "group"}),
        ("pca_loadings", {"component": "PC1", "n_top": 3}),
        ("composition", {"group_key": "group"}),
        ("taxa_barplot", {"rank": "phylum", "group_key": "group", "top_n": 2}),
        ("feature_scores", {"group_key": "group"}),
        ("qc_summary", {"group_key": "group"}),
        ("abundance_bar", {"group_key": "group"}),
        ("distance_heatmap", {"key": "braycurtis", "group_key": "group"}),
        ("volcano", {}),
    ):
        figure = tv.pl.spec(kind, **params).render(tdata, backend="plotly")
        assert type(figure).__name__ == "Figure"

    output = tmp_path / "ordination.html"
    figure = tv.pl.spec("ordination", color="group", save=output).render(tdata, backend="plotly")
    assert type(figure).__name__ == "Figure"
    html = output.read_text(encoding="utf-8")
    assert "Plotly.newPlot" in html
    assert "PCoA" in html

    pathway = _pathways()
    enrichment = pd.DataFrame(
        {
            "term": ["butyrate", "bile acids", "stress"],
            "effect": [0.8, -0.5, 0.2],
            "pvalue": [0.01, 0.03, 0.6],
            "size": [12, 8, 3],
        }
    )
    assert (
        type(
            tv.pl.spec("functional_profile", group_key="group", top_n=2).render(
                pathway, backend="plotly"
            )
        ).__name__
        == "Figure"
    )
    assert (
        type(
            tv.pl.spec("enrichment_dotplot", top_n=2, size="size").render(
                enrichment, backend="plotly"
            )
        ).__name__
        == "Figure"
    )


def test_plotly_ordination_group_ellipses_match_plot_spec_contract() -> None:
    pytest.importorskip("plotly")
    counts = pd.DataFrame(
        [[4, 1], [5, 2], [3, 3], [1, 5], [2, 4], [3, 6]],
        index=[f"s{i}" for i in range(6)],
        columns=["f1", "f2"],
        dtype=float,
    )
    data = ThetaData(
        counts,
        obs=pd.DataFrame(
            {"group": ["control", "control", "control", "treated", "treated", "treated"]},
            index=counts.index,
        ),
    )
    data.obsm["pca"] = pd.DataFrame(
        {
            "PC1": [-2.0, -1.0, -1.5, 1.0, 2.0, 1.5],
            "PC2": [-1.0, 1.0, 0.5, -1.0, 1.0, 0.4],
        },
        index=counts.index,
    )
    figure = tv.pl.spec(
        "ordination",
        key="pca",
        color="group",
        ellipse="sd",
        show_centroids=True,
    ).render(data, backend="plotly")
    assert type(figure).__name__ == "Figure"
    assert len(figure.data) == 6  # two point traces, two ellipses, two centroids


def test_plotly_ordination_three_components_adds_rotatable_group_ellipsoids() -> None:
    pytest.importorskip("plotly")
    data = _ordination_3d_data()
    specification = tv.pl.spec(
        "ordination",
        components=(0, 1, 2),
        color="group",
        ellipse="sd",
        show_centroids=True,
    )
    restored = tv.pl.PlotSpec.from_json(specification.to_json())
    assert restored.params["components"] == [0, 1, 2]
    figure = restored.render(data, backend="plotly")
    assert type(figure).__name__ == "Figure"
    assert len(figure.data) == 6  # two clouds, two ellipsoids, two centroids
    assert sum(trace.type == "surface" for trace in figure.data) == 2
    assert figure.layout.scene.zaxis.title.text == "PCo3 (20.0%)"
    assert "sd group ellipsoids" in figure.layout.title.text


def test_plotly_ordination_biplot_replays_feature_vectors_in_3d() -> None:
    pytest.importorskip("plotly")
    data = _pcoa_biplot_data()
    specification = tv.pl.spec(
        "ordination_biplot",
        components=(0, 1, 2),
        color="group",
        top_n=3,
        label_key="genus",
    )
    restored = tv.pl.PlotSpec.from_json(specification.to_json())
    figure = restored.render(data, backend="plotly")
    assert type(figure).__name__ == "Figure"
    assert sum(trace.type == "scatter3d" for trace in figure.data) == 6
    assert "feature biplot · top 3" in figure.layout.title.text
    feature_traces = [trace for trace in figure.data if trace.showlegend is False]
    assert {trace.text[-1] for trace in feature_traces} <= set(data.var["genus"])


def test_plotly_rarefaction_replays_group_intervals_from_plot_spec() -> None:
    pytest.importorskip("plotly")
    data = _tdata()
    tv.diversity.rarefaction_curve(
        data,
        depths=[2, 5, 10],
        metric=("observed", "shannon"),
        n_iter=8,
        confidence_level=0.8,
        seed=12,
    )
    specification = tv.pl.spec(
        "rarefaction",
        metric="observed",
        group_key="group",
        summary="group",
        error="confidence",
    )
    restored = tv.pl.PlotSpec.from_json(specification.to_json())
    figure = restored.render(data, backend="plotly")
    assert type(figure).__name__ == "Figure"
    assert len(figure.data) == 4  # two confidence bands and two group curves
    assert sum(trace.fill == "toself" for trace in figure.data) == 2
    assert sum(trace.mode == "lines+markers" for trace in figure.data) == 2
    assert "80% interval" in figure.layout.title.text
    assert figure.layout.yaxis.title.text == "observed"


def test_plotly_beta_rarefaction_replays_all_three_evidence_panels() -> None:
    pytest.importorskip("plotly")
    data = _beta_rarefaction_data()
    specification = tv.pl.spec(
        "beta_rarefaction",
        color="group",
        error="confidence",
        max_clusters=5,
    )
    restored = tv.pl.PlotSpec.from_json(specification.to_json())
    figure = restored.render(data, backend="plotly")

    assert [trace.type for trace in figure.data].count("scatter") == 2
    assert [trace.type for trace in figure.data].count("heatmap") == 1
    assert [trace.type for trace in figure.data].count("bar") == 1
    assert len(figure.layout.annotations) == 3
    assert "Beta rarefaction" in figure.layout.title.text
    assert figure.layout.xaxis3.title.text == "support across non-reference trials"


def test_plotly_classifier_permutation_importance_replays_stored_table() -> None:
    pytest.importorskip("plotly")
    pytest.importorskip("sklearn")
    data = _tdata()
    tv.ml.fit_classifier(data, group_key="group", normalization="none", seed=0)
    tv.ml.classifier_permutation_importance(data, group_key="group", n_repeats=2, seed=0)
    figure = tv.pl.spec("classifier_permutation_importance", top_n=3).render(data, backend="plotly")
    assert len(figure.data) == 1
    assert figure.data[0].type == "bar"
    assert "permutation importance" in figure.layout.title.text


def test_plotly_backend_rejects_unsupported_kind_and_reports_missing_dependency(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Unsupported sections and absent optional dependencies fail explicitly."""
    pytest.importorskip("plotly")
    from thetaverse.core.exceptions import MissingDependencyError
    from thetaverse.pl import interactive

    with pytest.raises(Exception, match="does not yet support"):
        interactive.render(_tdata(), "dotplot")

    def missing(*args: object, **kwargs: object):
        raise MissingDependencyError("plotly", extra="interactive")

    monkeypatch.setattr(interactive, "require", missing)
    with pytest.raises(MissingDependencyError, match="interactive"):
        interactive.render(_tdata(), "ordination")


def test_plot_spec_rejects_unknown_kind() -> None:
    with pytest.raises(ValueError, match="Unknown plot kind"):
        tv.pl.spec("not-a-plot")


def test_plot_spec_serialises_path_parameters() -> None:
    spec = tv.pl.spec("composition", save=Path("figures") / "composition.svg")
    restored = tv.pl.PlotSpec.from_json(spec.to_json())
    assert restored.params["save"] == "figures/composition.svg"


def test_umap_plot_alias_reads_the_umap_embedding_slot() -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tdata.obsm["umap"] = pd.DataFrame(
        {"UMAP1": [0.0, 1.0, 2.0, 3.0], "UMAP2": [3.0, 2.0, 1.0, 0.0]},
        index=tdata.obs_names,
    )
    ax = tv.pl.umap(tdata, color="group")
    assert ax.get_title() == "UMAP"
    import matplotlib.pyplot as plt

    plt.close("all")


def test_association_summary_uses_long_form_results() -> None:
    pytest.importorskip("matplotlib")
    table = pd.DataFrame(
        {
            "left": ["taxonomy", "taxonomy", "arg"],
            "right": ["arg", "vf", "vf"],
            "statistic": [0.6, 0.2, 0.4],
            "pvalue": [0.01, 0.3, 0.05],
            "test": ["mantel", "mantel", "procrustes"],
        }
    )
    ax = tv.pl.plot_association_summary(table)
    assert ax.get_title() == "Cross-assay association"
    import matplotlib.pyplot as plt

    plt.close("all")


def test_enrichment_dotplot_marks_significance() -> None:
    pytest.importorskip("matplotlib")
    table = pd.DataFrame(
        {
            "term": ["glycolysis", "nitrogen", "stress"],
            "effect": [1.2, -0.8, 0.1],
            "pvalue": [0.001, 0.03, 0.7],
        }
    )
    ax = tv.pl.plot_enrichment_dotplot(table)
    assert ax.get_title() == "Functional enrichment"
    assert len(ax.collections) >= 1
    import matplotlib.pyplot as plt

    plt.close("all")


def _cross_cohort_folds() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "held_out_cohort": ["study-a", "study-b", "study-c"],
            "n_test": [40, 52, 31],
            "score": [0.84, 0.62, 0.76],
            "baseline": [0.5, 0.5, 0.5],
        }
    )


def _mag_quality_table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "genome": ["mag-high", "mag-medium", "mag-low"],
            "completeness": [98.5, 72.0, 35.0],
            "contamination": [1.2, 6.0, 18.0],
            "genome_size": [2_100_000, 1_400_000, 700_000],
        }
    )


def _mimag_quality_table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "genome": ["mag-hq", "mag-medium", "mag-incomplete"],
            "completeness": [98.0, 72.0, 96.0],
            "contamination": [2.0, 6.0, 3.0],
            "genome_size": [2_100_000, 1_400_000, 1_900_000],
            "rrna_5s": [True, True, True],
            "rrna_16s": [True, True, pd.NA],
            "rrna_23s": [True, True, True],
            "trna_count": [22, 18, 20],
            "strain_heterogeneity": [4.0, 5.0, 4.0],
        }
    )


def test_cross_cohort_performance_keeps_weakest_fold_visible(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    table = _cross_cohort_folds()
    output = tmp_path / "cross-cohort.svg"
    ax = tv.pl.plot_cross_cohort_performance(table, target=0.70, save=output)

    assert ax.get_title() == "Leave-one-cohort-out performance"
    assert [label.get_text() for label in ax.get_yticklabels()] == [
        "study-a",
        "study-b",
        "study-c",
    ]
    assert "minimum 0.620" in ax.get_legend_handles_labels()[1]
    assert "macro mean 0.740" in ax.get_legend_handles_labels()[1]
    assert any(text.get_text().startswith("0.620") for text in ax.texts)
    assert output.read_text(encoding="utf-8").startswith("<?xml")
    plt.close("all")


def test_cross_cohort_performance_accepts_result_and_plotspec() -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = {"scoring": "roc_auc", "folds": _cross_cohort_folds()}
    ax = tv.pl.cross_cohort_performance(result, target=None)
    assert ax.get_xlabel() == "Held-out roc auc"
    spec = tv.pl.spec("cross_cohort_performance", target=0.75)
    rendered = spec.render(result)
    assert rendered.get_title() == "Leave-one-cohort-out performance"
    plt.close("all")


def test_cross_cohort_performance_accepts_predefined_split_result() -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = {
        "scoring": "balanced_accuracy",
        "split_key": "benchmark_split",
        "train_value": "development",
        "test_value": "external",
        "score": 0.81,
        "baseline": 0.50,
        "n_test": 42,
    }
    ax = tv.pl.cross_cohort_performance(result, target=0.75)

    assert ax.get_title() == "Predefined train/test performance"
    assert ax.get_ylabel() == "declared split"
    assert [label.get_text() for label in ax.get_yticklabels()] == ["development → external"]
    assert any(text.get_text() == "0.810  n=42" for text in ax.texts)
    plt.close("all")


@pytest.mark.parametrize(
    ("table", "target", "message"),
    [
        (pd.DataFrame(), 0.7, "missing column"),
        (
            pd.DataFrame(
                {
                    "held_out_cohort": ["a", "a"],
                    "score": [0.8, 0.7],
                    "baseline": [0.5, 0.5],
                }
            ),
            0.7,
            "unique held-out cohorts",
        ),
        (
            pd.DataFrame({"held_out_cohort": ["a"], "score": [1.2], "baseline": [0.5]}),
            0.7,
            r"finite in \[0, 1\]",
        ),
        (_cross_cohort_folds(), 1.2, "target must be between"),
    ],
)
def test_cross_cohort_performance_rejects_misleading_inputs(
    table: pd.DataFrame, target: float, message: str
) -> None:
    pytest.importorskip("matplotlib")
    with pytest.raises(Exception, match=message):
        tv.pl.plot_cross_cohort_performance(table, target=target)


def test_mag_quality_screen_keeps_tiers_thresholds_and_labels_visible(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    output = tmp_path / "mag-quality.svg"
    ax = tv.pl.plot_mag_quality(_mag_quality_table(), label_top=2, save=output)

    assert ax.get_title() == "MAG marker-quality screen"
    assert ax.get_xlabel().endswith("↑")
    assert ax.get_ylabel().endswith("↓")
    assert len(ax.collections) == 3
    assert len(ax.patches) == 2
    labels = ax.get_legend_handles_labels()[1]
    assert "high-screen (n=1)" in labels
    assert "medium-screen (n=1)" in labels
    assert "low-screen (n=1)" in labels
    assert {text.get_text() for text in ax.texts} >= {
        "mag-medium",
        "mag-low",
    }
    assert output.read_text(encoding="utf-8").startswith("<?xml")

    rendered = tv.pl.spec("mag_quality", label_top=1).render(_mag_quality_table())
    assert rendered.get_title() == "MAG marker-quality screen"
    plt.close("all")


def test_mimag_quality_screen_plots_explicit_evidence_tiers(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    output = tmp_path / "mimag-quality.svg"
    ax = tv.pl.plot_mimag_quality(_mimag_quality_table(), label_top=1, save=output)

    assert ax.get_title() == "MAG MIMAG marker-evidence screen"
    labels = ax.get_legend_handles_labels()[1]
    assert "high-quality-evidence (n=1)" in labels
    assert "medium-screen (n=2)" in labels
    assert any("not complete certification" in text.get_text() for text in ax.texts)
    assert output.read_text(encoding="utf-8").startswith("<?xml")

    rendered = tv.pl.spec("mimag_quality", label_top=1).render(_mimag_quality_table())
    assert rendered.get_title() == "MAG MIMAG marker-evidence screen"
    plt.close("all")


@pytest.mark.parametrize(
    ("mutation", "message"),
    [
        ("duplicate", "identifiers must be unique"),
        ("range", r"finite in \[0, 100\]"),
        ("size", "finite positive"),
        ("threshold", "must not exceed"),
    ],
)
def test_mag_quality_screen_rejects_misleading_inputs(mutation: str, message: str) -> None:
    pytest.importorskip("matplotlib")
    table = _mag_quality_table()
    kwargs: dict[str, object] = {}
    if mutation == "duplicate":
        table.loc[1, "genome"] = table.loc[0, "genome"]
    elif mutation == "range":
        table.loc[0, "completeness"] = 101.0
    elif mutation == "size":
        table.loc[0, "genome_size"] = 0.0
    else:
        kwargs["high_contamination"] = 11.0
        kwargs["medium_contamination"] = 10.0
    with pytest.raises(Exception, match=message):
        tv.pl.plot_mag_quality(table, **kwargs)


def test_categorical_plots_use_redundant_non_color_encodings() -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    tdata = _tdata()
    composition = tv.pl.plot_composition(tdata, group_key="group", top_n=3)
    assert len({patch.get_hatch() for patch in composition.patches}) >= 3

    tv.diversity.beta_diversity(tdata, metric="braycurtis")
    tv.ordination.pcoa(tdata)
    ordination = tv.pl.plot_ordination(tdata, color="group")
    marker_paths = {
        collection.get_paths()[0].vertices.tobytes()
        for collection in ordination.collections
        if collection.get_paths()
    }
    assert len(marker_paths) >= 2

    tv.diversity.rarefaction_curve(tdata, n_depths=3, n_iter=2, seed=4)
    rarefaction = tv.pl.plot_rarefaction(tdata, group_key="group")
    assert len({line.get_linestyle() for line in rarefaction.lines}) >= 2
    plt.close("all")


def test_rarefaction_plot_selects_metric_and_group_uncertainty() -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    tdata = _tdata()
    tv.diversity.rarefaction_curve(
        tdata,
        depths=[2, 5, 10],
        metric=("observed", "shannon"),
        n_iter=8,
        confidence_level=0.8,
        seed=12,
    )
    with pytest.raises(Exception, match="metric is required"):
        tv.pl.plot_rarefaction(tdata, group_key="group")
    axes = tv.pl.plot_rarefaction(
        tdata,
        metric="observed",
        group_key="group",
        summary="group",
        error="confidence",
    )
    assert len(axes.lines) == 2
    assert len(axes.collections) == 2
    assert "80% interval" in axes.get_title()
    assert {line.get_marker() for line in axes.lines} == {"o", "s"}
    plt.close("all")


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"summary": "group"}, "requires group_key"),
        ({"summary": "median"}, "summary"),
        ({"error": "sem"}, "error"),
        ({"metric": "missing"}, "not in"),
    ],
)
def test_rarefaction_plot_rejects_ambiguous_or_invalid_selections(
    kwargs: dict[str, object], message: str
) -> None:
    pytest.importorskip("matplotlib")
    tdata = _tdata()
    tv.diversity.rarefaction_curve(tdata, depths=[2, 5], n_iter=3, seed=3)
    with pytest.raises(Exception, match=message):
        tv.pl.plot_rarefaction(tdata, **kwargs)


def test_beta_rarefaction_plot_renders_pcoa_correlation_and_support() -> None:
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    data = _beta_rarefaction_data()
    axes = tv.pl.beta_rarefaction(data, color="group", error="sd", max_clusters=5)

    assert len(axes) == 3
    assert axes[0].get_title() == "Jackknifed PCoA · sd uncertainty"
    assert axes[1].get_title() == "Trial distance correlation · spearman"
    assert axes[1].images
    assert axes[2].get_title() == "UPGMA base-tree support"
    assert axes[2].patches
    assert tv.pl.plot_beta_rarefaction(data, label_samples=False) is not None
    plt.close("all")


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"components": (0,)}, "exactly two"),
        ({"error": "sem"}, "error"),
        ({"max_clusters": 0}, "max_clusters"),
        ({"color": "missing"}, "not in"),
    ],
)
def test_beta_rarefaction_plot_rejects_invalid_selections(
    kwargs: dict[str, object], message: str
) -> None:
    pytest.importorskip("matplotlib")
    with pytest.raises(Exception, match=message):
        tv.pl.beta_rarefaction(_beta_rarefaction_data(), **kwargs)


def test_beta_rarefaction_plot_rejects_internally_inconsistent_evidence() -> None:
    pytest.importorskip("matplotlib")
    data = _beta_rarefaction_data()
    data.obsm["beta_rarefaction_pcoa"].iloc[0, 0] += 1.0

    with pytest.raises(Exception, match="means must match"):
        tv.pl.beta_rarefaction(data)


@pytest.mark.parametrize("adjusttext_failure", [False, True])
def test_scatter_labels_stagger_tied_points_without_adjusttext(monkeypatch, adjusttext_failure):
    """Missing or failing optional layout must keep every label visible."""
    import sys
    from types import SimpleNamespace

    plt = pytest.importorskip("matplotlib.pyplot")
    from thetaverse.pl.downstream import _annotate_scatter_labels

    def fail_adjustment(*args, **kwargs):
        raise RuntimeError("layout failed")

    module = SimpleNamespace(adjust_text=fail_adjustment) if adjusttext_failure else None
    monkeypatch.setitem(sys.modules, "adjustText", module)
    fig, ax = plt.subplots()
    try:
        _annotate_scatter_labels(ax, ["a", "b", "c"], [0, 0, 0], [1, 1, 1], fontsize=7, alpha=0.9)
        fig.canvas.draw()
        assert [text.get_text() for text in ax.texts] == ["a", "b", "c"]
        boxes = [text.get_window_extent(fig.canvas.get_renderer()) for text in ax.texts]
        assert all(
            not left.overlaps(right) for i, left in enumerate(boxes) for right in boxes[i + 1 :]
        )
    finally:
        plt.close(fig)
