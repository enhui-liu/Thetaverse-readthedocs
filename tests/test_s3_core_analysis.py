"""S3 software and numerical fixtures, never biological positive controls."""

import numpy as np
import pandas as pd
import pytest
from scipy import sparse, stats
from scipy.linalg import orthogonal_procrustes

import thetaverse as tv
from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError


def assay(values=None, *, entity_type="Sample", sparse_input=False):
    values = (
        np.array([[1, 4, 0], [2, 0, 1], [3, 3, 2], [8, 0, 4], [7, 1, 2], [9, 2, 3]], dtype=float)
        if values is None
        else np.asarray(values, dtype=float)
    )
    names = pd.Index([f"s{i}" for i in range(len(values))])
    columns = pd.Index([f"f{i}" for i in range(values.shape[1])])
    obs = pd.DataFrame(
        {"group": ["a"] * (len(values) // 2) + ["b"] * (len(values) - len(values) // 2)},
        index=names,
    )
    kwargs = {
        "obs": obs,
        "entity_type": entity_type,
        "measurement_type": "count",
        "unit": "read_count",
    }
    return (
        SparseThetaData(sparse.csr_matrix(values), obs_names=names, var_names=columns, **kwargs)
        if sparse_input
        else ThetaData(pd.DataFrame(values, index=names, columns=columns), **kwargs)
    )


def arg_inputs():
    hits = pd.DataFrame(
        {
            "sample_id": ["s1"] * 4,
            "locus_id": ["a/g1", "a/g1", "a/g2", "a/g3"],
            "native_id": ["x", "y", "x", "missing"],
            "database": ["D1", "D2", "D1", "D1"],
            "database_version": ["1"] * 4,
            "evidence_id": ["e1", "e2", "e3", "e4"],
            "raw_score": [90, 92, 96, 98],
        }
    )
    mapping = pd.DataFrame(
        {
            "database": ["D1", "D2"],
            "database_version": ["1", "1"],
            "native_id": ["x", "y"],
            "aro_id": ["ARO:3000001"] * 2,
            "drug_class": ["class-a"] * 2,
            "mechanism": [pd.NA, pd.NA],
        }
    )
    return hits, mapping


def test_arg_explicit_versioned_ontology_and_deduplication():
    hits, mapping = arg_inputs()
    resolved = tv.arg.resolve_arg_ontology(hits, mapping, ontology_version="fixture-1")
    assert resolved.mapping_status.tolist() == ["mapped", "mapped", "mapped", "unmapped"]
    result = tv.arg.arg_locus_counts(resolved, screened_samples=["s1", "screened-zero"])
    assert result.X.to_numpy().tolist() == [[2], [0]]
    assert result.entity_type == "Sample" and result.unit == "locus_count"
    assert len(result.uns["arg_evidence"]) == 4
    assert len(result.uns["arg_unmapped"]) == 1
    assert resolved.mechanism.isna().all()
    pd.testing.assert_frame_equal(resolved.attrs["native_hits"], hits)
    # A changed database version must not reuse an accession-only mapping.
    changed = hits.copy()
    changed["database_version"] = "2"
    assert (
        tv.arg.resolve_arg_ontology(changed, mapping, ontology_version="fixture-1")
        .mapping_status.eq("unmapped")
        .all()
    )


@pytest.mark.parametrize("fault", ["alias_conflict", "locus_conflict", "unscreened", "bad_aro"])
def test_arg_unresolved_conflicts_and_unknown_samples_fail(fault):
    hits, mapping = arg_inputs()
    if fault == "alias_conflict":
        mapping = pd.concat([mapping, mapping.iloc[[0]].assign(aro_id="ARO:3000002")])
    if fault == "locus_conflict":
        mapping.loc[1, "aro_id"] = "ARO:3000002"
    if fault == "bad_aro":
        mapping.loc[0, "aro_id"] = "gene_symbol"
    with pytest.raises(ValidationError):
        resolved = tv.arg.resolve_arg_ontology(hits, mapping, ontology_version="fixture-1")
        tv.arg.arg_locus_counts(
            resolved, screened_samples=["other"] if fault == "unscreened" else ["s1"]
        )


def test_arg_performed_empty_needs_explicit_feature_universe():
    hits, mapping = arg_inputs()
    resolved = tv.arg.resolve_arg_ontology(hits.iloc[:0], mapping, ontology_version="fixture-1")
    result = tv.arg.arg_locus_counts(
        resolved, screened_samples=["negative"], features=["ARO:3000001"]
    )
    assert result.X.to_numpy().tolist() == [[0]]
    with pytest.raises(ValidationError):
        tv.arg.arg_locus_counts(resolved, screened_samples=["negative"])


@pytest.mark.parametrize("sparse_input", [False, True])
@pytest.mark.parametrize("allocation", ["weighted", "fractional"])
def test_function_projection_selected_layer_units_and_mass(sparse_input, allocation):
    data = assay([[4, 6, 0], [2, 3, 0]], sparse_input=sparse_input)
    mapping = pd.DataFrame(
        {
            "source_id": ["f0", "f0", "f1"],
            "feature_id": ["K00001", "K00002", "K00002"],
            "weight": [1.0, 3.0, 2.0],
        }
    )
    data.layers["counts"] = data.to_scipy().copy() if sparse_input else data.X.copy()
    data.uns["layer_measurements"] = {"counts": data.uns["thetaspec_measurement"].copy()}
    data.uns["thetaspec_measurement"]["unit"] = "dimensionless"
    mapping.attrs["database_version"] = "fixture-1"
    out = tv.function.project_annotations(
        data,
        mapping,
        input_unit="read_count",
        output_unit="weighted_count",
        layer="counts",
        allocation=allocation,
        unmapped="drop",
    )
    actual = out.to_scipy().toarray() if sparse_input else out.X.to_numpy()
    expected = [[4, 24], [2, 12]] if allocation == "weighted" else [[1, 9], [0.5, 4.5]]
    np.testing.assert_allclose(actual, expected)
    if allocation == "fractional":
        np.testing.assert_allclose(actual.sum(axis=1), [10, 5])
    assert out.uns["annotation_projection"]["mapping_metadata"]["database_version"] == "fixture-1"
    assert isinstance(out, SparseThetaData) == sparse_input
    with pytest.raises(ValidationError):
        tv.function.project_annotations(
            data, mapping, input_unit="read_count", output_unit="x", unmapped="drop"
        )


def test_module_steps_are_coverage_not_abundance():
    annotations = pd.DataFrame(
        {"entity_id": ["m1", "m1", "m1"], "ko": ["K00001", "K00001", "K00003"]}
    )
    definitions = pd.DataFrame(
        {
            "module_id": ["M1"] * 4,
            "step_id": ["s1", "s1", "s2", "s3"],
            "ko": ["K00001", "K00002", "K00003", "K00004"],
        }
    )
    out = tv.function.module_step_coverage(
        annotations,
        definitions,
        screened_entities=["m1", "screened-zero"],
        database_version="fixture-1",
    )
    np.testing.assert_allclose(out.step_coverage, [2 / 3, 0])
    assert out.iloc[0].observed_steps == 2
    assert out.iloc[0].missing_step_ids == ("s3",)
    with pytest.raises(ValidationError):
        tv.function.module_step_coverage(
            annotations, definitions, screened_entities=["other"], database_version="fixture-1"
        )


def test_fractional_projection_reports_unmapped_mass():
    obj = assay([[4, 6, 2]])
    mapping = pd.DataFrame(
        {"source_id": ["f0", "f1"], "feature_id": ["K00001", "K00001"], "weight": [1, 1]}
    )
    out = tv.function.project_annotations(
        obj,
        mapping,
        input_unit="read_count",
        output_unit="allocated_read_count",
        allocation="fractional",
        unmapped="drop",
    )
    assert out.X.to_numpy().tolist() == [[10]]
    assert out.uns["annotation_projection"]["unmapped_mass"].tolist() == [2]
    assert out.X.to_numpy().sum() + out.uns["annotation_projection"]["unmapped_mass"].sum() == 12


def test_mge_half_open_boundaries_scoping_and_source_evidence():
    genes = pd.DataFrame(
        {
            "genome_id": ["m1", "m1", "m2"],
            "contig_id": ["c"] * 3,
            "gene_id": ["g1", "g2", "g1"],
            "start": [0, 10, 0],
            "end": [10, 20, 10],
            "coordinate_system": ["0-based-half-open"] * 3,
            "evidence_id": ["g-e1", "g-e2", "g-e3"],
        }
    )
    native = pd.DataFrame(
        {
            "genome_id": ["m1"],
            "contig_id": ["c"],
            "element_id": ["e1"],
            "start": [6],
            "end": [10],
            "evidence_id": ["m-e1"],
        }
    )
    normalized = tv.mge.normalize_element_intervals(native, coordinate_system="1-based-inclusive")
    pd.testing.assert_frame_equal(native, normalized.attrs["native_intervals"])
    result = tv.mge.link_gene_elements(genes, normalized, min_overlap=0.5)
    assert result.gene_id.tolist() == ["g1"]
    assert result.overlap_bp.tolist() == [5]
    assert result.element_source_evidence_id.tolist() == ["m-e1"]
    assert result.evidence_type.eq("coordinate_overlap").all()
    assert tv.mge.link_gene_elements(genes, normalized, min_overlap=1).empty


@pytest.mark.parametrize("start,end", [(0, 3), (2, 1), (1.1, 5), (np.nan, 8)])
def test_mge_invalid_native_intervals(start, end):
    with pytest.raises(ValidationError):
        tv.mge.normalize_element_intervals(
            pd.DataFrame({"start": [start], "end": [end]}), coordinate_system="1-based-inclusive"
        )


def test_cazyme_counts_methods_domains_and_genes_separately():
    data = pd.DataFrame(
        {
            "genome_id": ["m"] * 5,
            "gene_id": ["g1"] * 4 + ["g2"],
            "family": ["GH5"] * 5,
            "evidence_method": ["HMMER", "HMMER", "HMMER", "DIAMOND", "HMMER"],
            "domain_start": [1, 1, 30, np.nan, 1],
            "domain_end": [20, 20, 50, np.nan, 10],
        }
    )
    out = tv.cazyme.summarize_cazyme_evidence(data, min_methods=2)
    assert out.n_genes.tolist() == [1]
    assert out.n_native_intervals.tolist() == [2]
    assert out.n_evidence_rows.tolist() == [4]
    assert tv.cazyme.summarize_cazyme_evidence(data, min_methods=3).empty
    bad = data.copy()
    bad.loc[0, "domain_end"] = 0
    with pytest.raises(ValidationError):
        tv.cazyme.summarize_cazyme_evidence(bad)


def test_cgc_context_retains_conflicting_predictions_without_gene_duplication():
    cgc = pd.DataFrame(
        {"genome_id": ["m"] * 3, "cluster_id": ["c1", "c1", "c2"], "gene_id": ["g1", "g2", "g3"]}
    )
    sub = pd.DataFrame(
        {
            "genome_id": ["m"] * 2,
            "entity_id": ["c1"] * 2,
            "feature_id": ["cellulose", "xylan"],
            "evidence_method": ["PUL", "vote"],
        }
    )
    out = tv.cazyme.cgc_substrate_context(cgc, sub)
    assert len(out) == 3
    assert out.loc[out.cluster_id.eq("c1"), "gene_ids"].tolist() == [("g1", "g2")] * 2
    assert out.loc[out.cluster_id.eq("c2"), "feature_id"].isna().all()
    with pytest.raises(ValidationError):
        tv.cazyme.cgc_substrate_context(cgc, sub.assign(entity_id="absent"))


@pytest.mark.parametrize("sparse_input", [False, True])
def test_taxon_collapse_preserves_mass_and_measurement(sparse_input):
    data = assay(sparse_input=sparse_input)
    data.var["genus"] = ["A", "A", "B"]
    data.uns["database"] = {"version": "fixture-1"}
    out = tv.taxon.collapse_features(data, by="genus")
    values = out.to_scipy().toarray() if sparse_input else out.X.to_numpy()
    np.testing.assert_allclose(values, [[5, 0], [2, 1], [6, 2], [8, 4], [8, 2], [11, 3]])
    assert out.entity_type == "Sample" and out.unit == "read_count"
    assert out.uns["feature_collapse"]["source_metadata"]["database"]["version"] == "fixture-1"


@pytest.mark.parametrize("fault", [np.nan, np.inf, -1, "invalid"])
def test_mag_quality_filter_refuses_unknown_estimates(fault):
    with pytest.raises(ValidationError):
        tv.mag.filter_mags_by_quality(
            pd.DataFrame({"genome": ["m"], "completeness": [fault], "contamination": [1]})
        )


def test_mag_quality_score_reference_and_screen_not_mimag():
    out = tv.mag.filter_mags_by_quality(
        pd.DataFrame(
            {"genome": ["a", "b", "c"], "completeness": [95, 60, 49], "contamination": [1, 2, 0]}
        ),
        min_score=50,
    )
    assert out.genome.tolist() == ["a", "b"]
    assert out.quality_score.tolist() == [90, 50]


@pytest.mark.parametrize("values", [[0, 0.01, 0.01, 0.2, 1, np.nan], [[0.01, 0.1], [0.05, 0.9]]])
def test_bh_matches_scipy_with_nan_and_shape(values):
    values = np.array(values, dtype=float)
    actual = tv.stats.benjamini_hochberg(values)
    mask = np.isfinite(values)
    np.testing.assert_allclose(
        actual[mask], stats.false_discovery_control(values[mask]), rtol=1e-13
    )
    assert np.isnan(actual[~mask]).all() and actual.shape == values.shape


@pytest.mark.parametrize("value", [-0.1, 1.1, np.inf, -np.inf])
def test_invalid_pvalue_is_not_clipped_into_a_valid_result(value):
    with pytest.raises(ValidationError):
        tv.stats.benjamini_hochberg(np.array([value]))


@pytest.mark.parametrize("method", ["permanova", "anosim", "permdisp"])
def test_zero_permutations_and_seeded_reproducibility(method):
    data = assay()
    tv.diversity.beta_diversity(data, metric="euclidean")
    fn = getattr(tv.stats, method)
    no_test = fn(data, group_key="group", distance_key="euclidean", permutations=0, inplace=False)
    assert np.isnan(no_test.pvalue)
    a = fn(
        data, group_key="group", distance_key="euclidean", permutations=39, seed=9, inplace=False
    )
    b = fn(
        data, group_key="group", distance_key="euclidean", permutations=39, seed=9, inplace=False
    )
    pd.testing.assert_series_equal(a, b)
    assert a.pvalue >= 1 / 40


@pytest.mark.parametrize("value", [-1, True, 2.5])
@pytest.mark.parametrize("method", ["permanova", "anosim", "mantel", "procrustes"])
def test_invalid_permutations_fail_at_public_entry(value, method):
    data = assay()
    with pytest.raises(ValidationError):
        if method in {"mantel", "procrustes"}:
            getattr(tv.stats, method)(data, data, permutations=value)
        else:
            getattr(tv.stats, method)(data, group_key="group", permutations=value)


@pytest.mark.parametrize(
    "method",
    [
        "permanova",
        "anosim",
        "permdisp",
        "differential_abundance",
        "alpha_group_significance",
        "mantel",
        "procrustes",
    ],
)
def test_mag_rows_are_not_sample_replicates(method):
    data = assay(entity_type="MAG")
    tv.diversity.beta_diversity(data)
    with pytest.raises(ValidationError, match="Sample"):
        if method in {"mantel", "procrustes"}:
            getattr(tv.stats, method)(data, data, permutations=0)
        else:
            getattr(tv.stats, method)(data, group_key="group")


@pytest.mark.parametrize("sparse_input", [False, True])
def test_fractional_chao1_rejected_by_curated_entry(sparse_input):
    data = assay([[0.9, 1.2, 5]], sparse_input=sparse_input)
    with pytest.raises(ValidationError, match="integer counts"):
        tv.stats.alpha_diversity(data, metric="chao1", inplace=False)
    with pytest.warns(UserWarning, match="rounds"):
        assert tv.diversity.chao1(np.array([[0.9, 1.2, 5]]))[0] == 4


def test_integer_percentages_do_not_become_chao1_counts():
    obj = assay([[50, 25, 25]])
    obj.uns["thetaspec_measurement"]["unit"] = "percent"
    with pytest.raises(ValidationError, match="count-scale"):
        tv.stats.alpha_diversity(obj, metric="chao1", inplace=False)


def test_procrustes_correlation_matches_independent_orthogonal_fit():
    rng = np.random.default_rng(42)
    x, y = rng.normal(size=(8, 3)), rng.normal(size=(8, 3))
    a, b = assay(np.abs(x)), assay(np.abs(y))
    a.obsm["custom"] = pd.DataFrame(x, index=a.obs_names)
    b.obsm["custom"] = pd.DataFrame(y, index=b.obs_names)
    result = tv.stats.procrustes(a, b, key="custom", n_components=3, permutations=0)
    xc = x - x.mean(axis=0)
    yc = y - y.mean(axis=0)
    xc /= np.linalg.norm(xc)
    yc /= np.linalg.norm(yc)
    _, scale = orthogonal_procrustes(yc, xc)
    assert result.statistic == pytest.approx(scale, abs=1e-13)
    assert result.disparity == pytest.approx(2 * (1 - scale), abs=1e-13)


def test_dense_and_sparse_mantel_share_validation():
    for sparse_input in [False, True]:
        data = assay(sparse_input=sparse_input)
        tv.diversity.beta_diversity(data, metric="euclidean")
        data.obsp["euclidean"].iloc[0, 1] = np.inf
        with pytest.raises(ValidationError, match="finite"):
            tv.stats.mantel(data, data, key="euclidean", compute=False, permutations=0)


def test_geometric_median_does_not_stop_at_a_nonoptimal_coincident_point():
    from thetaverse.diversity._stats import _spatial_median

    points = np.array([[0, 0], [4, 0], [-1, 0], [-1, 0], [-2, 0]], dtype=float)
    # The centroid is a data point, but the one-dimensional median is -1.
    np.testing.assert_allclose(_spatial_median(points), [-1, 0], atol=1e-10)


def test_existing_plot_spec_replays_with_observation_and_layer_units():
    pytest.importorskip("matplotlib")
    obj = assay(entity_type="MAG")
    obj.layers["fraction"] = obj.X.div(obj.X.sum(axis=1), axis=0)
    obj.uns["layer_measurements"] = {
        "fraction": {**obj.uns["thetaspec_measurement"], "unit": "fraction"}
    }
    specification = tv.pl.spec("abundance_bar", top_n=3, layer="fraction")
    restored = tv.pl.PlotSpec.from_json(specification.to_json())
    ax = restored.render(obj)
    assert ax.get_xlabel() == "MAG"
    assert ax.get_ylabel() == "fraction"
    np.testing.assert_allclose(
        [bar.get_height() for bar in ax.patches],
        list(obj.layers["fraction"].iloc[:, 0])
        + list(obj.layers["fraction"].iloc[:, 1])
        + list(obj.layers["fraction"].iloc[:, 2]),
    )
    import matplotlib.pyplot as plt

    plt.close(ax.figure)


@pytest.mark.parametrize("permanent", [False, True])
def test_mag_fasta_export_uses_bounded_windows_lock_recovery(tmp_path, monkeypatch, permanent):
    from pathlib import Path

    from thetaverse.io import _serialize

    source = tmp_path / "source.fa"
    source.write_text(">c1 native header\nACGT\n")
    assignments = pd.DataFrame(
        {"sample": ["s1"], "sequence_id": ["c1"], "bin_id": ["b1"], "length": [4]}
    )
    destination = tmp_path / "bins"
    original = Path.replace
    attempts = []

    def replace(path, target):
        if target == destination:
            attempts.append(1)
            if permanent or len(attempts) < 3:
                error = PermissionError("constructed Windows directory lock")
                error.winerror = 5
                raise error
        return original(path, target)

    monkeypatch.setattr(Path, "replace", replace)
    monkeypatch.setattr(_serialize.time, "sleep", lambda _: None)
    if permanent:
        with pytest.raises(PermissionError):
            tv.mag.write_fasta_bins(assignments, source, destination)
        assert len(attempts) == 6 and not destination.exists()
    else:
        tv.mag.write_fasta_bins(assignments, source, destination)
        assert len(attempts) == 3
        assert (destination / "b1.fasta").read_text() == ">c1 native header\nACGT\n"
