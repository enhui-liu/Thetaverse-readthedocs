"""New community-ecology, filtering and rarefaction features."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse import diversity, ordination, pp
from thetaverse.core import ThetaData, resolve_seed
from thetaverse.core.config import settings
from thetaverse.datasets import toy_counts, toy_taxonomy


def test_resolve_seed_uses_settings() -> None:
    settings.random_state = 7
    try:
        assert resolve_seed(None) == 7
        assert resolve_seed(3) == 3
    finally:
        settings.random_state = 0


def test_core_microbiome_and_top_features() -> None:
    tdata = toy_taxonomy(n_samples=16, n_features=20, seed=11)
    core = diversity.core_microbiome(tdata, prevalence=0.25, inplace=True)
    assert "is_core" in core.columns
    assert "core_microbiome" in tdata.uns
    assert "core_microbiome_is_core" in tdata.var.columns

    top = diversity.top_features(tdata, n=5, by="mean", inplace=True)
    assert len(top) == 5
    assert top["score"].is_monotonic_decreasing or top["score"].iloc[0] >= top["score"].iloc[-1]


def test_core_by_group() -> None:
    tdata = toy_taxonomy(n_samples=16, n_features=12, seed=12)
    table = diversity.core_microbiome(tdata, prevalence=0.5, group_key="group", inplace=False)
    assert "is_core_any" in table.columns
    assert any(c.startswith("prevalence_") for c in table.columns)


def test_community_helpers_feature_chunked_match_whole_table() -> None:
    """Feature windows preserve grouped core flags and ranking scores."""
    whole_data = toy_taxonomy(n_samples=16, n_features=20, seed=11)
    chunked_data = toy_taxonomy(n_samples=16, n_features=20, seed=11)
    whole_core = diversity.core_microbiome(
        whole_data, prevalence=0.25, group_key="group", inplace=False
    )
    chunked_core = diversity.core_microbiome(
        chunked_data,
        prevalence=0.25,
        group_key="group",
        chunk_size=5,
        inplace=False,
    )
    pd.testing.assert_frame_equal(chunked_core, whole_core)
    for by in ("mean", "sum", "prevalence", "variance", "max"):
        pd.testing.assert_frame_equal(
            diversity.top_features(whole_data, n=10, by=by, inplace=False),
            diversity.top_features(chunked_data, n=10, by=by, chunk_size=5, inplace=False),
        )


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_community_helpers_reject_invalid_chunk_size(chunk_size: object) -> None:
    data = toy_taxonomy(n_samples=4, n_features=5, seed=21)
    with pytest.raises(Exception, match="chunk_size"):
        diversity.core_microbiome(data, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(Exception, match="chunk_size"):
        diversity.top_features(data, chunk_size=chunk_size)  # type: ignore[arg-type]


def test_community_helpers_chunked_dense_backed_roundtrip(tmp_path) -> None:
    """Wide community summaries accept a dense mmap-backed source."""
    from thetaverse.io import load_tdata, save_tdata

    source = toy_taxonomy(n_samples=8, n_features=12, seed=31)
    backed = load_tdata(save_tdata(source, tmp_path / "community-backed", backed=True), backed=True)
    try:
        core = diversity.core_microbiome(backed, prevalence=0.25, chunk_size=3, inplace=False)
        top = diversity.top_features(backed, n=5, by="mean", chunk_size=3, inplace=False)
        report = pp.quality_report(backed, chunk_size=3)
        filtered = pp.filter_samples(backed, min_features=1, chunk_size=3)
        dropped = pp.drop_empty(backed, axis="both", chunk_size=3)
        normalized = pp.normalize_total(backed, target_sum=100.0, chunk_size=3)
        relative = pp.relative_abundance(backed, percent=True, chunk_size=3)
        logged = pp.log_transform(backed, base=2, chunk_size=3)
        scaled = pp.scale_features(backed, chunk_size=3)
        clr_values = pp.clr(backed, pseudocount=1.0, chunk_size=3)
        ilr_values = pp.ilr(backed, chunk_size=3)
        assert len(core) == backed.n_vars
        assert top.index.isin(backed.var_names).all()
        assert report.index.tolist() == backed.obs_names.tolist()
        assert filtered.obs_names.tolist() == backed.obs_names.tolist()
        assert filtered.provenance[-1].parameters["chunk_size"] == 3
        assert dropped.shape == backed.shape
        assert normalized.shape == backed.shape
        assert normalized.provenance[-1].parameters["chunk_size"] == 3
        assert relative.shape == backed.shape
        assert relative.provenance[-1].parameters["chunk_size"] == 3
        assert logged.provenance[-1].parameters["chunk_size"] == 3
        assert scaled.provenance[-1].parameters["chunk_size"] == 3
        assert clr_values.provenance[-1].parameters["chunk_size"] == 3
        assert ilr_values.shape == (backed.n_obs, backed.n_vars - 1)
        assert ilr_values.provenance[-1].parameters["chunk_size"] == 3
    finally:
        backed.close()


def test_rclr_chunked_dense_backed_roundtrip(tmp_path) -> None:
    pytest.importorskip("skbio.stats.composition")
    from thetaverse.io import load_tdata, save_tdata

    source = toy_taxonomy(n_samples=8, n_features=12, seed=31)
    path = save_tdata(source, tmp_path / "rclr-backed", backed=True)
    backed = load_tdata(path, backed=True)
    try:
        result = pp.rclr(backed, chunk_size=3)
        assert result.shape == source.shape
        assert result.provenance[-1].parameters["chunk_size"] == 3
    finally:
        backed.close()


def test_rarefaction_curve() -> None:
    tdata = toy_counts(n_samples=8, n_features=15, depth=800, seed=13)
    table = diversity.rarefaction_curve(
        tdata, n_depths=5, n_iter=3, metric="observed", seed=0, inplace=True
    )
    assert {"sample", "depth", "value"}.issubset(table.columns)
    assert "rarefaction" in tdata.uns
    assert "rarefaction_iterations" in tdata.uns
    assert tdata.uns["rarefaction_metadata"]["sampling"] == ("hypergeometric_without_replacement")
    # Deeper rarefaction should not decrease observed richness on average
    means = table.groupby("depth")["value"].mean()
    assert means.iloc[-1] >= means.iloc[0] - 1e-6


def test_rarefaction_curve_observation_chunked_matches_whole_table() -> None:
    """Windowed curve preparation preserves every seeded iteration."""
    whole_data = toy_counts(n_samples=8, n_features=15, depth=800, seed=13)
    chunked_data = toy_counts(n_samples=8, n_features=15, depth=800, seed=13)
    whole = diversity.rarefaction_curve(
        whole_data,
        n_depths=5,
        n_iter=3,
        metric=("observed", "shannon"),
        seed=0,
        inplace=True,
    )
    chunked = diversity.rarefaction_curve(
        chunked_data,
        n_depths=5,
        n_iter=3,
        metric=("observed", "shannon"),
        seed=0,
        chunk_size=2,
        inplace=True,
    )
    pd.testing.assert_frame_equal(chunked, whole)
    pd.testing.assert_frame_equal(
        chunked_data.uns["rarefaction_iterations"],
        whole_data.uns["rarefaction_iterations"],
    )
    assert chunked_data.uns["rarefaction_metadata"]["chunk_size"] == 2


def test_rarefaction_is_without_replacement_and_retains_every_draw() -> None:
    data = ThetaData(
        pd.DataFrame(
            [[1, 1], [2, 0]],
            index=["balanced", "single"],
            columns=["f1", "f2"],
        )
    )
    table = diversity.rarefaction_curve(
        data,
        depths=[2],
        metric=("observed_features", "shannon", "simpson"),
        n_iter=12,
        seed=4,
    )
    balanced = table.loc[(table["sample"] == "balanced") & (table["metric"] == "observed")]
    assert balanced["value"].item() == 2.0
    assert balanced["value_sd"].item() == 0.0
    iterations = data.uns["rarefaction_iterations"]
    balanced_draws = iterations.loc[
        (iterations["sample"] == "balanced") & (iterations["metric"] == "observed"),
        "value",
    ]
    assert len(balanced_draws) == 12
    assert balanced_draws.eq(2.0).all()
    assert set(table["metric"]) == {"observed", "shannon", "simpson"}


def test_rarefaction_with_replacement_is_explicit_and_can_redraw_a_feature() -> None:
    data = ThetaData(pd.DataFrame([[1, 1]], index=["sample"], columns=["f1", "f2"]))
    table = diversity.rarefaction_curve(
        data,
        depths=[2],
        n_iter=100,
        with_replacement=True,
        seed=9,
    )
    assert table["value"].item() < 2.0
    assert data.uns["rarefaction_metadata"]["sampling"] == ("multinomial_with_replacement")
    assert data.uns["rarefaction_iterations"]["value"].eq(1.0).any()


def test_rarefaction_explicit_depths_allow_shallow_curves_to_stop() -> None:
    data = ThetaData(
        pd.DataFrame(
            [[1, 1], [3, 2]],
            index=["shallow", "deep"],
            columns=["f1", "f2"],
        )
    )
    table = diversity.rarefaction_curve(data, depths=[2, 5], n_iter=3, seed=2)
    assert table[["sample", "depth"]].values.tolist() == [
        ["shallow", 2],
        ["deep", 2],
        ["deep", 5],
    ]
    assert data.uns["rarefaction_metadata"]["eligible_samples_by_depth"] == {
        "2": 2,
        "5": 1,
    }


def test_rarefaction_rejects_fractional_counts_instead_of_rounding() -> None:
    data = ThetaData(pd.DataFrame([[1.5, 2.5]], index=["sample"], columns=["f1", "f2"]))
    with pytest.raises(Exception, match="requires integer counts"):
        diversity.rarefaction_curve(data, depths=[2], n_iter=2)
    assert data.uns == {}


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"n_iter": 0}, "n_iter"),
        ({"n_depths": 0}, "n_depths"),
        ({"with_replacement": "yes"}, "with_replacement"),
        ({"confidence_level": 1.0}, "confidence_level"),
        ({"metric": []}, "metric"),
        ({"depths": [1.5]}, "depths"),
        ({"chunk_size": 0}, "chunk_size"),
    ],
)
def test_rarefaction_rejects_invalid_parameters(kwargs: dict[str, object], message: str) -> None:
    data = ThetaData(pd.DataFrame([[4, 2]], index=["sample"], columns=["f1", "f2"]))
    with pytest.raises(Exception, match=message):
        diversity.rarefaction_curve(data, **kwargs)


def test_rarefaction_iteration_summary_matches_raw_evidence() -> None:
    data = ThetaData(pd.DataFrame([[4, 3, 2]], index=["sample"], columns=["f1", "f2", "f3"]))
    summary = diversity.rarefaction_curve(
        data,
        depths=[4],
        n_iter=9,
        metric=("observed", "chao1", "pielou", "invsimpson"),
        confidence_level=0.8,
        seed=11,
    )
    raw = data.uns["rarefaction_iterations"]
    for metric, subset in raw.groupby("metric", sort=False):
        row = summary.loc[summary["metric"] == metric].iloc[0]
        values = subset["value"].to_numpy(dtype=float)
        assert row["value"] == pytest.approx(values.mean())
        assert row["value_sd"] == pytest.approx(values.std(ddof=0))
        assert row["value_ci_lower"] == pytest.approx(np.quantile(values, 0.1))
        assert row["value_ci_upper"] == pytest.approx(np.quantile(values, 0.9))


def test_filter_obs_and_var() -> None:
    tdata = toy_taxonomy(n_samples=12, n_features=10, seed=14)
    cases = pp.filter_obs(tdata, group="group_0")
    assert (cases.obs["group"] == "group_0").all()
    assert cases.n_obs == 6

    # add var column then filter
    tdata.var["keep"] = [True] * 5 + [False] * 5
    kept = pp.filter_var(tdata, keep=True)
    assert kept.n_vars == 5


def test_nmds_runs() -> None:
    pytest.importorskip("sklearn")
    tdata = toy_taxonomy(n_samples=12, n_features=15, seed=15)
    pp.relative_abundance(tdata, copy=False)
    diversity.beta_diversity(tdata, metric="braycurtis", inplace=True)
    coords = ordination.nmds(tdata, n_components=2, seed=0, inplace=True)
    assert coords.shape == (12, 2)
    assert "nmds" in tdata.obsm


def test_permanova_respects_settings_seed() -> None:
    tdata = toy_taxonomy(n_samples=16, n_features=12, seed=16)
    pp.relative_abundance(tdata, copy=False)
    diversity.beta_diversity(tdata, inplace=True)
    settings.random_state = 99
    try:
        a = diversity.permanova(tdata, group_key="group", permutations=49, inplace=False)
        b = diversity.permanova(tdata, group_key="group", permutations=49, inplace=False)
        assert a["pvalue"] == b["pvalue"]
    finally:
        settings.random_state = 0
