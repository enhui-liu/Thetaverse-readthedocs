"""Result key constants, getters, settings, and provenance gate."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse import differential, diversity, ml, ordination, pp
from thetaverse.core import keys as K
from thetaverse.core.getters import (
    get_alpha_diversity,
    get_alpha_group_significance,
    get_ancom,
    get_ancombc,
    get_ancombc_global,
    get_beta_group_significance,
    get_classifier_permutation_importance,
    get_differential_abundance,
    get_distance,
    get_generalized_mixed_effects,
    get_generalized_mixed_effects_screen,
    get_ordination,
    get_permdisp,
    get_rank_features_groups,
)
from thetaverse.core.logging import LOGGER_NAME, VERBOSITY_LEVELS
from thetaverse.datasets import toy_taxonomy


def test_key_string_stability() -> None:
    """Historical default key strings must not change under centralisation."""
    assert K.ALPHA_DIVERSITY == "alpha_diversity"
    assert K.ALPHA_GROUP_SIGNIFICANCE == "alpha_group_significance"
    assert K.BETA_GROUP_SIGNIFICANCE == "beta_group_significance"
    assert K.DIFFERENTIAL_ABUNDANCE == "differential_abundance"
    assert K.ANCOMBC == "ancombc"
    assert K.ANCOMBC_GLOBAL == "ancombc_global"
    assert K.RANK_FEATURES_GROUPS == "rank_features_groups"
    assert K.PCOA == "pcoa"
    assert K.LAYER_COUNTS == "counts"
    assert K.LAYER_RCLR == "rclr"
    assert K.LAYER_PRESENCE_ABSENCE == "presence_absence"
    assert K.BRAYCURTIS == "braycurtis"


def test_getters_after_analysis() -> None:
    tdata = toy_taxonomy(n_samples=12, n_features=16, seed=3)
    tdata = pp.relative_abundance(tdata)
    diversity.alpha_diversity(tdata, metric=["shannon"], inplace=True)
    diversity.beta_diversity(tdata, metric="braycurtis", inplace=True)
    ordination.pcoa(tdata, n_components=2, inplace=True)
    differential.differential_abundance(tdata, group_key="group", method="wilcoxon", inplace=True)
    ml.rank_features_groups(tdata, group_key="group", min_group_size=3, inplace=True)
    positive = tdata.copy()
    positive.X = positive.X + 1.0
    differential.ancom(positive, group_key="group", min_group_size=2, inplace=True)

    alpha = get_alpha_diversity(tdata)
    assert isinstance(alpha, pd.DataFrame)
    assert "shannon" in alpha.columns

    coords = get_ordination(tdata)
    assert coords.shape[0] == tdata.n_obs

    dist = get_distance(tdata)
    assert dist.shape == (tdata.n_obs, tdata.n_obs)

    da = get_differential_abundance(tdata)
    assert "qvalue" in da.columns or "pvalue" in da.columns
    ranked = get_rank_features_groups(tdata)
    assert ranked is not None and {"group", "feature", "qvalue"} <= set(ranked.columns)
    assert get_ancom(positive) is not None

    backend = pytest.importorskip("skbio.stats.composition")
    if not callable(getattr(backend, "ancombc", None)):
        pytest.skip("installed scikit-bio is older than 0.7.1")
    differential.ancombc(positive, formula="group", max_iter=10, inplace=True)
    assert get_ancombc(positive) is not None
    assert get_ancombc_global(positive, required=False) is None

    diversity.alpha_group_significance(tdata, group_key="group", pairwise=False, inplace=True)
    alpha_groups = get_alpha_group_significance(tdata)
    assert alpha_groups is not None and alpha_groups.iloc[0]["comparison"] == "global"

    diversity.beta_group_significance(
        tdata, group_key="group", permutations=2, pairwise=False, inplace=True
    )
    beta_groups = get_beta_group_significance(tdata)
    assert beta_groups is not None and beta_groups.iloc[0]["comparison"] == "global"

    # The dispersion companion is available through the same typed accessor.
    diversity.permdisp(tdata, group_key="group", permutations=9, seed=1, inplace=True)
    assert get_permdisp(tdata)["method"] == "PERMDISP"


def test_top_level_getters() -> None:
    tdata = toy_taxonomy(n_samples=8, n_features=10, seed=4)
    diversity.alpha_diversity(tdata, inplace=True)
    table = tv.get_alpha_diversity(tdata)
    assert table is not None
    assert tv.keys.ALPHA_DIVERSITY == "alpha_diversity"


def test_classifier_permutation_importance_getter_returns_table() -> None:
    pytest.importorskip("sklearn")
    data = tv.datasets.toy_taxonomy(n_samples=8, n_features=5, seed=4)
    tv.ml.fit_classifier(data, group_key="group", normalization="none", seed=2)
    tv.ml.classifier_permutation_importance(data, group_key="group", n_repeats=1, seed=2)
    table = get_classifier_permutation_importance(data)
    assert table is not None and "importance_mean" in table.columns
    assert tv.get_classifier_permutation_importance(data) is not None


def test_generalized_mixed_effects_getter_returns_auditable_mapping() -> None:
    data = tv.datasets.toy_taxonomy(n_samples=12, n_features=4, seed=22)
    data.obs["subject"] = [f"p{i // 3}" for i in range(12)]
    data.obs["time"] = np.tile([0.0, 1.0, 2.0], 4)
    data.obs["detected"] = [0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 1, 1]
    tv.longitudinal.generalized_mixed_effects(
        data,
        subject="subject",
        time="time",
        metric="detected",
        max_iter=100,
        inplace=True,
    )
    stored = get_generalized_mixed_effects(data)
    assert stored is not None
    assert stored["diagnostics"]["family"] == "binomial"
    assert tv.get_generalized_mixed_effects(data)["coefficients"].shape[0] >= 2


def test_generalized_mixed_effects_screen_getter_returns_status_table() -> None:
    data = tv.datasets.toy_taxonomy(n_samples=12, n_features=4, seed=23)
    data.obs["subject"] = [f"p{i // 3}" for i in range(12)]
    data.obs["time"] = np.tile([0.0, 1.0, 2.0], 4)
    result = tv.longitudinal.generalized_mixed_effects_screen(
        data,
        subject="subject",
        time="time",
        features=tuple(data.var_names[:2]),
        family="poisson",
        max_iter=100,
        inplace=True,
    )
    stored = get_generalized_mixed_effects_screen(data)
    assert stored is not None
    assert stored["feature_summary"].shape[0] == 2
    assert stored["diagnostics"]["n_features_requested"] == 2
    assert tv.get_generalized_mixed_effects_screen(data)["coefficients"].equals(result.coefficients)


def test_track_provenance_gate() -> None:
    tdata = toy_taxonomy(n_samples=6, n_features=8, seed=5)
    before = len(tdata.provenance)
    tv.settings.track_provenance = False
    try:
        tdata.record("test.should_skip", x=1)
        assert len(tdata.provenance) == before
        # Direct append still works (merge / load path).
        from thetaverse.core.provenance import ProvenanceRecord

        tdata.provenance.append(ProvenanceRecord.create("test.forced"))
        assert len(tdata.provenance) == before + 1
    finally:
        tv.settings.track_provenance = True


def test_verbosity_sets_logger_level() -> None:
    logger = logging.getLogger(LOGGER_NAME)
    try:
        tv.settings.verbosity = 3
        assert logger.level == VERBOSITY_LEVELS[3]
        tv.settings.verbosity = 0
        assert logger.level == VERBOSITY_LEVELS[0]
    finally:
        tv.settings.verbosity = 1


def test_verbosity_rejects_out_of_range() -> None:
    with pytest.raises(ValueError, match="verbosity"):
        tv.settings.verbosity = 9


def test_tl_defaults_use_key_constants() -> None:
    """Default key_added on public tl functions match keys module strings."""
    import inspect

    from thetaverse.differential import differential_abundance
    from thetaverse.diversity import alpha_diversity, anosim, permanova, permdisp
    from thetaverse.ml import rank_features_groups
    from thetaverse.ordination import pcoa
    from thetaverse.pp import highly_variable_features

    assert inspect.signature(alpha_diversity).parameters["key_added"].default == K.ALPHA_DIVERSITY
    assert (
        inspect.signature(differential_abundance).parameters["key_added"].default
        == K.DIFFERENTIAL_ABUNDANCE
    )
    assert (
        inspect.signature(rank_features_groups).parameters["key_added"].default
        == K.RANK_FEATURES_GROUPS
    )
    assert inspect.signature(pcoa).parameters["key_added"].default == K.PCOA
    assert inspect.signature(permanova).parameters["key_added"].default == K.PERMANOVA
    assert inspect.signature(anosim).parameters["key_added"].default == K.ANOSIM
    assert inspect.signature(permdisp).parameters["key_added"].default == K.PERMDISP
    assert (
        inspect.signature(highly_variable_features).parameters["key_added"].default
        == K.HIGHLY_VARIABLE
    )
