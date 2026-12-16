"""Typed accessors for results stored on a :class:`~thetaverse.core.ThetaData`.

Prefer these helpers over reading ``tdata.uns[...]`` by hand so call sites
stay robust when key names are centralised in :mod:`thetaverse.core.keys`.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import pandas as pd

from . import keys as K
from ._bridge import ThetaDataLike, coerce_tdata
from .exceptions import ValidationError
from .thetadata import ThetaData

__all__ = [
    "get_uns_frame",
    "get_alpha_diversity",
    "get_alpha_group_significance",
    "get_beta_group_significance",
    "get_ordination",
    "get_differential_abundance",
    "get_ancom",
    "get_ancombc",
    "get_ancombc_global",
    "get_structural_zeros",
    "get_dirmult_ttest",
    "get_dirmult_lme",
    "get_generalized_mixed_effects",
    "get_generalized_mixed_effects_screen",
    "get_time_varying_exposure_effects",
    "get_nonlinear_mixed_effects",
    "get_prospective_cohort_classification",
    "get_predefined_split_classification",
    "get_classifier_model",
    "get_classifier_predictions",
    "get_classifier_permutation_importance",
    "get_rank_features_groups",
    "get_feature_scores",
    "get_distance",
    "get_permanova",
    "get_anosim",
    "get_permdisp",
    "get_cooccurrence_network",
]


def _as_tdata(obj: ThetaDataLike) -> ThetaData:
    return coerce_tdata(obj) if not isinstance(obj, ThetaData) else obj


def get_uns_frame(
    tdata: ThetaDataLike,
    key: str,
    *,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return ``tdata.uns[key]`` as a DataFrame.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData.
    key
        Key in ``uns``.
    required
        If true (default), raise when the key is missing or not a DataFrame.
        If false, return ``None`` when missing.

    Raises
    ------
    KeyError
        Missing key and ``required`` is true.
    ValidationError
        Value exists but is not a DataFrame.
    """
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No result {key!r} in uns. Available: {sorted(tdata.uns)}. "
                "Run the corresponding tl function first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a DataFrame")
    return value


def get_alpha_diversity(
    tdata: ThetaDataLike,
    *,
    key: str = K.ALPHA_DIVERSITY,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the alpha-diversity table written by :func:`~thetaverse.diversity.alpha_diversity`."""
    return get_uns_frame(tdata, key, required=required)


def get_alpha_group_significance(
    tdata: ThetaDataLike,
    *,
    key: str = K.ALPHA_GROUP_SIGNIFICANCE,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the alpha-group significance table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_beta_group_significance(
    tdata: ThetaDataLike,
    *,
    key: str = K.BETA_GROUP_SIGNIFICANCE,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the beta-diversity group-significance table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_ordination(
    tdata: ThetaDataLike,
    *,
    key: str = K.PCOA,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return ordination coordinates from ``obsm[key]`` (default PCoA)."""
    tdata = _as_tdata(tdata)
    if key not in tdata.obsm:
        if required:
            raise KeyError(
                f"No ordination {key!r} in obsm. Available: {sorted(tdata.obsm)}. "
                "Run ordination.pcoa or ordination.pca first."
            )
        return None
    return tdata.obsm[key]


def get_differential_abundance(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIFFERENTIAL_ABUNDANCE,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the differential-abundance table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_ancom(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANCOM,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the primary ANCOM W-statistic table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_ancombc(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANCOMBC,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the primary ANCOM-BC feature/covariate table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_ancombc_global(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANCOMBC_GLOBAL,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the optional ANCOM-BC global grouping table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_structural_zeros(
    tdata: ThetaDataLike,
    *,
    key: str = K.STRUCTURAL_ZEROS,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the feature-by-group structural-zero boolean table from ``uns``."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(f"No structural-zero result {key!r} in uns")
        return None
    value = tdata.uns[key]
    if not isinstance(value, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a DataFrame")
    return value


def get_dirmult_ttest(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIRMULT_TTEST,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the Dirichlet-multinomial differential table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_dirmult_lme(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIRMULT_LME,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the Dirichlet-multinomial mixed-effects table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_generalized_mixed_effects(
    tdata: ThetaDataLike,
    *,
    key: str = K.GENERALIZED_MIXED_EFFECTS,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the auditable generalized mixed-effects result mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No generalized mixed-effects result {key!r} in uns. "
                "Run longitudinal.generalized_mixed_effects first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_time_varying_exposure_effects(
    tdata: ThetaDataLike,
    *,
    key: str = K.TIME_VARYING_EXPOSURE,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the auditable time-varying exposure model mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No time-varying exposure result {key!r} in uns. "
                "Run longitudinal.time_varying_exposure_effects first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_nonlinear_mixed_effects(
    tdata: ThetaDataLike,
    *,
    key: str = K.NONLINEAR_MIXED_EFFECTS,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the auditable named nonlinear mixed-effects result mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No nonlinear mixed-effects result {key!r} in uns. "
                "Run longitudinal.nonlinear_mixed_effects first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_prospective_cohort_classification(
    tdata: ThetaDataLike,
    *,
    key: str = K.PROSPECTIVE_COHORT_CLASSIFICATION,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the temporally held-out prospective-classification mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No prospective cohort result {key!r} in uns. "
                "Run ml.prospective_cohort_classify first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_predefined_split_classification(
    tdata: ThetaDataLike,
    *,
    key: str = K.PREDEFINED_SPLIT_CLASSIFICATION,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the explicitly predeclared train/test classification mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No predefined split classification result {key!r} in uns. "
                "Run ml.predefined_split_classify first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_classifier_model(
    tdata: ThetaDataLike,
    *,
    key: str = K.CLASSIFIER_MODEL,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return a portable classifier artifact mapping.

    Use :func:`thetaverse.ml.predict_classifier` or
    :func:`thetaverse.ml.load_classifier` when integrity verification is
    required before consuming the artifact.
    """
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(f"No classifier model {key!r} in uns. Run ml.fit_classifier first.")
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_classifier_predictions(
    tdata: ThetaDataLike,
    *,
    key: str = K.CLASSIFIER_PREDICTIONS,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return predictions written by :func:`thetaverse.ml.predict_classifier`."""
    return get_uns_frame(tdata, key, required=required)


def get_classifier_permutation_importance(
    tdata: ThetaDataLike,
    *,
    key: str = K.CLASSIFIER_PERMUTATION_IMPORTANCE,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the model-agnostic classifier permutation-importance table."""
    return get_uns_frame(tdata, key, required=required)


def get_generalized_mixed_effects_screen(
    tdata: ThetaDataLike,
    *,
    key: str = K.GENERALIZED_MIXED_EFFECTS_SCREEN,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the feature-wise generalized mixed-effects screen mapping."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No generalized mixed-effects screen {key!r} in uns. "
                "Run longitudinal.generalized_mixed_effects_screen first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value


def get_rank_features_groups(
    tdata: ThetaDataLike,
    *,
    key: str = K.RANK_FEATURES_GROUPS,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the per-group feature ranking table from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_feature_scores(
    tdata: ThetaDataLike,
    *,
    key: str = K.FEATURE_SCORES,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return the sample-indexed feature-set scores from ``uns``."""
    return get_uns_frame(tdata, key, required=required)


def get_distance(
    tdata: ThetaDataLike,
    *,
    key: str = K.BRAYCURTIS,
    required: bool = True,
) -> pd.DataFrame | None:
    """Return a sample-by-sample distance matrix from ``obsp[key]``."""
    tdata = _as_tdata(tdata)
    if key not in tdata.obsp:
        if required:
            raise KeyError(
                f"No distance matrix {key!r} in obsp. Available: {sorted(tdata.obsp)}. "
                "Run diversity.beta_diversity first."
            )
        return None
    return tdata.obsp[key]


def get_permanova(
    tdata: ThetaDataLike,
    *,
    key: str = K.PERMANOVA,
    required: bool = True,
) -> Any:
    """Return the PERMANOVA result stored in ``uns[key]`` (often a Series/dict)."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No permanova result {key!r} in uns. Run diversity.permanova first. "
                f"Available: {sorted(tdata.uns)}"
            )
        return None
    return tdata.uns[key]


def get_anosim(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANOSIM,
    required: bool = True,
) -> Any:
    """Return the ANOSIM result stored in ``uns[key]``."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No anosim result {key!r} in uns. Run diversity.anosim first. "
                f"Available: {sorted(tdata.uns)}"
            )
        return None
    return tdata.uns[key]


def get_permdisp(
    tdata: ThetaDataLike,
    *,
    key: str = K.PERMDISP,
    required: bool = True,
) -> Any:
    """Return the PERMDISP result stored in ``uns[key]``."""
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No permdisp result {key!r} in uns. Run diversity.permdisp first. "
                f"Available: {sorted(tdata.uns)}"
            )
        return None
    return tdata.uns[key]


def get_cooccurrence_network(
    tdata: ThetaDataLike,
    *,
    key: str = K.COOCCURRENCE_NETWORK,
    required: bool = True,
) -> Mapping[str, Any] | None:
    """Return the auditable network mapping stored in ``uns[key]``.

    Unlike tidy result tables, a network is deliberately kept as a mapping of
    aligned DataFrames (collapsed abundance, correlations, p-values, edges
    and Zi/Pi roles) plus JSON-friendly metadata.
    """
    tdata = _as_tdata(tdata)
    if key not in tdata.uns:
        if required:
            raise KeyError(
                f"No co-occurrence result {key!r} in uns. Run network.cooccurrence_network_tdata first."
            )
        return None
    value = tdata.uns[key]
    if not isinstance(value, Mapping):
        raise ValidationError(f"uns[{key!r}] is {type(value).__name__}, expected a mapping")
    return value
