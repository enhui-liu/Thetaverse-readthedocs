"""Classification & biomarker discovery — the machine-learning task home.

Everything a machine-learning workflow needs in one place: classifier
fitting and prediction, cross-cohort / nested cross-cohort / predefined-
split / prospective-cohort evaluation designs, permutation and univariate
feature importance, feature ranking between groups, transparent feature-set
scores, portable classifier-artifact persistence, and coefficient /
performance / feature-score plots.

This package is the physical home of the machine-learning tools, feature
scores and classifier persistence; the plotting names remain curated lazy
views over ``thetaverse.pl``. The canonical generic path stays
``thetaverse.io`` (read tool outputs) → ``thetaverse.pp`` (filtering /
transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting) for everything else.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._classifier import load_classifier as load_classifier
from ._classifier import save_classifier as save_classifier
from ._ml import CLASSIFIERS, PORTABLE_CLASSIFIERS
from ._ml import classifier_permutation_importance as _classifier_permutation_importance
from ._ml import classify as _classify
from ._ml import cross_cohort_classify as _cross_cohort_classify
from ._ml import feature_importance_univariate as _feature_importance_univariate
from ._ml import fit_classifier as _fit_classifier
from ._ml import nested_cross_cohort_classify as _nested_cross_cohort_classify
from ._ml import predefined_split_classify as _predefined_split_classify
from ._ml import predict_classifier as _predict_classifier
from ._ml import prospective_cohort_classify as _prospective_cohort_classify
from ._rank_features import RANK_FEATURES_METHODS
from ._rank_features import rank_features_groups as _rank_features_groups
from ._score import FEATURE_SCORE_MISSING as FEATURE_SCORE_MISSING
from ._score import FEATURE_SCORE_NORMALIZATIONS as FEATURE_SCORE_NORMALIZATIONS
from ._score import score_features as _score_features

rank_features_groups = accepts_anndata(_rank_features_groups)
classify = accepts_anndata(_classify)
cross_cohort_classify = accepts_anndata(_cross_cohort_classify)
nested_cross_cohort_classify = accepts_anndata(_nested_cross_cohort_classify)
predefined_split_classify = accepts_anndata(_predefined_split_classify)
fit_classifier = accepts_anndata(_fit_classifier)
predict_classifier = accepts_anndata(_predict_classifier)
classifier_permutation_importance = accepts_anndata(_classifier_permutation_importance)
prospective_cohort_classify = accepts_anndata(_prospective_cohort_classify)
feature_importance_univariate = accepts_anndata(_feature_importance_univariate)
score_features = accepts_anndata(_score_features)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — coefficient, performance, and feature-score plots
    "classifier_coefficients": "pl",
    "cross_cohort_performance": "pl",
    "feature_scores": "pl",
    "plot_classifier_coefficients": "pl",
    "plot_classifier_permutation_importance": "pl",
    "plot_cross_cohort_performance": "pl",
    "plot_feature_scores": "pl",
    "plot_ranked_features": "pl",
    "ranked_features": "pl",
}

__all__ = [
    "CLASSIFIERS",
    "FEATURE_SCORE_MISSING",
    "FEATURE_SCORE_NORMALIZATIONS",
    "PORTABLE_CLASSIFIERS",
    "RANK_FEATURES_METHODS",
    "classifier_coefficients",
    "classifier_permutation_importance",
    "classify",
    "cross_cohort_classify",
    "cross_cohort_performance",
    "feature_importance_univariate",
    "feature_scores",
    "fit_classifier",
    "load_classifier",
    "nested_cross_cohort_classify",
    "plot_classifier_coefficients",
    "plot_classifier_permutation_importance",
    "plot_cross_cohort_performance",
    "plot_feature_scores",
    "plot_ranked_features",
    "predefined_split_classify",
    "predict_classifier",
    "prospective_cohort_classify",
    "rank_features_groups",
    "ranked_features",
    "save_classifier",
    "score_features",
]


def __getattr__(name: str) -> Any:
    """Resolve curated plotting names from ``thetaverse.pl`` on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
