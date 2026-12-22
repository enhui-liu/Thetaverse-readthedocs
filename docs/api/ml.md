# ML task

{mod}`thetaverse.ml` — everything a cross-cohort prediction task needs in one
place: fit and evaluate classifiers under honest validation splits, rank and
score features, and draw the coefficient, importance and performance figures.

This package is the physical home of the classifier and feature-ranking tools
listed below. Only the plotting names in the Plots section remain curated
views over {mod}`thetaverse.pl`.

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/ml
   :nosignatures:

   thetaverse.ml.fit_classifier
   thetaverse.ml.predict_classifier
   thetaverse.ml.classify
   thetaverse.ml.cross_cohort_classify
   thetaverse.ml.nested_cross_cohort_classify
   thetaverse.ml.predefined_split_classify
   thetaverse.ml.prospective_cohort_classify
   thetaverse.ml.classifier_permutation_importance
   thetaverse.ml.feature_importance_univariate
   thetaverse.ml.rank_features_groups
   thetaverse.ml.score_features
   thetaverse.ml.FEATURE_SCORE_MISSING
   thetaverse.ml.FEATURE_SCORE_NORMALIZATIONS
   thetaverse.ml.CLASSIFIERS
   thetaverse.ml.PORTABLE_CLASSIFIERS
   thetaverse.ml.RANK_FEATURES_METHODS
```

## Model persistence

```{eval-rst}
.. autosummary::
   :toctree: reference/ml
   :nosignatures:

   thetaverse.ml.save_classifier
   thetaverse.ml.load_classifier
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/ml
   :nosignatures:

   thetaverse.ml.classifier_coefficients
   thetaverse.ml.cross_cohort_performance
   thetaverse.ml.feature_scores
   thetaverse.ml.plot_classifier_coefficients
   thetaverse.ml.plot_classifier_permutation_importance
   thetaverse.ml.plot_cross_cohort_performance
   thetaverse.ml.plot_feature_scores
   thetaverse.ml.plot_ranked_features
   thetaverse.ml.ranked_features
```
