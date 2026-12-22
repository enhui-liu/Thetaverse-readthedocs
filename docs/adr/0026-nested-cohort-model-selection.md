# ADR 0026: Nested cohort model selection

## Status

Accepted.

## Context

Leaving one study out prevents samples from the same study appearing in both
training and test data. It does not by itself make model development honest.
If a parameter grid is compared using those outer test scores, the chosen
model has indirectly fitted every supposedly held-out study and the reported
generalisation estimate is optimistic.

Microbiome cohorts also have a domain-specific grouping unit: study, site or
batch. Random sample folds inside an outer training set would optimise for
within-study interpolation rather than transfer to a new cohort.

## Decision

`thetaverse.ml.nested_cross_cohort_classify` uses two explicit cohort-separated
loops. The outer loop reserves one complete cohort for final evaluation. For
each candidate, the inner loop leaves out each remaining cohort in turn and
fits preprocessing plus the estimator only on the other outer-training
cohorts. The outer matrix and labels are not read during candidate selection.

Selection maximises the unweighted mean inner-cohort score, then the minimum
inner-cohort score. A canonical JSON parameter string is the final tie-break,
so equivalent inputs have deterministic results independent of mapping order.
At least two JSON-safe candidate configurations and three complete cohorts are
required. `scale` and `select_k` are part of each fold-local pipeline; random
state and parallelism remain controlled top-level arguments.

The result stores every candidate × inner-cohort score, every candidate's
aggregate and selected flag, every outer score, one out-of-cohort prediction
per sample and canonical effective configurations. Different outer folds may
select different configurations. No final deployment model is implied.

This follows the nested train/validation/test separation described in the
[scikit-learn nested-CV example](https://scikit-learn.org/stable/auto_examples/model_selection/plot_nested_cross_validation_iris.html),
while retaining cohorts as the indivisible split unit documented by
[GroupKFold](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupKFold.html).

## Consequences

ThetaVerse can now estimate the generalisation of a complete parameter-search
procedure without reusing outer cohort evidence. Tests spy on fold-local
preprocessing sizes, alter an outer test matrix without changing that fold's
selection, apply a cohort-wise label-permutation null control and round-trip
the full search evidence through `ThetaData` persistence.

The Thomas benchmark fixes an empirical six-candidate logistic-regression
grid on five studies. Its release evidence contains 120 inner-fold scores, 30
candidate-selection summaries and five outer-fold scores. The observed macro
AUC is 0.606 (minimum cohort 0.560), below the separate fixed random-forest
audit at 0.788. Keeping that result visible makes this a regression test for
the complete selection procedure; it is not evidence that hyperparameter
search improves prediction.

The cost grows as outer cohorts × candidates × inner cohorts, and at least
three cohorts are necessary. The API deliberately performs exhaustive search
rather than hiding early stopping or distributed execution semantics. It does
not choose a single final configuration, tune a decision threshold, calibrate
probabilities or establish prospective clinical performance.

## Rejected alternatives

- **Choose parameters from outer scores:** leaks the test cohorts into model
  selection and invalidates the reported transfer estimate.
- **Random inner sample folds:** ignores the cohort boundary that the outer
  experiment is intended to model.
- **Return only the winning parameters:** prevents audit of selection bias,
  failed cohorts and ties.
- **Automatically fit one final model:** there is no untouched cohort left to
  evaluate that post-selection decision, and outer folds may select different
  configurations.

## Compatibility impact

This adds one public `tl` callable and one stable result key. Existing
classification signatures and stored results are unchanged.
