# ADR 0142: Model-agnostic classifier permutation importance

- Status: accepted
- Date: 2026-09-01

## Context

Portable RBF SVM artifacts deliberately store support-vector state rather than
a coefficient vector. The existing coefficient plot is therefore the wrong
explanation surface for nonlinear models, while an sklearn permutation helper
would reintroduce an opaque estimator dependency at deployment time.

## Decision

Add `ml.classifier_permutation_importance` and the matching
`prediction.classifier_permutation_importance` and visualization Actions.
Each feature is shuffled across samples for a declared number of repeats, the
verified JSON artifact is replayed through `predict_classifier`, and the
accuracy or balanced-accuracy decrease is stored with its standard deviation,
seed, model identity and provenance. `pl.classifier_permutation_importance`
and its matplotlib/Plotly/CLI/PlotSpec paths render the same table, including a
zero reference and uncertainty bars.

## Consequences

RBF SVMs, linear SVMs, Logistic and tree artifacts have one consistent,
pickle-free interpretability contract. Negative scores remain visible as
finite-sample uncertainty rather than being clipped. The method materialises
the active matrix and creates one aligned copy per permutation, so very large
cohorts still need an explicitly scheduled or distributed execution strategy;
the current implementation does not claim causal attribution.
