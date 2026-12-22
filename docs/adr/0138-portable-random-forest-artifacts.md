# ADR 0138: Portable RandomForest classifier artifacts

## Context

ThetaVerse's first deployment model (`thetaverse.classifier-model/v1`) was
Logistic regression. That boundary was deliberately JSON-only, but many
metagenomic prediction tasks need non-linear interactions and a tree ensemble.
Persisting a scikit-learn `RandomForestClassifier` with pickle would reintroduce
executable-code loading and make predictions dependent on the training
environment.

## Decision

`ml.fit_classifier(method="random_forest")` writes
`thetaverse.classifier-model/v2`. The artifact records the exact feature
selection and scaling state, class order, feature importances, and every tree's
left/right child indices, split features, thresholds and leaf class values.
`ml.predict_classifier` validates dimensions, indices, finite values, leaf
normalisation and the SHA-256 identity before traversing those arrays directly;
it does not reconstruct or import a serialized estimator. Standalone
`io.save_classifier` / `io.load_classifier`, calibration and prior-shift
policies therefore work for both v1 Logistic and v2 RandomForest artifacts.

## Consequences

Small and medium ensembles can be deployed across Python environments without
pickle, with numerical parity to the fitted scikit-learn model. JSON size grows
with the number and depth of trees, so users should choose `n_estimators` and
`max_depth` deliberately. GradientBoosting receives its own v3 representation
in ADR 0139; linear SVM receives a v4 coefficient representation. The
classifier feature section now renders RandomForest mean-decrease-in-impurity
importances; signed coefficient interpretation remains Logistic-only.
