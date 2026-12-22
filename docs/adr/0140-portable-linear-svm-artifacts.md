# ADR 0140: Portable linear SVM classifier artifacts

## Context

SVM evaluation was available through scikit-learn, but serializing an SVC
with an unsupported nonlinear kernel or calibrated probability model would
cross the same opaque executable boundary that the portable Logistic and tree
artifacts avoid. Linear SVC decision functions are fully described by finite
pairwise coefficient and intercept arrays. The separate RBF representation is
defined in ADR 0141.

## Decision

`ml.fit_classifier(method="svm")` with `kernel="linear"` accepts
`decision_function_shape="ovr"` and `probability=False` and writes
`thetaverse.classifier-model/v4`. Binary artifacts store one coefficient row;
multi-class artifacts store one row for every one-vs-one class pair. Prediction
replays sklearn's deterministic OVO-to-OVR vote/confidence transform, then
applies a sigmoid (binary) or softmax (multi-class) for the common prediction,
calibration and prior-shift policies. Feature effects are the mean absolute
pairwise coefficients. The arrays, preprocessing state and SHA-256 identity
are validated by standalone I/O, registry/service and plotting boundaries.

## Consequences

Linear SVM models can be moved between Python environments without pickle and
their decisions match scikit-learn's linear SVC. Unsupported nonlinear kernels
and serialized probability estimators remain evaluation-only; RBF deployment
uses the dedicated v5 contract in ADR 0141.
