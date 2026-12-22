# ADR 0141: Portable RBF SVM classifier artifacts

- Status: accepted
- Date: 2026-09-01

## Context

Linear SVMs are a useful low-overhead baseline, but microbial profiles often
contain nonlinear class boundaries. Keeping the deployment model as an opaque
scikit-learn pickle would violate ThetaVerse's portable-artifact and trusted
pipeline boundaries.

## Decision

`ml.fit_classifier(method="svm", estimator_kwargs={"kernel": "rbf"})` emits
`thetaverse.classifier-model/v5`. The artifact stores only the fitted numerical
state: transformed support vectors, libsvm dual coefficients, per-class support
counts, pairwise intercepts and the resolved positive RBF gamma. Prediction
replays each one-vs-one score in bounded sample blocks and applies the same
OVO-to-OVR transform used by scikit-learn. The artifact is validated and
SHA-256 identified by the existing standalone I/O, registry, service and
calibration boundaries.

Only `linear` and `rbf` kernels are supported; `break_ties=True` is rejected
because its alternate prediction tie policy is not persisted. Polynomial,
sigmoid and callable kernels remain rejected because their additional semantics
are not represented by this schema. Serialized SVM probabilities also remain rejected; the
dependency-free sigmoid/softmax, calibration and prior-shift policies are the
portable probability boundary.

## Consequences

RBF SVMs can be moved between Python processes without sklearn or pickle, with
numerical parity against scikit-learn for binary and multi-class decisions.
Support-vector payload size grows with the number of retained training rows,
so linear SVM remains preferable for very large cohorts and feature-effect
plots remain available only for linear coefficients.
