# ADR 0143: Portable polynomial and sigmoid SVM classifier artifacts

- Status: accepted
- Date: 2026-09-01

## Context

The portable SVM boundary previously covered linear and RBF kernels only. That
left two built-in scikit-learn/libsvm kernels that have fully numerical,
dependency-free semantics unavailable for deployment, even though their fitted
state has the same support-vector and pairwise-coefficient representation as
RBF SVMs.

## Decision

Add `thetaverse.classifier-model/v6` for `kernel="poly"` and
`kernel="sigmoid"`. The artifact stores support vectors, dual coefficients,
class partitions, pairwise intercepts, resolved `gamma`, and the numeric
`degree`/`coef0` parameters. Prediction evaluates the selected kernel in bounded
sample blocks and applies the same OVO-to-OVR transform as the v4/v5 boundary.

The fit and I/O validators accept only the four built-in string kernels:
`linear`, `rbf`, `poly` and `sigmoid`. Callable/precomputed kernels,
`break_ties=True`, and serialized probability estimators remain rejected;
opaque executable semantics do not cross the JSON persistence boundary.

## Consequences

Polynomial and sigmoid models can be moved through standalone SHA-256-checked
JSON and replayed without sklearn or pickle, with prediction parity against
scikit-learn for binary and multi-class scores. Linear v4 and RBF v5 artifacts
remain unchanged and continue to load. Nonlinear kernels intentionally do not
expose signed feature coefficients; permutation importance remains the supported
model-agnostic explanation path.
