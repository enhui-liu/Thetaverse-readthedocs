# ADR 0103: Auditable prior-shift correction for portable classifiers

## Context

Portable Logistic, RandomForest and GradientBoosting artifacts already preserve preprocessing,
calibration evidence and class counts, but deployment cohorts can have a
different class prevalence from the training cohort. Re-fitting on an
unlabelled target cohort would be unjustified, while silently changing a
decision threshold would hide the operating-point assumption. The correction
must therefore be a small, JSON-safe policy that can be replayed without
loading estimator code and inspected after persistence.

## Decision

`ml.adjust_classifier_prevalence` accepts an exact target class-prevalence
mapping and attaches a `thetaverse.classifier-prevalence/v1` evidence object to
a portable Logistic, RandomForest or GradientBoosting artifact. The source prevalence is derived from the
artifact's training `class_counts`; both vectors are normalised and recorded.
Prediction applies the prior-shift equation

`p_target(y|x) ∝ p_source(y|x) × pi_target(y) / pi_source(y)`

after any persisted Platt or temperature probability calibration. Binary
predictions retain `source_positive_score`; multiclass predictions retain
`source_probability_<class>` columns. The policy stores its method, base model
ID, class count and training sample count, and causes a new SHA-256 model ID.
Artifacts with a decision `threshold_policy` or an existing prevalence policy
are rejected so that threshold selection and repeated prior corrections cannot
be conflated.

## Consequences

The deployment boundary can represent a common, label-free prior-shift use case
while keeping a complete audit trail and deterministic JSON replay. The
correction does not prove transportability: it is valid only when the
class-conditional feature distributions are sufficiently invariant between
source and target cohorts. Unknown target prevalence, conditional-feature
shift, calibration failure or operational threshold governance remain outside
this method and require a separately declared protocol.
