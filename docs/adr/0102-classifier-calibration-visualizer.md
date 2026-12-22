# ADR 0102: Auditable classifier calibration visualizer

## Context

Portable Logistic prediction artifacts now retain binary Platt or multiclass
temperature calibration evidence, but a table of log-loss values alone does
not show where probabilities are over- or under-confident. A visual section is
needed for the same review workflow as annotated-table workflows/external artifact framework result visualizers, while
remaining tied to exact sample IDs and stored predictions rather than silently
refitting a model.

## Decision

Add `pl.classifier_calibration` and the
`visualization.classifier_calibration` Action. The visualizer consumes the
DataFrame produced by `ml.predict_classifier(..., group_key=...)`, validates
its single model identity against the optional verified model artifact, and
bins probabilities into equal-width intervals on `[0, 1]`. Binary models show
the positive class; multiclass models show one-vs-rest curves for all classes
or an explicitly selected class. Raw score columns are shown as dashed curves
when available, and sample counts are annotated at each non-empty bin.

The section is available through `PlotSpec`, the plotting CLI, the HTML report
and the real-rendered accessibility gallery. It is explicitly a calibration
diagnostic, not a replacement for held-out performance, prevalence-shift
assessment or clinical validation.

## Consequences

Users can inspect calibration shape and sample support without loading estimator
code or recomputing predictions. Equal-width bins and retained count labels
make sparse tails visible and reproducible; raw-vs-calibrated curves expose the
effect of a persisted policy. Quantile bins, confidence intervals, interactive
selection and external calibration benchmarks remain future extensions.
