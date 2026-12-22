# ADR 0072: Evidence-separated hurdle component visualizer

* Status: accepted
* Date: 2026-08-30

## Context

`differential.differential_abundance(method="hurdle_glm")` deliberately stores two
model components and explicit per-feature fit statuses. A conventional volcano
plot only consumes the combined q-value and one fold-change column, which can
hide whether a result is driven by detection or by abundance among detected
samples. Failed component fits must not be rendered as if they were successful
evidence.

## Decision

Add the `visualization.hurdle_components` Action and its
`pl.hurdle_components` alias, and make it replayable via `PlotSpec` and the
`thetaverse plot --kind hurdle_components` CLI. The renderer produces two
horizontal panels for
presence log-odds and conditional positive-count effects, orders successful
rows by combined FDR, marks the requested FDR threshold with redundant marker
shapes, and uses a zero guide plus component p-value labels. Only rows with
`fit_status="ok"` and finite component values are plotted; the title reports
shown/available rows and omitted failed or incomplete fits. The complete tidy
result remains the accessibility data-table evidence.

## Consequences

* Researchers can distinguish detection-driven from positive-abundance-driven
  signals without reopening model internals.
* Gallery and Action conformance now exercise a real hurdle result, making the
  new analysis method discoverable in the same ThetaVerse-native plotting grammar.
* This is a diagnostic view, not a replacement for a formal zero-truncated
  likelihood or a claim of bias-corrected compositional inference.
