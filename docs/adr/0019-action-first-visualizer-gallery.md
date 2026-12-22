# ADR 0019: Action-first visualizer gallery evidence

## Context

A written list of plotting functions does not prove that their required result
slots, semantic profiles, parameter schemas and current matplotlib code still
work together. Screenshot galleries can also become stale while continuing to
look plausible. The existing eight visualizer actions covered core community
views but omitted stable sample abundance, distance, functional enrichment and
cross-assay renderers already present in `pl`.

Long-form enrichment and association tables do not have `ThetaData` matrix
semantics. Registering them without table-specific validation would defer
missing/non-numeric column failures to plotting internals.

## Decision

At acceptance, four additional visualizer actions took the built-in catalogue
from eight to twelve. `data.dataframe`, `table.column` and
`table.numeric_column` semantic profiles validate their long-form inputs before
matplotlib runs.

`thetaverse.gallery` renders one `GalleryCase` for every built-in visualizer.
An entry exists only after the registered action executes, returns axes from
exactly one figure and writes a non-trivial SVG. The versioned manifest records
action parameters, provider/version, dimensions and SHA-256. SVG hash salts and
metadata are fixed so identical environments produce byte-identical evidence.

Gallery output is staged in a temporary sibling and renamed only after every
case succeeds. Existing destinations are rejected. Missing matplotlib, bad
semantic inputs, non-visualizer actions and incomplete figures are failures,
not skips. The CLI exposes the same operation as `thetaverse gallery`.

## Consequences

Action discovery, visualizer conformance and the published gallery now share
one inventory. Adding a built-in visualizer without a gallery case fails the
coverage gate. Functional and multimodal table plots receive early,
parameter-aware validation rather than ad hoc column errors.

The cases use deterministic synthetic data. Their images prove executable
rendering and stable presentation metadata, not accessibility, biological
validity across cohorts or aesthetic quality for every dataset. Accessibility
audits and domain-specific MAG/pathway panels remain separate release work.

We rejected committed hand-made screenshots because they lack runtime
identity. We rejected writing directly into an existing gallery because a
failed update could mix old and new evidence. We rejected treating a missing
plotting backend as verification because no image was rendered.

This adds four visualizer action IDs, three semantic profiles, a public gallery
namespace and CLI command. Existing plotting callables and signatures are
unchanged.

The catalogue later grew to thirteen when the Thomas five-study
cross-cohort-performance diagnostic was added; the same action/gallery
coverage gate applies to it. The fourteenth visualizer adds a rank-aware CAMI
profile-accuracy heatmap backed by seven real historical profiler outputs.
The fifteenth adds a purity/completeness/size view of all 102 official-AMBER
historical CAMI-low bins; no current-binner ranking is inferred.
