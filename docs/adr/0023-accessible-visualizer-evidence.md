# ADR 0023: Accessible visualizer evidence

## Status

Accepted.

## Context

The v1 gallery proved that each registered visualizer could render a complete,
deterministic SVG. An image hash does not show that users can perceive its
meaning. Several categorical figures used colour as the only mark-level cue,
and the manifest caption was not embedded into the SVG or linked to an
equivalent table.

Full WCAG conformance applies to complete web content and cannot be certified
by a plotting library in isolation. Still, WCAG 2.2 provides concrete minimum
requirements useful to the release gate: text alternatives, no colour-only
meaning, 4.5:1 normal-text contrast and 3:1 required graphical-object
contrast.

## Decision

Gallery schema v2 requires each case to provide short and long descriptions,
named non-colour cues and a deterministic DataFrame alternative. The builder
publishes that table as TSV, hashes it, measures every visible matplotlib text
object at a conservative 4.5:1 threshold, and embeds `role="img"`,
`aria-labelledby`, `<title>` and `<desc>` into the SVG.

Categorical ordinations add marker shapes, rarefaction adds line styles, and
stacked feature bars add hatches. Labelled axes, thresholds, point sizes and
the complete TSV cover other cases. Any missing/bad table, low-contrast text
or malformed SVG aborts the atomic gallery.

The volcano gallery case now runs against the content-addressed Zeller 2014
CRC benchmark. Eleven generic visualizers retain small synthetic fixtures so
rendering remains fast and isolates presentation contracts.

A later thirteenth case presents the five held-out-study AUCs from the fixed
Thomas CRC protocol. It redundantly uses circle/`X` status markers, target and
baseline lines, numeric labels and a complete table; a regression test checks
the pinned presentation table against a fresh protocol execution.

The fourteenth case evaluates seven historical CAMI profilers against the
bundled gold standard and renders every available taxonomic rank. Numeric cell
labels and the complete TSV make the values independent of colour. A reference
rank absent from a profiler output is evaluated as a zero estimate rather than
being removed from the chart.

The fifteenth case uses official-AMBER per-bin numeric evidence. It preserves
all bins, encodes binner by colour and marker shape, assembled bin size by
marker area, recovery criteria by threshold lines/shading and supplies the
complete 102-row TSV alternative.

## Consequences

Gallery artifacts are larger because every image has a table alternative.
`GalleryCase` is stricter and schema v1 consumers must migrate to the nested
`accessibility` record. Categorical figures gain redundant marks that can be
visually busier, but their meaning survives reduced colour perception and
monochrome reproduction.

The gate is explicitly “WCAG 2.2-informed”, not certified conformance. It does
not test an application's HTML reading order, keyboard operation, reflow, zoom
or every graphical object's adjacent contrast. Human review remains required.

## Rejected alternatives

- **Captions only in JSON:** assistive technology opening the SVG would not
  discover them.
- **Colour-blind palette only:** a good palette helps but still uses colour as
  the sole cue.
- **Raster screenshots and pixel heuristics:** fragile, backend-dependent and
  unable to provide equivalent data.
- **Claim full WCAG conformance:** beyond the scope of a figure library and
  misleading without testing the surrounding application.
