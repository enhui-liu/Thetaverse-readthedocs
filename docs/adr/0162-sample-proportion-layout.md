# ADR 0162: Sample-proportion composition layout

* Status: accepted
* Date: 2026-09-15

## Context

Per-sample composition plots keep one stacked bar per observation, ordered by
a grouping column, instead of collapsing to group means. ThetaVerse already had
`plot_composition` / `plot_taxa_barplot` mean bars when `group_key` is set, and
`plot_abundance_bar` as a per-sample chart that did not share the ranked
Top-N / Other helper. Publication gallery hashes depend on the grouped mean
default.

## Decision

Add `layout="group"|"sample"` to `plot_composition` and `plot_taxa_barplot`:

* `"group"` (default) keeps today's mean-per-group bars;
* `"sample"` keeps one bar per sample, ordered by `group_key`, with group
  separators and group-coloured tick labels.

`plot_sample_proportion` is the named alias (`layout="sample"`, required
`group_key`). Matplotlib and Plotly share `_composition_frame` /
`_taxa_barplot_data`. `palette="phylum"` is opt-in on taxa bars.

## Consequences

* Notebooks can show within-group sample structure without a second matrix
  recipe.
* Default publication figures, hatch encodings and gallery SVG hashes stay
  on the grouped mean contract.
