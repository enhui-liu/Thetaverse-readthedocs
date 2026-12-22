# ADR 0122: Make PCA feature loadings a first-class visual section

* Date: 2026-09-01
* Status: Accepted

## Context

`ordination.pca` now persists feature-by-component loadings in the ThetaVerse-aligned
`ThetaData.varm` mapping. A variance-ratio plot explains how many components
were retained, but users still had to inspect the loading table manually to
explain which taxa, genes or pathways drove a component.

## Decision

Add `pl.pca_loadings` and register it as `visualization.pca_loadings`. The
section reads only `varm[f"{key}_loadings"]`, ranks finite values by absolute
loading, preserves signed direction with a zero line and optional
`var`-annotation labels, and never reruns PCA. Missing rows created by
highly-variable feature selection are omitted explicitly. Matplotlib and
Plotly share the same PlotSpec kind and CLI parameters, and gallery evidence
publishes the exact feature-level table used for the figure.

## Consequences

- Component interpretation is available as a reproducible, publication-ready
  section for taxonomy, genes and pathways.
- The aligned `varm` boundary keeps feature identity auditable through slicing,
  persistence and AnnData interchange.
- The plot is descriptive: a large loading is not by itself a differential or
  causal claim, and users should pair it with the appropriate statistical test.
