# Enzyme task

{mod}`thetaverse.enzyme` — everything a functional-annotation task needs in
one place: read dbCAN, KofamScan, KEGG, eggNOG-mapper and HUMAnN output, build
functional profiles and enrichment tables, and draw the per-tool figures.

This package is the physical home of the readers and functional-profile tools
listed below. Only the plotting names (`dbcan`, `eggnog`,
`plot_functional_profile`) remain curated views over {mod}`thetaverse.pl`.
Guide: {doc}`../usage/applications/function`.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/enzyme
   :nosignatures:

   thetaverse.enzyme.read_dbcan
   thetaverse.enzyme.read_kofamscan
   thetaverse.enzyme.read_kegg_hits
   thetaverse.enzyme.read_emapper
   thetaverse.enzyme.read_emapper_genes
   thetaverse.enzyme.read_emapper_annotations
   thetaverse.enzyme.read_humann
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/enzyme
   :nosignatures:

   thetaverse.enzyme.functional_profile
   thetaverse.enzyme.project_annotations
   thetaverse.enzyme.module_step_coverage
   thetaverse.enzyme.category_abundance
   thetaverse.enzyme.enrichment
```

Projection checks the selected layer unit and records unmapped mass.
`module_step_coverage` supports caller-supplied OR-within-step and
AND-across-step definitions. It is annotation coverage, not a complete KEGG
expression parser or a pathway activity estimator.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/enzyme
   :nosignatures:

   thetaverse.enzyme.dbcan
   thetaverse.enzyme.eggnog
   thetaverse.enzyme.plot_functional_profile
```
