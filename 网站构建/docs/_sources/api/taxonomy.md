# Taxonomy task

{mod}`thetaverse.taxonomy` — everything a taxonomic-profile task needs in one
place: read MetaPhlAn / GTDB-Tk / CAMI / NCBI taxonomy output, curate ranks,
and draw composition figures.

This package is the physical home of the readers and taxonomy tools listed
below, including the general `collapse_features` feature-to-category
aggregation. Only a few cross-layer names remain curated views: `load_tree`
and `align_tree_tips` from {mod}`thetaverse.phylogeny`, and the plotting names
from {mod}`thetaverse.pl`.
Guide: {doc}`../usage/applications/taxonomy`.

## When to use this namespace

Use `thetaverse.taxonomy` for taxonomic profiles, rank curation, taxonomy
snapshots and composition summaries. Readers preserve the source tool and
database context; they do not convert a profile into experimental evidence.

## Minimal example

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy(seed=7)
ranks = tv.taxonomy.split_taxonomy(tdata.var.index.to_series())
print(ranks.head())
```

## Inputs, outputs and limits

- **Inputs.** MetaPhlAn, GTDB-Tk, CAMI or NCBI taxonomy output, or lineage
  strings attached to a feature table.
- **Outputs.** `ThetaData` assays, rank columns, taxonomy snapshots and
  composition-ready summaries.
- **Limits.** Missing ranks remain explicit. The namespace does not infer
  taxonomy from feature names or treat database assignments as strain-level
  evidence.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/taxonomy
   :nosignatures:

   thetaverse.taxonomy.read_metaphlan
   thetaverse.taxonomy.read_gtdbtk
   thetaverse.taxonomy.read_cami_profile
   thetaverse.taxonomy.read_ncbi_taxonomy
   thetaverse.taxonomy.NcbiTaxonomy
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/taxonomy
   :nosignatures:

   thetaverse.taxonomy.collapse_abundance_by_taxonomy
   thetaverse.taxonomy.collapse_features
   thetaverse.taxonomy.split_taxonomy
   thetaverse.taxonomy.TAXONOMIC_RANKS
   thetaverse.taxonomy.load_tree
   thetaverse.taxonomy.align_tree_tips
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/taxonomy
   :nosignatures:

   thetaverse.taxonomy.plot_taxa_barplot
   thetaverse.taxonomy.taxa_barplot
   thetaverse.taxonomy.gtdb_subtree
```
