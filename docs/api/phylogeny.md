# Phylogeny task

{mod}`thetaverse.phylogeny` — everything a tree-aware task needs in one place:
read and write Newick trees, export iTOL colour-strip annotations, align tree
tips with the abundance matrix, and compute Faith's PD and UniFrac.

This package is the physical home of the tree readers and tree-aware tools
listed below. Only `gtdb_subtree` remains a curated view over
{mod}`thetaverse.pl`.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/phylogeny
   :nosignatures:

   thetaverse.phylogeny.read_newick
   thetaverse.phylogeny.write_newick
   thetaverse.phylogeny.write_itol_annotation
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/phylogeny
   :nosignatures:

   thetaverse.phylogeny.load_tree
   thetaverse.phylogeny.align_tree_tips
   thetaverse.phylogeny.faith_pd
   thetaverse.phylogeny.unifrac
   thetaverse.phylogeny.core_metrics_phylogenetic
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/phylogeny
   :nosignatures:

   thetaverse.phylogeny.gtdb_subtree
```
