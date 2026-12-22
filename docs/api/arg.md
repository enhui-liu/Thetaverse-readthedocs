# ARG task

{mod}`thetaverse.arg` — everything a resistome task needs in one place: read
CARD/RGI, ABRicate, AMRFinderPlus, DeepARG, fARGene, hAMRonization and VFDB
output, harmonise the tools, and draw per-tool figures.

This package is the physical home of the readers and harmonisation tools
listed below. Only the plotting names (`card`, `vfdb`) remain curated views
over {mod}`thetaverse.pl`.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/arg
   :nosignatures:

   thetaverse.arg.read_card
   thetaverse.arg.read_abricate
   thetaverse.arg.read_amrfinderplus
   thetaverse.arg.read_deeparg
   thetaverse.arg.read_fargene
   thetaverse.arg.read_arg_reports
   thetaverse.arg.read_vfdb
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/arg
   :nosignatures:

   thetaverse.arg.harmonize_arg
   thetaverse.arg.arg_tool_agreement
   thetaverse.arg.arg_tdata
   thetaverse.arg.resolve_arg_ontology
   thetaverse.arg.arg_locus_counts
   thetaverse.arg.ARG_TOOLS
```

`arg_tdata` retains its historical tool-hit counting behavior.
`resolve_arg_ontology` consumes an explicit versioned crosswalk and retains
unmapped and conflicting evidence. `arg_locus_counts` counts distinct scoped
loci only for explicitly screened samples. Neither resolves ontology aliases
from gene-symbol spelling or predicts resistance.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/arg
   :nosignatures:

   thetaverse.arg.card
   thetaverse.arg.vfdb
```
