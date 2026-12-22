# Strain task

> **Extension scope.** The strain API is retained for compatibility, but it is
> outside the dev MAG-first tutorial and the first-paper core claims. It is not
> an L4 reference or public-data workflow.

{mod}`thetaverse.strain` — everything a strain-level task needs in one place:
read inStrain and StrainScan output, then derive distances and profile
summaries.

This package is the physical home of every reader and tool listed below; no
name here is a curated view over another namespace.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/strain
   :nosignatures:

   thetaverse.strain.read_instrain
   thetaverse.strain.read_instrain_profile
   thetaverse.strain.read_instrain_compare
   thetaverse.strain.read_strainscan
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/strain
   :nosignatures:

   thetaverse.strain.strain_distance_from_compare
   thetaverse.strain.strain_profile_analysis
```
