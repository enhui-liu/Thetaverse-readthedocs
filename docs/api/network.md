# Network task

{mod}`thetaverse.network` — everything a co-occurrence task needs in one place:
Spearman correlation edges, Zi-Pi module detection, neighbour graphs,
embeddings and clustering, and the network figure.

This package is the physical home of the co-occurrence tools listed below.
Only the neighbour-graph, embedding and clustering names from
{mod}`thetaverse.ordination` and `plot_cooccurrence_network` from
{mod}`thetaverse.pl` remain curated views.

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/network
   :nosignatures:

   thetaverse.network.cooccurrence_network
   thetaverse.network.cooccurrence_network_tdata
   thetaverse.network.build_correlation_edges
   thetaverse.network.calculate_zi_pi
   thetaverse.network.spearman_correlation_matrix
   thetaverse.network.neighbors
   thetaverse.network.spectral_embedding
   thetaverse.network.cluster
   thetaverse.network.CLUSTER_METHODS
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/network
   :nosignatures:

   thetaverse.network.plot_cooccurrence_network
```
