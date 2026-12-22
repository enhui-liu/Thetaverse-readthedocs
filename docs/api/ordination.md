# Ordination task

{mod}`thetaverse.ordination` — everything an ordination task needs in one
place: PCA / PCoA / NMDS coordinates and biplots, neighbour graphs over
explicit distance matrices, spectral and UMAP embeddings, and graph
clustering.

This package is the physical home of the ordination and clustering tools
listed below. Only the plotting names in the Plots section remain curated
views over {mod}`thetaverse.pl`. Results write onto the object (`obs` /
`obsm` / `varm` / `obsp` / `uns`). Graph community backends need the `graph`
or `leiden` extra; nonlinear UMAP needs the `umap` extra. Guide:
{doc}`../usage/analysis`.

## Ordination

```{eval-rst}
.. autosummary::
   :toctree: reference/ordination
   :nosignatures:

   thetaverse.ordination.pca
   thetaverse.ordination.pcoa
   thetaverse.ordination.pcoa_biplot
   thetaverse.ordination.nmds
```

`pcoa` and `nmds` embed an explicit `obsp` distance matrix, such as one
computed by {func}`thetaverse.diversity.beta_diversity`; the distance
geometry is never guessed from the feature table.

`pcoa_biplot` projects feature frequencies into an existing PCoA coordinate
system using the scikit-bio biplot formula. It requires the exact
relative-frequency feature table used for the distance analysis, exact sample
alignment, and the eigenvalues stored by the matching `pcoa` call. Counts are
rejected instead of being normalized implicitly. The aligned feature scores
are written to `varm["pcoa_biplot"]`, with source keys and dimensions retained
in `uns["pcoa_biplot_metadata"]`; dense and CSR inputs use the same numerical
contract.

`pca` uses SVD and stores coordinates, loadings and explained variance. For a
CLR table this is the Aitchison-PCA path; sparse inputs use a truncated SVD
without materialising the feature table. Set `use_highly_variable=True` after
`pp.highly_variable_features` to decompose only the explicitly annotated
features; the loading index records the selected feature set. Wide dense
tables can pass a positive `chunk_size` to use the bounded feature-block
two-pass algorithm; omitting it keeps the ordinary SVD path.

## Neighbour graphs and embeddings

```{eval-rst}
.. autosummary::
   :toctree: reference/ordination
   :nosignatures:

   thetaverse.ordination.neighbors
   thetaverse.ordination.spectral_embedding
   thetaverse.ordination.umap
```

`neighbors` consumes an explicit distance matrix and writes a symmetric sample
graph to `obsp["<key>_connectivities"]` together with the selected edge
distances in `obsp["<key>_distances"]`. Sparse assays retain CSR graph storage;
the distance geometry is never guessed from the feature table.

`spectral_embedding` consumes that graph and writes deterministic non-trivial
Laplacian eigenvectors to `obsm`; it is an explicit spectral embedding, not a
claim of UMAP equivalence.

`umap` consumes the same kind of explicit distance matrix as `pcoa` and writes
sample coordinates plus UMAP's fitted fuzzy graph. It uses the real
`umap-learn` precomputed-distance backend when the optional `umap` extra is
installed. Requested/effective neighbourhood size, seed, initialisation and
optimisation parameters are retained in `uns` and provenance; the result is
reproducible for a fixed supported numerical stack, but is not a claim of
cross-version bitwise identity.

## Graph clustering

```{eval-rst}
.. autosummary::
   :toctree: reference/ordination
   :nosignatures:

   thetaverse.ordination.cluster
   thetaverse.ordination.CLUSTER_METHODS
```

`cluster(method="connected_components")` is a dependency-free structural
baseline. `cluster(method="louvain")` uses NetworkX's weighted Louvain
implementation when the optional `graph` extra is installed, while
`cluster(method="leiden")` uses the real weighted `leidenalg` backend when
the optional `leiden` extra is installed. All methods write ordered
categorical sample labels to `obs` and preserve cluster sizes, method,
resolution, seed and Leiden iteration count in `uns` and provenance. Louvain
and Leiden remain explicitly named backends; ThetaVerse never silently
substitutes one for the other.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/ordination
   :nosignatures:

   thetaverse.ordination.ordination
   thetaverse.ordination.ordination_biplot
   thetaverse.ordination.pca_loadings
   thetaverse.ordination.pca_variance_ratio
   thetaverse.ordination.plot_ordination
   thetaverse.ordination.plot_ordination_biplot
   thetaverse.ordination.plot_pca_loadings
   thetaverse.ordination.plot_pca_variance_ratio
   thetaverse.ordination.plot_umap
```
