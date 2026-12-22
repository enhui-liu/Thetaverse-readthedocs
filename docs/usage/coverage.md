# Coverage

For upstream execution and the ThetaVerse capability inventory, see
{doc}`capability-matrix` and {doc}`execution`. The inventory below covers the
analysis and reading layers.

What ThetaVerse already speaks: the upstream tools whose output `io` can
land on a `ThetaData`, the ecosystem formats it round-trips, and the
analysis surface of `pp`, the `diversity` / `ordination` / `differential`
task packages and `pl`.
Each table is an inventory of the current `main`, not a support claim.
Every number below is recomputed from the package by the test suite, so it
cannot rot silently.

::::{grid} 1 2 2 3
:gutter: 2

:::{grid-item-card} Ingest
**62 `io` names**

The reader registry, generic table formats, writers and interchange —
readers for 25 named upstream tools register here from the task
namespaces.
:::

:::{grid-item-card} Prepare
**21 `pp` functions**

Filtering, prevalence and variability, normalisation, compositional
transforms and validation over the shared objects.
:::

:::{grid-item-card} Diversity
**17 `diversity` functions**

Alpha and beta diversity, rarefaction, core metrics and group stats over
the shared objects.
:::

:::{grid-item-card} Ordination
**8 `ordination` functions**

PCoA, PCA, NMDS and biplot, spectral embedding, UMAP, neighbors and
clustering.
:::

:::{grid-item-card} Differential
**7 `differential` functions**

Differential abundance with BH correction, ANCOM-BC / ANCOM,
Dirichlet-multinomial and paired tests; mixed models, ML and MAG QC live
in the curated task namespaces.
:::

:::{grid-item-card} Visualise & compose
**107 `pl` functions**

**20 plotting submodules**, plus curated task namespaces (taxonomy, arg,
plasmid, strain, enzyme, mag, phylogeny, network, longitudinal, ml,
integrate).
:::

::::

## Ingest readers

`io` turns tool output into assays on a
{class}`~thetaverse.data.ThetaData` / {class}`~thetaverse.data.MuThetaData`;
the per-tool readers live in the curated task namespaces and register into
`io` on import, so {func}`~thetaverse.io.read_mtdata` auto-discovers the
registered readers in
a results directory. Axis-free reports (pairwise ANI, per-genome quality)
stay canonical DataFrames in `mtdata.tables`.

| Domain | Tool output you can read |
| --- | --- |
| Taxonomic profiling | MetaPhlAn ({func}`~thetaverse.taxonomy.read_metaphlan`), GTDB-Tk ({func}`~thetaverse.taxonomy.read_gtdbtk`), CAMI profiles ({func}`~thetaverse.taxonomy.read_cami_profile`), NCBI taxonomy ({func}`~thetaverse.taxonomy.read_ncbi_taxonomy`) |
| Functional profiling | HUMAnN ({func}`~thetaverse.enzyme.read_humann`), eggNOG-mapper ({func}`~thetaverse.enzyme.read_emapper`), KofamScan ({func}`~thetaverse.enzyme.read_kofamscan`), KEGG hits ({func}`~thetaverse.enzyme.read_kegg_hits`), gene TPM ({func}`~thetaverse.mag.read_gene_tpm`), salmon quant ({func}`~thetaverse.mag.parse_salmon_quant_sf`) |
| Resistome | CARD/RGI ({func}`~thetaverse.arg.read_card`), AMRFinderPlus ({func}`~thetaverse.arg.read_amrfinderplus`), ABRicate ({func}`~thetaverse.arg.read_abricate`), DeepARG ({func}`~thetaverse.arg.read_deeparg`), fARGene ({func}`~thetaverse.arg.read_fargene`), streamed hAMRonization ({func}`~thetaverse.arg.read_arg_reports`) |
| Virulence | VFDB ({func}`~thetaverse.arg.read_vfdb`) |
| CAZymes | dbCAN ({func}`~thetaverse.enzyme.read_dbcan`) |
| Mobile elements | PlasmidFinder ({func}`~thetaverse.plasmid.read_plasmidfinder`), geNomad ({func}`~thetaverse.plasmid.read_genomad`) |
| MAGs and binning | Bakta ({func}`~thetaverse.mag.read_bakta`), MAG quality reports ({func}`~thetaverse.mag.read_mag_quality`), FastANI / skani tables ({func}`~thetaverse.mag.read_ani_table`), CoverM ({func}`~thetaverse.mag.read_coverm`) |
| Strains | inStrain profile & compare ({func}`~thetaverse.strain.read_instrain`), StrainScan ({func}`~thetaverse.strain.read_strainscan`). MetaPhlAn SGB profiles remain taxonomy evidence |
| Generic tables | delimited abundance tables ({func}`~thetaverse.io.read_abundance_table`, chunked variant), sample / feature metadata, {func}`~thetaverse.io.read_biom`, Newick ({func}`~thetaverse.phylogeny.read_newick`) |

Twenty-five named tools, plus the generic delimited-table, BIOM and Newick
formats. Large inputs stream through the `*_chunked`
variants and CSR-backed {class}`SparseThetaData`.

## Ecosystem interchange

| Format | Direction | Boundary |
| --- | --- | --- |
| AnnData / MuData (H5AD, H5MU) | read / write / backed | {func}`~thetaverse.io.read_h5ad` … {func}`~thetaverse.io.write_h5mu`, {func}`~thetaverse.io.open_h5ad` |
| Zarr stores | read / write / lazy | {func}`~thetaverse.io.read_zarr`, {func}`~thetaverse.io.open_zarr` |
| BIOM | read / write | {func}`~thetaverse.io.read_biom`, {func}`~thetaverse.io.write_biom` |
| QZA BIOM-backed feature tables | read | {func}`~thetaverse.io.read_qza`; see {doc}`interop` for archive and semantic-type boundaries |
| Native `tdata` / `mtdata` | save / load / migrate | {func}`~thetaverse.io.save_tdata`, {func}`~thetaverse.io.load_mtdata` |
| R / export | tables and PlotSpec replay | {doc}`recipes/export-r` |

## Analysis surface

The shared, question-oriented core lives in three task packages —
`thetaverse.diversity`, `thetaverse.ordination` and
`thetaverse.differential`; every function takes and returns the shared
objects. Deeper task-specific analyses (longitudinal mixed models,
networks, ML, MAG / strain / resistome / functional tools) live in the
curated namespaces.

| Question | Functions (module) |
| --- | --- |
| How diverse? | `thetaverse.diversity` (`shannon`, `simpson`, `chao1`, `observed_features`, `pielou_evenness`, `alpha_diversity`, `beta_diversity`, `beta_rarefaction`, `core_metrics`); phylogenetic metrics (Faith's PD, UniFrac, `core_metrics_phylogenetic`) in {mod}`thetaverse.phylogeny` |
| Do groups differ? | `thetaverse.diversity` (`permanova`, `anosim`, `permdisp`, `alpha_group_significance` / `beta_group_significance`); cross-assay (Mantel, Procrustes, `correlate_tdata`) in {mod}`thetaverse.integrate` |
| Which features differ? | `thetaverse.differential` (`differential_abundance`, `benjamini_hochberg`, `ancombc`, `ancom`, `dirmult_ttest`, `paired_differential_abundance`, `structural_zeros`) |
| Structure and ordination? | `thetaverse.ordination` (`pcoa`, `pca`, `nmds`, `pcoa_biplot`, `spectral_embedding`, `umap`, `neighbors`, `cluster`) |
| Community and taxonomy? | `thetaverse.diversity` (`core_microbiome`, `top_features`, `rarefaction_curve`), `aggregate_samples` in {mod}`thetaverse.integrate`, `collapse_features` in {mod}`thetaverse.taxonomy` |
| Task-specific questions? | the curated namespaces — {mod}`thetaverse.taxonomy`, {mod}`thetaverse.arg`, {mod}`thetaverse.plasmid`, {mod}`thetaverse.strain`, {mod}`thetaverse.enzyme`, {mod}`thetaverse.mag`, {mod}`thetaverse.phylogeny`, {mod}`thetaverse.network`, {mod}`thetaverse.longitudinal`, {mod}`thetaverse.ml`, {mod}`thetaverse.integrate` |

`pp` covers filtering (`filter_features` / `filter_samples`), prevalence and
variability, normalisation (`normalize_total`, `relative_abundance`, `rarefy`,
`scale_features`), compositional transforms (`clr`, `rclr`, `ilr`, closure)
and validation / quality reports. `pl` mirrors the analysis surface: ecology
and ordination plots in `downstream` / `advanced`, per-tool figures
(`card`, `dbcan`, `eggnog`, `vfdb`, `gtdb_subtree`, `bakta_circular`),
generic builders (`common`), interactive Plotly rendering, and
publication export with shared themes and palettes.

The downstream path is composed explicitly: chain the `pp` / `diversity` /
`ordination` / `differential` / `pl` calls above — read, validate, filter,
transform, alpha / beta, ordination, differential abundance, group tests,
plots — and every step lands in
provenance. The eleven curated task namespaces ({mod}`thetaverse.taxonomy`,
{mod}`thetaverse.arg`, {mod}`thetaverse.plasmid`, {mod}`thetaverse.strain`,
{mod}`thetaverse.enzyme`, {mod}`thetaverse.mag`, {mod}`thetaverse.phylogeny`,
{mod}`thetaverse.network`, {mod}`thetaverse.longitudinal`,
{mod}`thetaverse.ml` and {mod}`thetaverse.integrate`) group each task's readers,
tools and plots into one import, layered on the shared `io` / `pp` grammar,
the three analysis task packages and `pl`; their readers register into
`io` on import, so
{func}`~thetaverse.io.read_mtdata` assembles a
results directory into a `MuThetaData`.
