# Feature coverage

What ThetaVerse implements natively, which inputs its readers accept, what has
been validated and what is still open. The inventory describes ThetaVerse-native
capability categories. It distinguishes native analysis, result readers and
optional tool adapters. Adapters require separately installed executables or
databases; real-tool validation is recorded by `external.verification_matrix()`.

An available interface is not a claim of biological validation, complete
workflow execution or equivalence to another implementation.

Catalog audit date: **2026-11-10**.
Downloads: [CSV](../_static/capabilities/capability-inventory.csv) ·
[JSON with API and test evidence](../_static/capabilities/capability-inventory.json).

| Category | Capability | ThetaVerse implementation | Public API | Validation boundary |
| --- | --- | --- | --- | --- |
| Data acquisition & preprocessing | SRA retrieval | SRA Toolkit prefetch/fasterq-dump adapters and run-to-FASTQ recipe; live download not verified | `thetaverse.workflows.build_workflow`, `thetaverse.external.SraPrefetchRunner`, `thetaverse.external.FasterqDumpRunner` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Read QC & trimming | fastp adapter for single/paired reads; HTML/JSON reports and content-verified resume | `thetaverse.external.FastpRunner` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Host read removal | Bowtie 2/samtools host-removal recipe with caller-supplied reference; SortMeRNA adapter for separate rRNA depletion | `thetaverse.workflows.build_workflow`, `thetaverse.external.Bowtie2Runner`, `thetaverse.external.SamtoolsRunner`, `thetaverse.external.SortmernaRunner` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Input interoperability | QZA BIOM-backed feature tables; BIOM/h5ad/Zarr/CAMI/HUMAnN/MetaPhlAn readers | `thetaverse.io.read_qza`, `thetaverse.io.read_biom`, `thetaverse.io.read_h5ad`, `thetaverse.io.read_zarr`, `thetaverse.taxonomy.read_cami_profile`, `thetaverse.enzyme.read_humann`, `thetaverse.taxonomy.read_metaphlan` | not applicable |
| Taxonomic profiling | Read-based classification | MetaPhlAn adapter and profile reader | `thetaverse.taxonomy.read_metaphlan` | environment-dependent; real smoke required |
| Taxonomic profiling | MAG classification | GTDB-Tk adapter and reader | `thetaverse.taxonomy.read_gtdbtk` | environment-dependent; real smoke required |
| Taxonomic profiling | Database fetch and build | Explicit SHA256-verified download; BLAST/DIAMOND database builders | `thetaverse.external.fetch_reference` | environment-dependent; real smoke required |
| Taxonomic profiling | Feature table operations | Filter/collapse/aggregate/merge and scaling | `thetaverse.pp.filter_features`, `thetaverse.taxonomy.collapse_features`, `thetaverse.integrate.aggregate_samples`, `thetaverse.integrate.merge_tdata` | not applicable |
| Assembly and MAGs | Genome assembly | MEGAHIT/metaSPAdes adapters and assembly recipe | `thetaverse.workflows.build_workflow` | environment-dependent; real smoke required |
| Assembly and MAGs | Read mapping and abundance | Bowtie 2/samtools/CoverM/Salmon; TPM aggregation | `thetaverse.mag.read_coverm`, `thetaverse.mag.aggregate_tpm_by_key` | environment-dependent; real smoke required |
| Assembly and MAGs | Contig binning | MetaBAT 2/MaxBin 2 adapters; FASTA-bin interchange | `thetaverse.mag.read_fasta_bins`, `thetaverse.mag.write_fasta_bins` | environment-dependent; real smoke required |
| Assembly and MAGs | Assembly and MAG QC | QUAST/BUSCO/CheckM/CheckM2 adapters and quality readers | `thetaverse.mag.read_mag_quality`, `thetaverse.mag.read_mimag_quality` | environment-dependent; real smoke required |
| Assembly and MAGs | MAG chimerism and filtering | GUNC adapter; completeness/contamination and MIMAG criteria | `thetaverse.mag.filter_mags_by_quality`, `thetaverse.mag.summarize_mimag_quality`, `thetaverse.mag.screen_ani_hits` | environment-dependent; real smoke required |
| Assembly and MAGs | MAG dereplication and relatedness | dRep dereplication; skani/pyFastANI ANI; pySylph sketching | `thetaverse.mag.read_ani_table` | environment-dependent; real smoke required |
| Functional annotation | Read functional profiling | HUMAnN adapter and reader | `thetaverse.enzyme.read_humann` | environment-dependent; real smoke required |
| Functional annotation | Gene and contig annotation | eggNOG-mapper; MMseqs2 reference search and clustering | `thetaverse.enzyme.read_emapper` | environment-dependent; real smoke required |
| Functional annotation | KEGG KO profiling | KofamScan adapter; KEGG hit/KO readers and profiles | `thetaverse.enzyme.read_kofamscan`, `thetaverse.enzyme.read_kegg_hits`, `thetaverse.enzyme.functional_profile` | environment-dependent; real smoke required |
| Functional annotation | CAZymes | dbCAN adapter, native HMM-domain reader and family summaries; CGC/substrate readers are separate components | `thetaverse.enzyme.read_dbcan`, `thetaverse.cazyme.read_hmmsearch_domains` | environment-dependent; real smoke required |
| Functional annotation | Virulence factor annotation | Extension reader: VFDB result reader; caller-supplied reference search via BLAST/DIAMOND | `thetaverse.arg.read_vfdb` | environment-dependent; real smoke required |
| Functional annotation | Gene prediction and profile annotation | Prodigal/pyrodigal/Prokka/Bakta; pyhmmer profile search (not a gene caller) | `thetaverse.mag.read_bakta` | environment-dependent; real smoke required |
| Differential and statistics | Differential abundance | Wilcoxon/t/Welch/Kruskal/CLR-GLM/NB-GLM/ZINB/hurdle/ANCOM/ANCOM-BC/DirMult | `thetaverse.differential.differential_abundance`, `thetaverse.differential.ancom`, `thetaverse.differential.ancombc`, `thetaverse.differential.dirmult_ttest` | not applicable |
| Differential and statistics | Group association tests | PERMANOVA/ANOSIM/PERMDISP/Mantel/Procrustes | `thetaverse.diversity.permanova`, `thetaverse.diversity.anosim`, `thetaverse.diversity.permdisp`, `thetaverse.integrate.mantel`, `thetaverse.integrate.procrustes` | not applicable |
| Differential and statistics | Longitudinal modelling | Extension: LME/GLMM/nonlinear mixed/exposure screen | `thetaverse.longitudinal.linear_mixed_effects`, `thetaverse.longitudinal.generalized_mixed_effects`, `thetaverse.longitudinal.nonlinear_mixed_effects`, `thetaverse.longitudinal.time_varying_exposure_effects` | not applicable |
| Differential and statistics | ML biomarkers | Extension: RF/LogReg/GBM/SVM and held-out cross-cohort validation | `thetaverse.ml.classify`, `thetaverse.ml.cross_cohort_classify`, `thetaverse.ml.nested_cross_cohort_classify` | not applicable |
| Viromics AMR and strains | Virus identification | geNomad adapter and result reader | `thetaverse.plasmid.read_genomad` | environment-dependent; real smoke required |
| Viromics AMR and strains | Plasmid detection | PlasmidFinder/geNomad adapters and readers | `thetaverse.plasmid.read_plasmidfinder` | environment-dependent; real smoke required |
| Viromics AMR and strains | AMR genes | ABRicate/AMRFinderPlus/RGI/DeepARG/fARGene/hAMRonization/ARGNorm adapters; report harmonization | `thetaverse.arg.read_arg_reports`, `thetaverse.arg.harmonize_arg` | environment-dependent; real smoke required |
| Viromics AMR and strains | Strain-level analysis | Extension: inStrain/StrainScan adapters and readers | `thetaverse.strain.read_instrain`, `thetaverse.strain.read_strainscan` | environment-dependent; real smoke required |
| Downstream and visualization | Diversity profiling | Alpha/beta metrics, phylogenetic metrics and rarefaction | `thetaverse.diversity.core_metrics`, `thetaverse.diversity.beta_rarefaction`, `thetaverse.phylogeny.core_metrics_phylogenetic` | not applicable |
| Downstream and visualization | Ordination | PCoA/PCA/NMDS/UMAP | `thetaverse.ordination.pcoa`, `thetaverse.ordination.pca`, `thetaverse.ordination.nmds`, `thetaverse.ordination.umap` | not applicable |
| Downstream and visualization | Phylogenetics | IQ-TREE adapter; UniFrac/Faith PD/iTOL export | `thetaverse.phylogeny.unifrac`, `thetaverse.phylogeny.faith_pd`, `thetaverse.phylogeny.write_itol_annotation` | environment-dependent; real smoke required |
| Downstream and visualization | Co-occurrence networks | Spearman correlation networks with explicit thresholds | `thetaverse.network.cooccurrence_network_tdata` | not applicable |
| Downstream and visualization | Multi-cohort integration | Merge, location/scale batch adjustment, held-out cross-cohort AUC | `thetaverse.integrate.merge_tdata`, `thetaverse.integrate.correct_batch_effect`, `thetaverse.integrate.batch_summary`, `thetaverse.integrate.build_project`, `thetaverse.integrate.query_relations`, `thetaverse.integrate.mag_feature_context`, `thetaverse.ml.cross_cohort_classify` | not applicable |
| Downstream and visualization | Visualization | Plotting functions, interactive backends and PlotSpec replay | `thetaverse.pl.PlotSpec` | not applicable |
| Infrastructure | Data container | ThetaData/SparseThetaData/MuThetaData and AnnData/MuData interchange | `thetaverse.data.ThetaData`, `thetaverse.data.MuThetaData`, `thetaverse.io.to_anndata` | not applicable |
| Infrastructure | Parallelism and resume | Bounded parallel DAGs; content-verified resume; chunked matrix I/O; reference profile planning | `thetaverse.workflows.Workflow`, `thetaverse.workflow.build_reference_workflow`, `thetaverse.workflow.validate_paired_manifest` | not applicable |
| Infrastructure | Provenance | Per-operation and command provenance; execution manifests; portable project bundles | `thetaverse.core.ProvenanceRecord`, `thetaverse.io.write_project_bundle`, `thetaverse.io.read_project_bundle` | not applicable |
| Infrastructure | Deployment | Local-checkout installation; existing managed environment; 14 optional workflow recipes | `thetaverse.workflows.build_workflow` | not applicable |
| Infrastructure | Acceleration | Optional extension: Cython/CuPy numerical kernels; parity regression tests; no target-hardware performance claim | `thetaverse.core.Settings` | not applicable |
| Agent readiness | Agent interface | Extension: machine-readable capability/operation catalog, versioned capability contracts and dry-run planning; no autonomous agent | `thetaverse.capabilities.agent_catalog`, `thetaverse.capabilities.capability_contracts`, `thetaverse.capabilities.get_capability_contract`, `thetaverse.capabilities.plan_tool` | not applicable |

## Implementation and validation boundaries

The public API paths, adapter names and regression files for every row are
checked by `tests/test_capabilities.py`. The downloadable JSON is generated
from the same runtime catalog exposed by `tv.capabilities.capability_matrix()`.

The fourteen workflow recipes are SRA retrieval, host removal, assembly, read mapping, binning, MAG QC,
dereplication, read taxonomy, functional profiling, gene annotation, CAZymes,
MAG taxonomy, strain profiling and phylogeny. They produce inspectable plans
and require separately installed tools/databases. Other tools can be composed
with `Step`/`Workflow`. See [execution guide](execution.ipynb).

Live optional-wheel tests cover pyrodigal, pyhmmer, pySkani, pyFastANI and
pySylph on artificial sequences. Self-comparison and API checks are distinct
from biological benchmarks. Database-backed CLI integration remains an
environment-specific validation task; missing tools are never reported as verified.

ThetaVerse's ANCOM-BC implementation is not a claim of equivalence to every
ANCOM-BC2 variant. Batch adjustment is location/scale correction, not ComBat.
Artifact import and content-addressed resume do not reproduce external
framework replay semantics. The agent interface is discovery plus command
planning, not an autonomous agent. Strain, longitudinal, ML, GPU and agent
rows are extensions outside the dev MAG-first path. BGC and VF entries are
extension readers; installing a reader does not run the upstream tool.

```{toctree}
:hidden:

Reader and analysis coverage <coverage>
Evidence and claiming limits <evidence>
Capability categories and evaluation <recipes/comparison>
Benchmarks <benchmarks>
GCMeta validation record <gcmeta-validation>
```
