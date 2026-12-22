# ThetaVerse capability evidence ledger

Catalog audit date: **2026-11-10**. Rows are generated from `thetaverse.capabilities.capability_matrix()`.

The ledger records implementation anchors and validation boundaries. It does not promote interface availability to biological validation or complete workflow execution.

| Category | Capability | Public API | Runners | Bridges | Regression tests | Validation boundary |
| --- | --- | --- | --- | --- | --- | --- |
| Data acquisition & preprocessing | SRA retrieval | `thetaverse.workflows.build_workflow`, `thetaverse.external.SraPrefetchRunner`, `thetaverse.external.FasterqDumpRunner` | `prefetch`, `fasterq_dump` | — | `test_external_sra.py` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Read QC & trimming | `thetaverse.external.FastpRunner` | `fastp` | — | `test_external_fastp.py`, `test_external.py` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Host read removal | `thetaverse.workflows.build_workflow`, `thetaverse.external.Bowtie2Runner`, `thetaverse.external.SamtoolsRunner`, `thetaverse.external.SortmernaRunner` | `bowtie2`, `samtools`, `sortmerna` | — | `test_host_removal.py`, `test_external.py` | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Input interoperability | `thetaverse.io.read_qza`, `thetaverse.io.read_biom`, `thetaverse.io.read_h5ad`, `thetaverse.io.read_zarr`, `thetaverse.taxonomy.read_cami_profile`, `thetaverse.enzyme.read_humann`, `thetaverse.taxonomy.read_metaphlan` | — | — | `test_io_qza.py`, `test_compositional_biom_mtdata.py`, `test_io_anndata.py`, `test_io_cami.py`, `test_io_humann.py`, `test_io_profiling.py` | not applicable |
| Taxonomic profiling | Read-based classification | `thetaverse.taxonomy.read_metaphlan` | `metaphlan` | — | `test_external.py`, `test_io_profiling.py` | environment-dependent; real smoke required |
| Taxonomic profiling | MAG classification | `thetaverse.taxonomy.read_gtdbtk` | `gtdbtk` | — | `test_external_gtdbtk.py` | environment-dependent; real smoke required |
| Taxonomic profiling | Database fetch and build | `thetaverse.external.fetch_reference` | `makeblastdb`, `diamond` | — | `test_workflow_engine.py`, `test_external.py` | environment-dependent; real smoke required |
| Taxonomic profiling | Feature table operations | `thetaverse.pp.filter_features`, `thetaverse.taxonomy.collapse_features`, `thetaverse.integrate.aggregate_samples`, `thetaverse.integrate.merge_tdata` | — | — | `test_integrate_aggregate.py`, `test_integrate.py` | not applicable |
| Assembly and MAGs | Genome assembly | `thetaverse.workflows.build_workflow` | `megahit`, `spades` | — | `test_external_assembly_outputs.py` | environment-dependent; real smoke required |
| Assembly and MAGs | Read mapping and abundance | `thetaverse.mag.read_coverm`, `thetaverse.mag.aggregate_tpm_by_key` | `bowtie2`, `samtools`, `coverm`, `salmon` | — | `test_external_coverm.py`, `test_external_expression.py` | environment-dependent; real smoke required |
| Assembly and MAGs | Contig binning | `thetaverse.mag.read_fasta_bins`, `thetaverse.mag.write_fasta_bins` | `metabat2`, `maxbin` | — | `test_external_assembly_outputs.py`, `test_mag_fasta_bins.py` | environment-dependent; real smoke required |
| Assembly and MAGs | Assembly and MAG QC | `thetaverse.mag.read_mag_quality`, `thetaverse.mag.read_mimag_quality` | `quast`, `busco`, `checkm`, `checkm2` | — | `test_external_mag_quality.py`, `test_external_busco.py` | environment-dependent; real smoke required |
| Assembly and MAGs | MAG chimerism and filtering | `thetaverse.mag.filter_mags_by_quality`, `thetaverse.mag.summarize_mimag_quality`, `thetaverse.mag.screen_ani_hits` | `gunc` | — | `test_external_gunc.py`, `test_mag_quality.py`, `test_anammox_parity.py` | environment-dependent; real smoke required |
| Assembly and MAGs | MAG dereplication and relatedness | `thetaverse.mag.read_ani_table` | `drep`, `skani` | `pyskani`, `pyfastani`, `pysylph` | `test_external_drep.py`, `test_external_skani.py`, `test_pyeco.py` | environment-dependent; real smoke required |
| Functional annotation | Read functional profiling | `thetaverse.enzyme.read_humann` | `humann` | — | `test_external_humann.py` | environment-dependent; real smoke required |
| Functional annotation | Gene and contig annotation | `thetaverse.enzyme.read_emapper` | `emapper`, `mmseqs` | — | `test_external_annotators.py`, `test_workflow_engine.py` | environment-dependent; real smoke required |
| Functional annotation | KEGG KO profiling | `thetaverse.enzyme.read_kofamscan`, `thetaverse.enzyme.read_kegg_hits`, `thetaverse.enzyme.functional_profile` | `kofamscan` | — | `test_external_annotators.py`, `test_io_mag_contracts.py` | environment-dependent; real smoke required |
| Functional annotation | CAZymes | `thetaverse.enzyme.read_dbcan`, `thetaverse.cazyme.read_hmmsearch_domains` | `dbcan` | — | `test_external_annotators.py`, `test_io_dbcan.py`, `test_cazyme_hmmsearch.py` | environment-dependent; real smoke required |
| Functional annotation | Virulence factor annotation | `thetaverse.arg.read_vfdb` | `blastp`, `diamond` | — | `test_io_vfdb.py`, `test_external.py` | environment-dependent; real smoke required |
| Functional annotation | Gene prediction and profile annotation | `thetaverse.mag.read_bakta` | `prodigal`, `pyrodigal`, `prokka`, `bakta`, `hmmsearch` | `pyrodigal`, `pyhmmer` | `test_external_assembly.py`, `test_pyeco.py` | environment-dependent; real smoke required |
| Differential and statistics | Differential abundance | `thetaverse.differential.differential_abundance`, `thetaverse.differential.ancom`, `thetaverse.differential.ancombc`, `thetaverse.differential.dirmult_ttest` | — | — | `test_differential.py` | not applicable |
| Differential and statistics | Group association tests | `thetaverse.diversity.permanova`, `thetaverse.diversity.anosim`, `thetaverse.diversity.permdisp`, `thetaverse.integrate.mantel`, `thetaverse.integrate.procrustes` | — | — | `test_diversity_beta_group.py`, `test_integrate_cross.py` | not applicable |
| Differential and statistics | Longitudinal modelling | `thetaverse.longitudinal.linear_mixed_effects`, `thetaverse.longitudinal.generalized_mixed_effects`, `thetaverse.longitudinal.nonlinear_mixed_effects`, `thetaverse.longitudinal.time_varying_exposure_effects` | — | — | `test_longitudinal.py` | not applicable |
| Differential and statistics | ML biomarkers | `thetaverse.ml.classify`, `thetaverse.ml.cross_cohort_classify`, `thetaverse.ml.nested_cross_cohort_classify` | — | — | `test_ml.py` | not applicable |
| Viromics AMR and strains | Virus identification | `thetaverse.plasmid.read_genomad` | `genomad` | — | `test_io_profiling.py`, `test_external_annotators.py` | environment-dependent; real smoke required |
| Viromics AMR and strains | Plasmid detection | `thetaverse.plasmid.read_plasmidfinder` | `plasmidfinder`, `genomad` | — | `test_io_plasmidfinder.py`, `test_external.py` | environment-dependent; real smoke required |
| Viromics AMR and strains | AMR genes | `thetaverse.arg.read_arg_reports`, `thetaverse.arg.harmonize_arg` | `abricate`, `amrfinderplus`, `rgi`, `deeparg`, `fargene`, `hamronize`, `argnorm` | — | `test_io_argtools.py`, `test_external_annotators.py` | environment-dependent; real smoke required |
| Viromics AMR and strains | Strain-level analysis | `thetaverse.strain.read_instrain`, `thetaverse.strain.read_strainscan` | `instrain`, `strainscan` | — | `test_strain.py`, `test_external.py` | environment-dependent; real smoke required |
| Downstream and visualization | Diversity profiling | `thetaverse.diversity.core_metrics`, `thetaverse.diversity.beta_rarefaction`, `thetaverse.phylogeny.core_metrics_phylogenetic` | — | — | `test_diversity.py` | not applicable |
| Downstream and visualization | Ordination | `thetaverse.ordination.pcoa`, `thetaverse.ordination.pca`, `thetaverse.ordination.nmds`, `thetaverse.ordination.umap` | — | — | `test_ordination.py` | not applicable |
| Downstream and visualization | Phylogenetics | `thetaverse.phylogeny.unifrac`, `thetaverse.phylogeny.faith_pd`, `thetaverse.phylogeny.write_itol_annotation` | `iqtree` | — | `test_external_expression.py`, `test_phylogeny.py` | environment-dependent; real smoke required |
| Downstream and visualization | Co-occurrence networks | `thetaverse.network.cooccurrence_network_tdata` | — | — | `test_network.py` | not applicable |
| Downstream and visualization | Multi-cohort integration | `thetaverse.integrate.merge_tdata`, `thetaverse.integrate.correct_batch_effect`, `thetaverse.integrate.batch_summary`, `thetaverse.integrate.build_project`, `thetaverse.integrate.query_relations`, `thetaverse.integrate.mag_feature_context`, `thetaverse.ml.cross_cohort_classify` | — | — | `test_integrate.py`, `test_ml.py`, `test_s2_relational_project.py`, `test_thetaspec_relations.py` | not applicable |
| Downstream and visualization | Visualization | `thetaverse.pl.PlotSpec` | — | — | `test_plotting.py`, `test_plotting.py` | not applicable |
| Infrastructure | Data container | `thetaverse.data.ThetaData`, `thetaverse.data.MuThetaData`, `thetaverse.io.to_anndata` | — | — | `test_core_thetadata.py`, `test_io_anndata.py` | not applicable |
| Infrastructure | Parallelism and resume | `thetaverse.workflows.Workflow`, `thetaverse.workflow.build_reference_workflow`, `thetaverse.workflow.validate_paired_manifest` | — | — | `test_workflow_engine.py`, `test_external.py`, `test_docs.py` | not applicable |
| Infrastructure | Provenance | `thetaverse.core.ProvenanceRecord`, `thetaverse.io.write_project_bundle`, `thetaverse.io.read_project_bundle` | — | — | `test_core_thetadata.py`, `test_external.py`, `test_bundle_portability.py` | not applicable |
| Infrastructure | Deployment | `thetaverse.workflows.build_workflow` | — | — | `test_workflow_engine.py`, `test_docs.py` | not applicable |
| Infrastructure | Acceleration | `thetaverse.core.Settings` | — | — | `test_accel.py`, `test_gpu.py` | not applicable |
| Agent readiness | Agent interface | `thetaverse.capabilities.agent_catalog`, `thetaverse.capabilities.capability_contracts`, `thetaverse.capabilities.get_capability_contract`, `thetaverse.capabilities.plan_tool` | — | — | `test_capabilities.py`, `test_mag_pilot.py` | not applicable |

## Evidence boundaries

- Dry-run plans and simulated executables establish software wiring only.
- Real-tool smoke tests require recorded tools, databases, inputs and outputs.
- Numerical agreement requires a fixed reference, tolerance and recorded conditions.
- Biological validation requires independent data and a predefined acceptance criterion.
- A reloadable project bundle is not executable replay of every upstream step.
