"""Versioned capability evidence; generated documentation uses these same rows."""

from __future__ import annotations

from typing import Any

AUDIT_DATE = "2026-11-10"
SOURCES = {
    "paper_methods": "https://doi.org/10.1016/j.xgen.2026.101366",
    "fondue": "external-reference:fondue",
    "fastp": "external-reference:fastp",
    "quality_control": "external-reference:quality-control",
    "artifact_types": "external-reference:artifact-types",
    "annotate": "external-reference:annotate",
    "assembly": "external-reference:assembly",
    "mag": "external-reference:mag",
    "plugins": "external-reference:plugins",
    "ecosystem": "external-reference:ecosystem",
    "humann": "external-reference:humann",
    "workflows": "external-reference:workflows",
    "features": "external-reference:features",
    "longitudinal": "external-reference:longitudinal",
    "classifier": "external-reference:classifier",
    "diversity": "external-reference:diversity",
    "composition": "external-reference:composition",
}

# Each row: stable ID | category | capability | reference evidence | ThetaVerse
# implementation | public API examples | runners | bridges | sources | tests.
_ROWS = """
sra|Data acquisition & preprocessing|SRA retrieval|SRA retrieval plugin|SRA Toolkit prefetch/fasterq-dump adapters and run-to-FASTQ recipe; live download not verified|workflows.build_workflow,external.SraPrefetchRunner,external.FasterqDumpRunner|prefetch,fasterq_dump||fondue|test_external_sra.py
read_qc|Data acquisition & preprocessing|Read QC & trimming|fastp plugin|fastp adapter for single/paired reads; HTML/JSON reports and content-verified resume|external.FastpRunner|fastp||fastp|test_external_fastp.py,test_external.py
host_removal|Data acquisition & preprocessing|Host read removal|Bowtie 2/samtools; human pangenome construction and filtering actions|Bowtie 2/samtools host-removal recipe with caller-supplied reference; SortMeRNA adapter for separate rRNA depletion|workflows.build_workflow,external.Bowtie2Runner,external.SamtoolsRunner,external.SortmernaRunner|bowtie2,samtools,sortmerna||quality_control|test_host_removal.py,test_external.py
input_interop|Data acquisition & preprocessing|Input interoperability|Semantic types and artifact formats|QZA BIOM-backed feature tables; BIOM/h5ad/Zarr/CAMI/HUMAnN/MetaPhlAn readers|io.read_qza,io.read_biom,io.read_h5ad,io.read_zarr,taxonomy.read_cami_profile,enzyme.read_humann,taxonomy.read_metaphlan|||artifact_types|test_io_qza.py,test_compositional_biom_mtdata.py,test_io_anndata.py,test_io_cami.py,test_io_humann.py,test_io_profiling.py
read_taxonomy|Taxonomic profiling|Read-based classification|Kraken 2/Kaiju/Bracken; MetaPhlAn via optional HUMAnN plugin|MetaPhlAn adapter and profile reader|taxonomy.read_metaphlan|metaphlan||annotate,humann|test_external.py,test_io_profiling.py
mag_taxonomy|Taxonomic profiling|MAG classification|Kraken 2|GTDB-Tk adapter and reader|taxonomy.read_gtdbtk|gtdbtk||annotate|test_external_gtdbtk.py
databases|Taxonomic profiling|Database fetch and build|Kraken 2/Kaiju/eggNOG/DIAMOND database actions|Explicit SHA256-verified download; BLAST/DIAMOND database builders|external.fetch_reference|makeblastdb,diamond||annotate|test_workflow_engine.py,test_external.py
feature_tables|Taxonomic profiling|Feature table operations|Filter/merge/group/relative-frequency actions|Filter/collapse/aggregate/merge and scaling|pp.filter_features,taxonomy.collapse_features,integrate.aggregate_samples,integrate.merge_tdata|||features|test_integrate_aggregate.py,test_integrate.py
assembly|Assembly and MAGs|Genome assembly|MEGAHIT/SPAdes|MEGAHIT/metaSPAdes adapters and assembly recipe|workflows.build_workflow|megahit,spades||assembly|test_external_assembly_outputs.py
mapping|Assembly and MAGs|Read mapping and abundance|Bowtie 2/sorted alignments; abundance estimation|Bowtie 2/samtools/CoverM/Salmon; TPM aggregation|mag.read_coverm,mag.aggregate_tpm_by_key|bowtie2,samtools,coverm,salmon||assembly,mag|test_external_coverm.py,test_external_expression.py
binning|Assembly and MAGs|Contig binning|MetaBAT 2/SemiBin2|MetaBAT 2/MaxBin 2 adapters; FASTA-bin interchange|mag.read_fasta_bins,mag.write_fasta_bins|metabat2,maxbin||mag|test_external_assembly_outputs.py,test_mag_fasta_bins.py
mag_qc|Assembly and MAGs|Assembly and MAG QC|QUAST/BUSCO; CheckM via optional integration|QUAST/BUSCO/CheckM/CheckM2 adapters and quality readers|mag.read_mag_quality,mag.read_mimag_quality|quast,busco,checkm,checkm2||assembly,mag,ecosystem|test_external_mag_quality.py,test_external_busco.py
mag_filter|Assembly and MAGs|MAG chimerism and filtering|MAG filtering; GUNC via optional integration|GUNC adapter; completeness/contamination and MIMAG criteria|mag.filter_mags_by_quality,mag.summarize_mimag_quality,mag.screen_ani_hits|gunc||mag,ecosystem|test_external_gunc.py,test_mag_quality.py,test_anammox_parity.py
dereplication|Assembly and MAGs|MAG dereplication and relatedness|Distance-based dereplication/sourmash; skani via optional integration|dRep dereplication; skani/pyFastANI ANI; pySylph sketching|mag.read_ani_table|drep,skani|pyskani,pyfastani,pysylph|mag,ecosystem|test_external_drep.py,test_external_skani.py,test_pyeco.py
read_function|Functional annotation|Read functional profiling|HUMAnN 3 via optional plugin|HUMAnN adapter and reader|enzyme.read_humann|humann||humann|test_external_humann.py
annotation|Functional annotation|Gene and contig annotation|eggNOG/DIAMOND/HMMER|eggNOG-mapper; MMseqs2 reference search and clustering|enzyme.read_emapper|emapper,mmseqs||annotate|test_external_annotators.py,test_workflow_engine.py
ko|Functional annotation|KEGG KO profiling|eggNOG-derived annotations|KofamScan adapter; KEGG hit/KO readers and profiles|enzyme.read_kofamscan,enzyme.read_kegg_hits,enzyme.functional_profile|kofamscan||annotate|test_external_annotators.py,test_io_mag_contracts.py
cazy|Functional annotation|CAZymes|eggNOG-derived CAZyme annotations in the cocoa case (extract-annotations; max_evalue=0.0001); not a dbCAN ensemble claim|dbCAN adapter, native HMM-domain reader and family summaries; CGC/substrate readers are separate components|enzyme.read_dbcan,cazyme.read_hmmsearch_domains|dbcan||paper_methods,annotate|test_external_annotators.py,test_io_dbcan.py,test_cazyme_hmmsearch.py
virulence|Functional annotation|Virulence factor annotation|Not documented in audited core/plugin sources|Extension reader: VFDB result reader; caller-supplied reference search via BLAST/DIAMOND|arg.read_vfdb|blastp,diamond||plugins|test_io_vfdb.py,test_external.py
gene_prediction|Functional annotation|Gene prediction and profile annotation|Prodigal; HMMER ortholog search|Prodigal/pyrodigal/Prokka/Bakta; pyhmmer profile search (not a gene caller)|mag.read_bakta|prodigal,pyrodigal,prokka,bakta,hmmsearch|pyrodigal,pyhmmer|annotate|test_external_assembly.py,test_pyeco.py
differential|Differential and statistics|Differential abundance|Composition-aware differential abundance methods|Wilcoxon/t/Welch/Kruskal/CLR-GLM/NB-GLM/ZINB/hurdle/ANCOM/ANCOM-BC/DirMult|differential.differential_abundance,differential.ancom,differential.ancombc,differential.dirmult_ttest|||ecosystem,composition|test_differential.py
association|Differential and statistics|Group association tests|Diversity-based group association methods|PERMANOVA/ANOSIM/PERMDISP/Mantel/Procrustes|diversity.permanova,diversity.anosim,diversity.permdisp,integrate.mantel,integrate.procrustes|||diversity|test_diversity_beta_group.py,test_integrate_cross.py
longitudinal|Differential and statistics|Longitudinal modelling|Longitudinal plugin; install compatibility is version-specific|Extension: LME/GLMM/nonlinear mixed/exposure screen|longitudinal.linear_mixed_effects,longitudinal.generalized_mixed_effects,longitudinal.nonlinear_mixed_effects,longitudinal.time_varying_exposure_effects|||longitudinal|test_longitudinal.py
ml|Differential and statistics|ML biomarkers|Sample-classifier plugin|Extension: RF/LogReg/GBM/SVM and held-out cross-cohort validation|ml.classify,ml.cross_cohort_classify,ml.nested_cross_cohort_classify|||classifier|test_ml.py
viruses|Viromics AMR and strains|Virus identification|Optional viromics plugin|geNomad adapter and result reader|plasmid.read_genomad|genomad||ecosystem|test_io_profiling.py,test_external_annotators.py
plasmids|Viromics AMR and strains|Plasmid detection|Not documented in audited core/plugin sources|PlasmidFinder/geNomad adapters and readers|plasmid.read_plasmidfinder|plasmidfinder,genomad||plugins|test_io_plasmidfinder.py,test_external.py
amr|Viromics AMR and strains|AMR genes|AMRFinderPlus/RGI optional integration|ABRicate/AMRFinderPlus/RGI/DeepARG/fARGene/hAMRonization/ARGNorm adapters; report harmonization|arg.read_arg_reports,arg.harmonize_arg|abricate,amrfinderplus,rgi,deeparg,fargene,hamronize,argnorm||ecosystem|test_io_argtools.py,test_external_annotators.py
strains|Viromics AMR and strains|Strain-level analysis|Not documented in audited core/plugin sources|Extension: inStrain/StrainScan adapters and readers|strain.read_instrain,strain.read_strainscan|instrain,strainscan||plugins|test_strain.py,test_external.py
diversity|Downstream and visualization|Diversity profiling|Diversity profiling and core metrics|Alpha/beta metrics, phylogenetic metrics and rarefaction|diversity.core_metrics,diversity.beta_rarefaction,phylogeny.core_metrics_phylogenetic|||diversity|test_diversity.py
ordination|Downstream and visualization|Ordination|Diversity and visualization ordination methods|PCoA/PCA/NMDS/UMAP|ordination.pcoa,ordination.pca,ordination.nmds,ordination.umap|||diversity|test_ordination.py
phylogeny|Downstream and visualization|Phylogenetics|Phylogenetic diversity methods; unconfirmed claims excluded|IQ-TREE adapter; UniFrac/Faith PD/iTOL export|phylogeny.unifrac,phylogeny.faith_pd,phylogeny.write_itol_annotation|iqtree||diversity|test_external_expression.py,test_phylogeny.py
networks|Downstream and visualization|Co-occurrence networks|Not documented in audited core/plugin sources|Spearman correlation networks with explicit thresholds|network.cooccurrence_network_tdata|||plugins|test_network.py
integration|Downstream and visualization|Multi-cohort integration|Feature-table merge; no dedicated cross-cohort AUC documented here|Merge, location/scale batch adjustment, held-out cross-cohort AUC|integrate.merge_tdata,integrate.correct_batch_effect,integrate.batch_summary,integrate.build_project,integrate.query_relations,integrate.mag_feature_context,ml.cross_cohort_classify|||features,plugins|test_integrate.py,test_ml.py,test_s2_relational_project.py,test_thetaspec_relations.py
visualization|Downstream and visualization|Visualization|Interactive visualizations and QC checkpoints|Plotting functions, interactive backends and PlotSpec replay|pl.PlotSpec|||workflows|test_plotting.py,test_plotting.py
container|Infrastructure|Data container|Artifact and cache-based data containers|ThetaData/SparseThetaData/MuThetaData and AnnData/MuData interchange|data.ThetaData,data.MuThetaData,io.to_anndata|||workflows|test_core_thetadata.py,test_io_anndata.py
execution|Infrastructure|Parallelism and resume|Action workflows and cached execution|Bounded parallel DAGs; content-verified resume; chunked matrix I/O; reference profile planning|workflows.Workflow,workflow.build_reference_workflow,workflow.validate_paired_manifest|||workflows|test_workflow_engine.py,test_external.py,test_docs.py
provenance|Infrastructure|Provenance|Provenance tracking and replay|Per-operation and command provenance; execution manifests; portable project bundles|core.ProvenanceRecord,io.write_project_bundle,io.read_project_bundle|||ecosystem,workflows|test_core_thetadata.py,test_external.py,test_bundle_portability.py
deployment|Infrastructure|Deployment|Distribution and optional plugins|Local-checkout installation; existing managed environment; 14 optional workflow recipes|workflows.build_workflow|||ecosystem|test_workflow_engine.py,test_docs.py
acceleration|Infrastructure|Acceleration|Artifact cache; no numerical GPU parity claim in audited sources|Optional extension: Cython/CuPy numerical kernels; parity regression tests; no target-hardware performance claim|core.Settings|||workflows|test_accel.py,test_gpu.py
agent|Agent readiness|Agent interface|No dedicated agent interface documented in audited sources|Extension: machine-readable capability/operation catalog, versioned capability contracts and dry-run planning; no autonomous agent|capabilities.agent_catalog,capabilities.capability_contracts,capabilities.get_capability_contract,capabilities.plan_tool|||plugins|test_capabilities.py,test_mag_pilot.py
"""

CAPABILITIES: list[dict[str, Any]] = []
for _line in _ROWS.strip().splitlines():
    _id, _category, _capability, _reference, _theta, _apis, _runners, _bridges, _sources, _tests = (
        _line.split("|")
    )
    CAPABILITIES.append(
        {
            "id": _id,
            "category": _category,
            "capability": _capability,
            "reference": _reference,
            "thetaverse": _theta,
            "apis": ["thetaverse." + p for p in _apis.split(",") if p],
            "runners": [p for p in _runners.split(",") if p],
            "bridges": [p for p in _bridges.split(",") if p],
            "sources": _sources.split(","),
            "tests": _tests.split(","),
            "external_validation": "environment-dependent; real smoke required"
            if _runners or _bridges
            else "not applicable",
        }
    )
