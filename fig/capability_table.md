# ThetaVerse capability categories

Catalog audit date: **2026-11-10**. This table is generated from the ThetaVerse runtime capability catalog.

| Category | Capability | ThetaVerse implementation | Validation boundary |
| --- | --- | --- | --- |
| Data acquisition & preprocessing | SRA retrieval | SRA Toolkit prefetch/fasterq-dump adapters and run-to-FASTQ recipe; live download not verified | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Read QC & trimming | fastp adapter for single/paired reads; HTML/JSON reports and content-verified resume | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Host read removal | Bowtie 2/samtools host-removal recipe with caller-supplied reference; SortMeRNA adapter for separate rRNA depletion | environment-dependent; real smoke required |
| Data acquisition & preprocessing | Input interoperability | QZA BIOM-backed feature tables; BIOM/h5ad/Zarr/CAMI/HUMAnN/MetaPhlAn readers | not applicable |
| Taxonomic profiling | Read-based classification | MetaPhlAn adapter and profile reader | environment-dependent; real smoke required |
| Taxonomic profiling | MAG classification | GTDB-Tk adapter and reader | environment-dependent; real smoke required |
| Taxonomic profiling | Database fetch and build | Explicit SHA256-verified download; BLAST/DIAMOND database builders | environment-dependent; real smoke required |
| Taxonomic profiling | Feature table operations | Filter/collapse/aggregate/merge and scaling | not applicable |
| Assembly and MAGs | Genome assembly | MEGAHIT/metaSPAdes adapters and assembly recipe | environment-dependent; real smoke required |
| Assembly and MAGs | Read mapping and abundance | Bowtie 2/samtools/CoverM/Salmon; TPM aggregation | environment-dependent; real smoke required |
| Assembly and MAGs | Contig binning | MetaBAT 2/MaxBin 2 adapters; FASTA-bin interchange | environment-dependent; real smoke required |
| Assembly and MAGs | Assembly and MAG QC | QUAST/BUSCO/CheckM/CheckM2 adapters and quality readers | environment-dependent; real smoke required |
| Assembly and MAGs | MAG chimerism and filtering | GUNC adapter; completeness/contamination and MIMAG criteria | environment-dependent; real smoke required |
| Assembly and MAGs | MAG dereplication and relatedness | dRep dereplication; skani/pyFastANI ANI; pySylph sketching | environment-dependent; real smoke required |
| Functional annotation | Read functional profiling | HUMAnN adapter and reader | environment-dependent; real smoke required |
| Functional annotation | Gene and contig annotation | eggNOG-mapper; MMseqs2 reference search and clustering | environment-dependent; real smoke required |
| Functional annotation | KEGG KO profiling | KofamScan adapter; KEGG hit/KO readers and profiles | environment-dependent; real smoke required |
| Functional annotation | CAZymes | dbCAN adapter, native HMM-domain reader and family summaries; CGC/substrate readers are separate components | environment-dependent; real smoke required |
| Functional annotation | Virulence factor annotation | Extension reader: VFDB result reader; caller-supplied reference search via BLAST/DIAMOND | environment-dependent; real smoke required |
| Functional annotation | Gene prediction and profile annotation | Prodigal/pyrodigal/Prokka/Bakta; pyhmmer profile search (not a gene caller) | environment-dependent; real smoke required |
| Differential and statistics | Differential abundance | Wilcoxon/t/Welch/Kruskal/CLR-GLM/NB-GLM/ZINB/hurdle/ANCOM/ANCOM-BC/DirMult | not applicable |
| Differential and statistics | Group association tests | PERMANOVA/ANOSIM/PERMDISP/Mantel/Procrustes | not applicable |
| Differential and statistics | Longitudinal modelling | Extension: LME/GLMM/nonlinear mixed/exposure screen | not applicable |
| Differential and statistics | ML biomarkers | Extension: RF/LogReg/GBM/SVM and held-out cross-cohort validation | not applicable |
| Viromics AMR and strains | Virus identification | geNomad adapter and result reader | environment-dependent; real smoke required |
| Viromics AMR and strains | Plasmid detection | PlasmidFinder/geNomad adapters and readers | environment-dependent; real smoke required |
| Viromics AMR and strains | AMR genes | ABRicate/AMRFinderPlus/RGI/DeepARG/fARGene/hAMRonization/ARGNorm adapters; report harmonization | environment-dependent; real smoke required |
| Viromics AMR and strains | Strain-level analysis | Extension: inStrain/StrainScan adapters and readers | environment-dependent; real smoke required |
| Downstream and visualization | Diversity profiling | Alpha/beta metrics, phylogenetic metrics and rarefaction | not applicable |
| Downstream and visualization | Ordination | PCoA/PCA/NMDS/UMAP | not applicable |
| Downstream and visualization | Phylogenetics | IQ-TREE adapter; UniFrac/Faith PD/iTOL export | environment-dependent; real smoke required |
| Downstream and visualization | Co-occurrence networks | Spearman correlation networks with explicit thresholds | not applicable |
| Downstream and visualization | Multi-cohort integration | Merge, location/scale batch adjustment, held-out cross-cohort AUC | not applicable |
| Downstream and visualization | Visualization | Plotting functions, interactive backends and PlotSpec replay | not applicable |
| Infrastructure | Data container | ThetaData/SparseThetaData/MuThetaData and AnnData/MuData interchange | not applicable |
| Infrastructure | Parallelism and resume | Bounded parallel DAGs; content-verified resume; chunked matrix I/O; reference profile planning | not applicable |
| Infrastructure | Provenance | Per-operation and command provenance; execution manifests; portable project bundles | not applicable |
| Infrastructure | Deployment | Local-checkout installation; existing managed environment; 14 optional workflow recipes | not applicable |
| Infrastructure | Acceleration | Optional extension: Cython/CuPy numerical kernels; parity regression tests; no target-hardware performance claim | not applicable |
| Agent readiness | Agent interface | Extension: machine-readable capability/operation catalog, versioned capability contracts and dry-run planning; no autonomous agent | not applicable |

Interface availability is not biological validation, complete workflow execution or equivalence to another implementation.
Optional adapters require separately installed tools and databases; real-tool evidence is recorded by `external.verification_matrix()`.
