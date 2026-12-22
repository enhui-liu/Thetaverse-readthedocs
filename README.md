<h1 align="center">ThetaVerse</h1>

<p align="center"><b>A relation-aware and provenance-preserving Python framework for metagenomic analysis</b></p>

<p align="center">
  <a href="https://github.com/PKU-EMBL/ThetaVerse/actions/workflows/ci.yml"><img alt="CI" src="https://img.shields.io/github/actions/workflow/status/PKU-EMBL/ThetaVerse/ci.yml?branch=main&style=flat-square&label=CI" /></a>
  <a href="https://thetaverse.readthedocs.io"><img alt="Docs" src="https://img.shields.io/readthedocs/thetaverse/latest?style=flat-square" /></a>
  <a href="https://www.python.org/"><img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-blue.svg?style=flat-square&logo=python" /></a>
</p>

**ThetaVerse** connects heterogeneous metagenomic outputs using explicit
entities, relations, evidence, measurements and provenance alongside
`ThetaData`, `SparseThetaData` and `MuThetaData`. The research contribution is
the metagenomics-native data and analysis framework, rather than tool count.

The [Framework-only plan](docs/design/ThetaVerse_Framework_Complete_Plan_CN.md)
is the current design authority. ThetaSpec is **`1.0-draft.1`**, not a frozen
1.0 standard. [Scope and conservative L0–L4 maturity](docs/developer/framework-alignment-review.md)
separate imports, adapters, reference equivalence and complete workflows.
The two complete read-based and genome-resolved reference profiles remain
under development; existing component recipes are not L4 evidence.

ThetaVerse connects common shotgun metagenomic tasks and specialist tools;
it does not reproduce every algorithm, maintain a global MAG database or
replace public data hosting. The new GCMeta importer reads official downloaded
metadata, FASTA and MD5 files without a scraper or undocumented API. Genome
catalogue observations remain distinct from independently sampled study data.
See the [GCMeta workflow and validation scope](docs/usage/gcmeta-catalogues.md).

[Documentation](https://thetaverse.readthedocs.io) ·
[First analysis](docs/get_started/introduction.md) ·
[Tutorials](docs/tutorials/index.md) · [Task tutorials](tutorials/README.md) · [API](docs/api/index.md)

![ThetaVerse: load data, organize assays, analyze and visualize.](fig/thetaverse-framework.png)

## What you can do

| Task | Capabilities |
| --- | --- |
| Organize data | Sample-by-feature `ThetaData`, sparse storage and multi-assay `MuThetaData` |
| Analyze communities | Diversity, ordination, differential abundance and group tests |
| Study function and genomes | Functional profiles, ARGs, CAZymes, MAGs and strain summaries |
| Query relational context | Typed entity/evidence queries, cascading subsets, namespaced project composition and lineage ancestors |
| Retain optional extensions | Existing longitudinal, strain and cross-cohort ML interfaces remain available outside first-paper core claims |
| Run upstream tools | Optional command adapters and resumable workflow recipes |
| Compare public genome catalogues | Global species-cluster overlap, explicit annotation coverage, gene prevalence and genomic functional enrichment |

Task aliases `tv.taxon`, `tv.function` and `tv.cazyme` coexist with the existing
`tv.taxonomy` and `tv.enzyme` APIs. `tv.vf`, `tv.bgc`, `tv.defense`, `tv.mge`,
`tv.catalogue` and `tv.metadata` expose scoped readers and analyses. Their
documented input support is not a claim of complete tool execution, biological
validation or coverage of the entire metagenomics field.

The first-paper core is taxon/function/MAG/ARG/MGE/CAZyme, integration,
statistics/plotting, two reference workflows and reproducibility. VF, BGC,
defense, strain, longitudinal, ML, agent, GPU and Web features are extensions.
No new model training or probabilistic ARG–MGE–host predictor is part of this
Framework-only plan. The planned main case concerns wastewater and receiving
waters; GCMeta is an interoperability case, with functional validation pending.

This working tree is under **local personal review**. No remote publication,
GitHub upload or server changes are authorized.

Browse the [full capability inventory](docs/usage/coverage.md) or
[execution guide](docs/usage/execution.md). External tools and databases are
installed separately.

## Installation

Use **Python 3.12** on Linux or macOS. From a checkout:

```bash
git clone https://github.com/PKU-EMBL/ThetaVerse.git
cd ThetaVerse
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -c constraints/python312-stable.txt -e '.[plot]'
```

Use `.[full]` for the complete scientific stack or `.[dev]` for development.
See [installation options](docs/install.md) and [environment setup](docs/usage/environments.md)
for extras, Pixi/conda, GPU support and platform compatibility.

## Quickstart

Run this example with the bundled synthetic data:

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy(seed=7)
tv.diversity.alpha_diversity(tdata, metric="shannon")
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
tv.pl.ordination(tdata, color="group")
```

For your own data, start with `tv.io.read_abundance_table()` or a
[tool-specific reader](docs/usage/io.md).
[Continue the walkthrough](docs/get_started/introduction.md).

<a id="moshpit-comparison-and-optional-execution"></a>

## Supplementary interface inventory and MOSHPIT comparison

<!-- BEGIN GENERATED CAPABILITY MATRIX -->

[Full comparison and validation](docs/usage/capability-matrix.md) ·
[CSV](docs/_static/capabilities/moshpit-comparison.csv) ·
[JSON](docs/_static/capabilities/moshpit-comparison.json)

<details>
<summary>View all 40 capabilities</summary>

Audited **2026-11-10** against MOSHPIT **2026.7.0** references and the published paper Methods.
Native functions, readers and optional adapters have different validation scopes;
adapter availability alone does not establish biological validation.

| Category | Capability | MOSHPIT | ThetaVerse |
| --- | --- | --- | --- |
| Data acquisition & preprocessing | SRA retrieval | q2-fondue ([fondue](https://moshpit.qiime2.org/en/stable/refs/plugins/fondue/)) | SRA Toolkit prefetch/fasterq-dump adapters and run-to-FASTQ recipe; live download not verified |
| Data acquisition & preprocessing | Read QC & trimming | fastp (q2-fastp) ([fastp](https://moshpit.qiime2.org/en/stable/refs/plugins/fastp/)) | fastp adapter for single/paired reads; HTML/JSON reports and content-verified resume |
| Data acquisition & preprocessing | Host read removal | Bowtie 2/samtools; human pangenome construction and filtering actions ([quality_control](https://moshpit.qiime2.org/en/stable/refs/plugins/quality-control/)) | Bowtie 2/samtools host-removal recipe with caller-supplied reference; SortMeRNA adapter for separate rRNA depletion |
| Data acquisition & preprocessing | Input interoperability | QIIME 2 semantic types and artifact formats ([artifact_types](https://moshpit.qiime2.org/en/stable/refs/artifacts/classes/)) | QZA BIOM-backed feature tables; BIOM/h5ad/Zarr/CAMI/HUMAnN/MetaPhlAn readers |
| Taxonomic profiling | Read-based classification | Kraken 2/Kaiju/Bracken; MetaPhlAn via optional HUMAnN plugin ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/), [humann](https://moshpit.qiime2.org/en/stable/chapters/tutorials/end-to-end-short/functional-profiling/)) | MetaPhlAn adapter and profile reader |
| Taxonomic profiling | MAG classification | Kraken 2 ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | GTDB-Tk adapter and reader |
| Taxonomic profiling | Database fetch and build | Kraken 2/Kaiju/eggNOG/DIAMOND database actions ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | Explicit SHA256-verified download; BLAST/DIAMOND database builders |
| Taxonomic profiling | Feature table operations | Filter/merge/group/relative-frequency actions ([features](https://moshpit.qiime2.org/en/stable/refs/plugins/feature-table/)) | Filter/collapse/aggregate/merge and scaling |
| Assembly and MAGs | Genome assembly | MEGAHIT/SPAdes ([assembly](https://moshpit.qiime2.org/en/stable/refs/plugins/assembly/)) | MEGAHIT/metaSPAdes adapters and assembly recipe |
| Assembly and MAGs | Read mapping and abundance | Bowtie 2/sorted alignments; abundance estimation ([assembly](https://moshpit.qiime2.org/en/stable/refs/plugins/assembly/), [mag](https://moshpit.qiime2.org/en/stable/refs/plugins/mag/)) | Bowtie 2/samtools/CoverM/Salmon; TPM aggregation |
| Assembly and MAGs | Contig binning | MetaBAT 2/SemiBin2 ([mag](https://moshpit.qiime2.org/en/stable/refs/plugins/mag/)) | MetaBAT 2/MaxBin 2 adapters; FASTA-bin interchange |
| Assembly and MAGs | Assembly and MAG QC | QUAST/BUSCO; CheckM via ecosystem ([assembly](https://moshpit.qiime2.org/en/stable/refs/plugins/assembly/), [mag](https://moshpit.qiime2.org/en/stable/refs/plugins/mag/), [ecosystem](https://moshpit.qiime2.org/en/stable/)) | QUAST/BUSCO/CheckM/CheckM2 adapters and quality readers |
| Assembly and MAGs | MAG chimerism and filtering | MAG filtering; GUNC via ecosystem ([mag](https://moshpit.qiime2.org/en/stable/refs/plugins/mag/), [ecosystem](https://moshpit.qiime2.org/en/stable/)) | GUNC adapter; completeness/contamination and MIMAG criteria |
| Assembly and MAGs | MAG dereplication and relatedness | Distance-based dereplication/sourmash; skani via ecosystem ([mag](https://moshpit.qiime2.org/en/stable/refs/plugins/mag/), [ecosystem](https://moshpit.qiime2.org/en/stable/)) | dRep dereplication; skani/pyFastANI ANI; pySylph sketching |
| Functional annotation | Read functional profiling | HUMAnN 3 via optional plugin ([humann](https://moshpit.qiime2.org/en/stable/chapters/tutorials/end-to-end-short/functional-profiling/)) | HUMAnN adapter and reader |
| Functional annotation | Gene and contig annotation | eggNOG/DIAMOND/HMMER ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | eggNOG-mapper; MMseqs2 reference search and clustering |
| Functional annotation | KEGG KO profiling | eggNOG-derived annotations ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | KofamScan adapter; KEGG hit/KO readers and profiles |
| Functional annotation | CAZymes | eggNOG-derived CAZyme annotations in the cocoa case (extract-annotations; max_evalue=0.0001); not a dbCAN ensemble claim ([paper_methods](https://doi.org/10.1016/j.xgen.2026.101366), [annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | dbCAN adapter, native HMM-domain reader and family summaries; CGC/substrate readers are separate components |
| Functional annotation | Virulence factor annotation | Not documented in audited core/plugin sources ([plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | VFDB result reader; caller-supplied reference search via BLAST/DIAMOND |
| Functional annotation | Gene prediction and profile annotation | Prodigal; HMMER ortholog search ([annotate](https://moshpit.qiime2.org/en/stable/refs/plugins/annotate/)) | Prodigal/pyrodigal/Prokka/Bakta; pyhmmer profile search (not a gene caller) |
| Differential and statistics | Differential abundance | DESeq2 via ecosystem; QIIME 2 composition methods ([ecosystem](https://moshpit.qiime2.org/en/stable/), [composition](https://library.qiime2.org/plugins/qiime2/q2-composition)) | Wilcoxon/t/Welch/Kruskal/CLR-GLM/NB-GLM/ZINB/hurdle/ANCOM/ANCOM-BC/DirMult |
| Differential and statistics | Group association tests | QIIME 2 diversity ecosystem ([diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity)) | PERMANOVA/ANOSIM/PERMDISP/Mantel/Procrustes |
| Differential and statistics | Longitudinal modelling | q2-longitudinal ecosystem; install compatibility is version-specific ([longitudinal](https://library.qiime2.org/plugins/qiime2/q2-longitudinal)) | LME/GLMM/nonlinear mixed/exposure screen |
| Differential and statistics | ML biomarkers | q2-sample-classifier ecosystem ([classifier](https://library.qiime2.org/plugins/qiime2/q2-sample-classifier)) | RF/LogReg/GBM/SVM and held-out cross-cohort validation |
| Viromics AMR and strains | Virus identification | q2-viromics optional ecosystem ([ecosystem](https://moshpit.qiime2.org/en/stable/)) | geNomad adapter and result reader |
| Viromics AMR and strains | Plasmid detection | Not documented in audited core/plugin sources ([plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | PlasmidFinder/geNomad adapters and readers |
| Viromics AMR and strains | AMR genes | AMRFinderPlus/RGI optional ecosystem ([ecosystem](https://moshpit.qiime2.org/en/stable/)) | ABRicate/AMRFinderPlus/RGI/DeepARG/fARGene/hAMRonization/ARGNorm adapters; report harmonization |
| Viromics AMR and strains | Strain-level analysis | Not documented in audited core/plugin sources ([plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | inStrain/StrainScan adapters and readers |
| Downstream and visualization | Diversity profiling | QIIME 2 diversity ecosystem/core metrics ([diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity)) | Alpha/beta metrics, phylogenetic metrics and rarefaction |
| Downstream and visualization | Ordination | QIIME 2 diversity/visualization ecosystem ([diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity)) | PCoA/PCA/NMDS/UMAP |
| Downstream and visualization | Phylogenetics | Phylogenetic diversity via QIIME 2 ecosystem; R ape claim not confirmed here ([diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity)) | IQ-TREE adapter; UniFrac/Faith PD/iTOL export |
| Downstream and visualization | Co-occurrence networks | Not documented in audited core/plugin sources ([plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | Spearman correlation networks with explicit thresholds |
| Downstream and visualization | Multi-cohort integration | Feature-table merge; no dedicated cross-cohort AUC documented here ([features](https://moshpit.qiime2.org/en/stable/refs/plugins/feature-table/), [plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | Merge, location/scale batch adjustment, held-out cross-cohort AUC |
| Downstream and visualization | Visualization | Interactive QIIME 2 visualizations and QC checkpoints ([workflows](https://moshpit.qiime2.org/en/stable/chapters/workflows/)) | Plotting functions, interactive backends and PlotSpec replay |
| Infrastructure | Data container | QIIME 2 artifacts/cache ([workflows](https://moshpit.qiime2.org/en/stable/chapters/workflows/)) | ThetaData/SparseThetaData/MuThetaData and AnnData/MuData interchange |
| Infrastructure | Parallelism and resume | Parsl-enabled action workflows and QIIME 2 cache ([workflows](https://moshpit.qiime2.org/en/stable/chapters/workflows/)) | Bounded parallel DAGs; content-verified resume; chunked matrix I/O |
| Infrastructure | Provenance | QIIME 2 provenance tracking; ecosystem replay ([ecosystem](https://moshpit.qiime2.org/en/stable/), [workflows](https://moshpit.qiime2.org/en/stable/chapters/workflows/)) | Per-operation and command provenance; execution manifests |
| Infrastructure | Deployment | QIIME 2/MOSHPIT distribution and optional plugins ([ecosystem](https://moshpit.qiime2.org/en/stable/)) | pip package; existing Pixi/conda environment; 14 optional workflow recipes |
| Infrastructure | Acceleration | Artifact cache; no numerical GPU parity claim in audited sources ([workflows](https://moshpit.qiime2.org/en/stable/chapters/workflows/)) | Optional Cython/CuPy numerical kernels; parity regression tests |
| Agent readiness | Agent interface | No dedicated agent interface documented in audited sources ([plugins](https://moshpit.qiime2.org/en/stable/refs/plugins/)) | Machine-readable capability/operation catalog and dry-run planning harness |

</details>

<!-- END GENERATED CAPABILITY MATRIX -->

## Project

[BSD-3-Clause license](LICENSE) · [Citation](CITATION.cff) ·
[Contributing](CONTRIBUTING.md) · [Issues](https://github.com/PKU-EMBL/ThetaVerse/issues) ·
[Security](SECURITY.md)

Please also cite the upstream tools used in your analysis.
