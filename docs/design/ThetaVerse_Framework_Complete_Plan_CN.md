# ThetaVerse Framework Complete Research and Implementation Plan

> **Scope positioning: Framework-only**
>
> This plan covers only unified data objects, relational semantics, reference
> workflows, analysis modules, interoperability, and provenance. **It does not
> include model training, probabilistic ARG–MGE–host prediction, or any new
> machine learning model.**

---

## 0. Project overview

### 0.1 Candidate paper titles

**iMeta target**

> **ThetaVerse: A relation-aware and provenance-preserving Python framework for unified metagenomic analysis**

**Genome Biology / Cell Genomics stretch target**

> **ThetaVerse establishes a metagenomics-native relational data framework for interoperable and reproducible analysis**

### 0.2 One-sentence positioning

> **ThetaVerse is a relation-aware, modular, and traceable Python framework for metagenomic data that connects upstream workflows, heterogeneous tool outputs, downstream statistical analysis, and grounded biological interpretation through unified data objects.**

### 0.3 Scope boundaries

ThetaVerse must not be described as:

- an all-in-one platform completing every task across metagenomics;
- a replacement for existing platforms or public data resources;
- a new assembler, binner, ARG annotation model, or host-prediction model;
- a software bundle whose novelty rests solely on supporting more tools;
- equating readers, adapters, or external tool invocations with biological
  methodological validation.

Long-term vision may be described as a relation-aware analysis framework for
metagenomics, while the scientific positioning of the paper should be a
metagenomics-native relational data and analysis framework.

### 0.4 Five core contributions

1. **ThetaSpec**: defines metagenomic entities, relations, evidence,
   measurement units, and database-version semantics;
2. **ThetaData / SparseThetaData / MuThetaData**: uniformly organizes taxonomy,
   function, MAG, ARG, MGE, and CAZyme layers;
3. **Two reference workflows**: read-based taxonomy/function and
   assembly–binning–MAG;
4. **Modular analysis suite**: from preprocessing and statistics to cross-layer
   relation queries and visualization;
5. **Reproducibility infrastructure**: versions, parameters, checksums, caching,
   fault recovery, containers, and result lineage.

---

# 1. What is the scientific problem?

## 1.1 Core pain points

### Pain point 1: Fragmented tool outputs

Tools such as MetaPhlAn, Kraken2/Bracken, HUMAnN, GTDB-Tk, CheckM2, GUNC, RGI,
AMRFinderPlus, geNomad, MOB-suite, and dbCAN emit TSV, CSV, BIOM, QZA, GFF,
FASTA, JSON, or database-specific formats.

A typical project must maintain sample abundance, taxonomy, contig FASTAs, gene
coordinates, MAG membership, ARG/MGE/CAZyme annotations, environmental metadata,
plus tool logs and parameters.

### Pain point 2: Multi-layer biological entity relations are easily lost

Conventional sample-by-feature tables cannot stably express:

~~~text
Sample → Assembly → Contig → Gene
Contig → MAG
MAG → Taxon
Gene → Function
Gene → ARG
ARG → MGE region
MGE/Contig → Candidate host MAG
~~~

These links commonly depend on string IDs and ad hoc TSV joins, leading to ID
mismatches, duplicates, dangling relations, and erroneous aggregations.

### Pain point 3: Evidence semantics are conflated

The following statements are not equivalent:

- ARG and MGE sit on the same contig;
- ARG and MGE were binned into the same MAG;
- ARG co-occurs in abundance with a candidate host across samples;
- an external tool predicted an MGE host;
- long reads or Hi-C provided physical linkage evidence.

ThetaVerse must preserve these distinct evidence types rather than collapsing
them into an unqualified "ARG–MGE–host association".

### Pain point 4: Measurement units and database versions lack enforcement

Read counts, coverage, TPM, CPM, relative abundance, and presence/absence are
frequently mixed. Every feature and relation therefore requires recording
measurement type, unit, tool/version, database/version, parameters, checksum,
evidence type, and provenance.

### Pain point 5: Runnable workflows do not guarantee reusable results

ThetaVerse must answer all five questions at once:

1. whether the workflow ran successfully;
2. whether outputs entered unified objects losslessly;
3. whether entity relations remain valid;
4. whether any result traces back to raw files, parameters, and database
   versions;
5. whether the analysis can be replayed in a fresh environment.

## 1.2 Core scientific question

> **How can we build a metagenomics-native, relation-aware, and traceable data and analysis framework so that `sample–contig–MAG–gene–function–MGE` outputs from heterogeneous tools can be uniformly represented, validated, jointly analyzed, and fully replayed?**

## 1.3 Research hypotheses

- **H1:** Unified semantic objects can represent heterogeneous metagenomic tool
  outputs without silent loss.
- **H2:** Explicit entity–relation structures outperform loose multi-table joins
  for cross-layer queries, subsetting, merging, and cross-cohort analysis.
- **H3:** Standardized adapters preserve underlying tool outputs faithfully while
  reducing manual curation overhead.
- **H4:** Relation-level provenance enables tracing conclusions back to
  samples, MAGs, contigs, genes, tools, and database versions.

## 1.4 Boundaries against existing capability categories

| Capability category | Primary evidence | Relation to ThetaVerse |
| --- | --- | --- |
| AnnData / MuData | Generic single-modal / multimodal containers | Data-object baseline; ThetaVerse adds metagenomic entities, relations, and evidence |
| External artifact formats | Public archive/schema specifications and round-trip tests | Format interoperability boundary; does not claim to replicate external framework runtimes |
| Public data resources | Official metadata, memberships, and version records | Data inputs and cases; does not compare database scale |
| Statistical implementations | Fixed inputs, preset tolerances, and independent reference outputs | Numerical correctness verification; does not claim algorithmic originality |
| Workflow execution | Direct CLI, pinned reference workflows, and resource logs | Parameter and output fidelity verification; does not claim to replace upstream platforms |

---

# 2. Data collection and curation

## 2.1 Guiding principles

ThetaVerse Framework **does not train models**; accordingly, this section defines
a systematic validation and benchmark corpus rather than train/validation/test
splits.

| Tier | Data | Purpose |
| --- | --- | --- |
| G0 | Golden I/O fixtures | Readers, schemas, round-trips, malformed inputs |
| G1 | Numerical correctness data | Diversity, ordination, statistics, DA |
| G2 | CAMI / simulated ground truth | Taxonomy, assembly, binning, workflow fidelity |
| G3 | Mock communities | Sequencing error, strain confusion, low-abundance recovery |
| G4 | Performance synthetic data | Sparse matrices, relation tables, out-of-core, queries |
| G5 | Real environments and public resources | Scientific case studies, interoperability, cross-biome reuse |

## 2.2 G0: Golden I/O fixtures

Formally covers BIOM, QZA, MetaPhlAn, Kraken2/Bracken, HUMAnN, GTDB-Tk, CheckM2,
GUNC, RGI, AMRFinderPlus, geNomad, MOB-suite, dbCAN, h5ad, h5mu, Zarr, and
GCMeta.

Each fixture contains:

~~~text
raw_input/
expected_matrix/
expected_entities.parquet
expected_relations.parquet
expected_metadata.yaml
expected_loss_report.json
checksums.tsv
~~~

Tests IDs, ordering, shapes, sparse storage types, taxonomy hierarchies, units,
missing values, database versions, provenance, and unconvertible fields.

No field may be silently dropped; any field that cannot be converted losslessly
must enter a machine-readable `loss_report`.

## 2.3 G1: Numerical correctness data

Validates:

- richness, Shannon, Simpson, Faith's PD;
- Bray–Curtis, Jaccard, weighted/unweighted UniFrac;
- PCA, PCoA, NMDS;
- PERMANOVA, ANOSIM, PERMDISP, Mantel, Procrustes;
- Wilcoxon, t/Welch, Kruskal, CLR-GLM, ANCOM/ANCOM-BC;
- pathway enrichment and taxonomy/function aggregation.

Reference implementations include `scikit-bio`, `vegan`, and official method
implementations; external artifact formats are verified separately against
published specifications.

## 2.4 G2: CAMI and simulated ground truth

CAMI validates both the read-based taxonomy/function workflow and the
assembly–binning–MAG workflow. Select at least three scenarios spanning distinct
complexities or strain similarities, retaining raw reads, reference genomes,
gold-standard assemblies, taxonomy/binning truth, manifests, database snapshots,
and expected metrics.

Underlying tool accuracy, wrapper parameter fidelity, parser fidelity, and
object organization correctness must be kept distinct.

## 2.5 G3: Mock communities

Select at least two mock communities composed of known strains and reference
genomes to evaluate sequencing error, strain ambiguity, plasmid copy number,
low-abundance recovery, read length, and short- vs. long-read differences.

Mock communities are used exclusively for independent validation, never for
training.

## 2.6 G4: Performance datasets

Construct:

- \(10^3 \times 10^4\);
- \(10^4 \times 5 \times 10^4\);
- \(10^5 \times 10^5\) highly sparse matrices;
- 1, 3, and 6 modalities;
- `gene–contig–MAG–MGE` relations at varying densities.

Benchmark read/write, subset, aggregate, merge, sample alignment, relation
joins, `MAG × ARG` queries, and backed/Zarr modes.

ThetaVerse is not required to beat AnnData/MuData on every task; only genuine
advantage regimes are claimed.

## 2.7 G5: Real cohorts and public resources

For the main case, select an urban water-system cohort with at least 30 samples
and complete metadata:

~~~text
WWTP influent
→ activated sludge / biological treatment
→ effluent
→ receiving river
→ downstream water body
~~~

Retain location, treatment stage, time/season, batch/platform, environmental
variables, raw accessions, and sample covariates.

External cases:

- GCMeta: import MAG catalogues, metadata, and functional outputs;
- MGnify: independent-cohort or cross-biome reproduction;
- Optional long-read/Hi-C: demonstration of relational evidence tiers.

## 2.8 Benchmark directory layout

~~~text
benchmark/
├── manifest.tsv
├── raw/
├── fixtures/
├── references/
│   ├── genomes/
│   ├── databases/
│   └── checksums/
├── truth/
│   ├── entities.parquet
│   ├── relations.parquet
│   └── expected_metrics.tsv
├── standardized/
├── outputs/
├── metrics/
└── provenance/
~~~

`manifest.tsv` includes at minimum `sample_id`, `study_accession`, `biome`,
`assay`, `platform`, `read_type`, `truth_type`, `license`, `raw_checksum`,
`database_snapshot`, and `workflow_profile`.

---

# 3. Framework core architecture

## 3.1 Overall architecture

~~~mermaid
flowchart TD
    A["FASTQ, tool outputs, public catalogues"] --> B["Reference workflows and I/O adapters"]
    B --> C["ThetaSpec validation and semantic reconciliation"]
    C --> D["ThetaData / SparseThetaData / MuThetaData"]
    D --> E["Entity, Relation, Evidence, and Provenance"]
    D --> F["Taxon, Function, MAG, ARG, MGE, CAZyme"]
    E --> G["Cross-layer queries, statistics, and visualization"]
    F --> G
    G --> H["Open exports, reports, and replayable outputs"]
~~~

### Layered design

~~~text
Layer 6  Applications
Layer 5  Analysis modules
Layer 4  Relational query layer
Layer 3  Semantic data layer
Layer 2  I/O and interoperability
Layer 1  Reference workflows
Layer 0  Execution and provenance
~~~

## 3.2 ThetaSpec

ThetaSpec is the primary contribution of the paper. Rather than a new closed
file format, it is a semantic contract specifying entity types, relation types,
fields, measurement units, ontologies, database versions, evidence, provenance,
subset/merge/serialization behavior, and schema migrations.

## 3.3 Core objects

### ThetaData

~~~python
ThetaData(
    X,
    obs,
    var,
    layers,
    entity_type,
    measurement_type,
    unit,
    schema_version,
)
~~~

Preserves internal/external IDs, ontologies/databases, versions, measurement
units, missing-value semantics, tool/version, and normalization history.

### SparseThetaData

- CSR/CSC sparse storage;
- avoids implicit densification;
- chunked/backed I/O;
- API-consistent with `ThetaData`;
- preserves metadata and relations after subset/aggregate.

### MuThetaData

~~~python
MuThetaData(
    modalities={
        "taxon": taxon_data,
        "function": function_data,
        "mag": mag_data,
        "arg": arg_data,
        "mge": mge_data,
        "cazyme": cazyme_data,
    },
    entities=EntityStore,
    relations=RelationStore,
    evidence=EvidenceStore,
    provenance=ProvenanceGraph,
    schema_version="1.0",
)
~~~

Interoperates with `MuData` via composition rather than deep inheritance.

## 3.4 Entity model

| Entity | Description | Key fields |
| --- | --- | --- |
| Sample | Biological sample | `sample_id`, metadata, batch, biome |
| Assembly | Single-sample or co-assembly | `assembly_id`, strategy, tool/version |
| Contig | Assembled sequence | `sequence_id`, length, `assembly_id` |
| GeneLocus | Gene interval on contig | `start`, `end`, `strand`, `contig_id` |
| MAG | Binning result | completeness, contamination, taxonomy |
| TaxonConcept | Taxonomic concept | taxonomy ID, rank, database/version |
| FunctionConcept | KO / pathway / family | accession, ontology, version |
| ARGLocus | ARG genomic interval | coordinate, ARG concept, score |
| ARGConcept | ARG database concept | allele / family / mechanism / drug class |
| MGERegion | MGE genomic region | coordinate, MGE type, source tool |
| MGEType | MGE category | plasmid / phage / integron / ICE / IME |
| CAZymeLocus | CAZyme genomic interval | family / subfamily / CGC |
| HostCandidate | External-tool host candidate | host ID, source tool, score |

## 3.5 RelationStore

~~~text
source_type
source_id
relation_type
target_type
target_id
sample_id
assembly_id
scope
evidence_id
relation_status
original_score
score_type
source_tool
provenance_id
~~~

Relations include `Sample contains Contig`, `Contig binned_into MAG`,
`Gene located_on Contig`, `MAG classified_as Taxon`,
`Gene annotated_as Function/ARG`, `MGERegion located_on Contig`,
`ARG overlaps MGERegion`, `MGE predicted_host MAG/Taxon`, and
`Relation supported_by Evidence`.

`relation_status` distinguishes `observed`, `imported_prediction`,
`inferred_membership`, `mapped`, `conflicting`, and `unknown`. ThetaVerse
never converts these statuses into an unvalidated unified probability.

## 3.6 EvidenceStore and ProvenanceGraph

`EvidenceStore` records `evidence_type`, `assay`, `tool/version`,
`database/version`, parameter/input/output hashes, coordinates, and original
scores. An unperformed assay is recorded as `missing`, never `negative`.

`ProvenanceGraph` supports tracing:

~~~text
Result/Figure
→ analysis operation
→ object version
→ standardized artifact
→ upstream tool output
→ raw input
~~~

Exported using Workflow Run RO-Crate or a compatible standard.

## 3.7 Open storage

~~~text
project.thetaverse/
├── manifest.yaml
├── data/*.zarr
├── entities/*.parquet
├── relations/*.parquet
├── evidence/evidence.parquet
├── provenance/ro-crate-metadata.json
└── reports/
~~~

Zarr/h5ad/h5mu store matrices, Parquet stores entities and relations, and
DuckDB/Polars support lazy queries.

## 3.8 Mandatory ThetaSpec constraints

1. Entity IDs are unique;
2. Relation `source` and `target` must exist;
3. Coordinates must not exceed contig bounds;
4. Annotations must record database/version;
5. Measurement units must be explicit;
6. Per-sample assembly and co-assembly must be distinguished;
7. Relations update via cascade on subset;
8. Merges preserve conflicts;
9. Predictions retain original tool, score, and evidence;
10. Lossy steps emit a `loss_report`;
11. Database upgrades generate new lineage;
12. Predictions must not silently become `observed`;
13. Abundance conversions are traceable;
14. Schema migrations are testable and rollbackable.

## 3.9 Functional modules

| Module | Core functionality | Role in manuscript |
| --- | --- | --- |
| `core` | Objects, schema, entities, relations, evidence, provenance | Core innovation |
| `io` | Readers/writers/harmonizers | Core support |
| `workflow` | Reference workflows, cache/resume | Core |
| `taxon` | Hierarchy, aggregation, diversity, DA | Formal module |
| `function` | KO/pathway, enrichment, attribution | Formal module |
| `mag` | QC, filtering, taxonomy, abundance | Formal module |
| `arg` | Annotation harmonization, mechanism/drug class | Formal module |
| `mge` | Plasmid/phage/integron/ICE curation | Formal module |
| `cazyme` | Family/subfamily/CGC/MAG profile | Formal module |
| `integrate` | Relation queries, cross-layer aggregation, environmental association | Flagship module |
| `stats` | Diversity, ordination, group tests, DA | Formal module |
| `plotting` | Composition, ordination, context, graphs | Output layer |

VF, BGC, defense, strain, longitudinal, cross-cohort ML, agent interfaces,
GPU, eukMAG, and Web platforms are excluded from first-paper core claims.

## 3.10 Two reference workflows

### Workflow A: read-based

~~~text
Manifest → FASTQ validation → fastp → host removal
→ MetaPhlAn → HUMAnN → ThetaData
→ sample alignment → MuThetaData → analysis
~~~

MetaPhlAn + HUMAnN form the reference profile; Kraken2/Bracken serve as
adapters.

### Workflow B: genome-resolved

~~~text
FASTQ → QC/host removal → MEGAHIT → mapping/coverage
→ MetaBAT2/MaxBin2/CONCOCT → DAS Tool
→ CheckM2/GUNC → GTDB-Tk → Prodigal
→ ARG/MGE/CAZyme annotation
→ entity/relation construction → MuThetaData
~~~

Formal annotation paths: AMRFinderPlus/RGI, geNomad/MOB-suite, dbCAN, plus
selected HUMAnN/eggNOG/KOfamScan paths.

ThetaVerse does not rewrite assemblers or binners; it handles containerized
execution, typed I/O, standardization, relations, provenance, cache/resume,
and downstream analysis.

## 3.11 Execution and caching

~~~text
typed input
→ tool + container digest + database digest + parameters
→ typed output
→ parser
→ ThetaSpec validation
→ provenance record
~~~

Cache key:

~~~text
hash(input_checksum + tool_version + parameter_hash
     + database_hash + schema_version)
~~~

Supports at minimum local execution, Docker/Apptainer, Slurm,
checkpoint/resume, cache integrity, exact replay, and current-database replay.

## 3.12 Recommended package layout

~~~text
thetaverse/
├── core/
├── io/
├── workflow/
├── taxon/
├── function/
├── mag/
├── arg/
├── mge/
├── cazyme/
├── integrate/
├── stats/
├── plotting/
├── benchmark/
├── datasets/
└── cli/
~~~

## 3.13 Inputs and outputs

Inputs include FASTQ, outputs from mature tools, h5ad/h5mu/BIOM/Zarr, and
public catalogues.

Outputs include `ThetaData`/`SparseThetaData`/`MuThetaData`, open project
bundles, TSV/CSV/Parquet, h5ad/h5mu/Zarr, figures, PlotSpec, RO-Crate,
analysis reports, and a machine-readable capability catalogue.

---

# 4. Framework evaluation

## 4.1 Evaluation overview

| Experiment | Core question | Baseline / Reference |
| --- | --- | --- |
| E1 Schema competence | Can entities, relations, evidence, and versions be represented accurately? | AnnData, MuData, BIOM, external artifact formats, TreeSummarizedExpression |
| E2 I/O round-trip | Are import, export, and reload lossless? | Native tool outputs / readers |
| E3 Numerical correctness | Are statistical outputs accurate? | `scikit-bio`, `vegan`, and official method implementations |
| E4 Workflow fidelity | Do adapters execute underlying tools faithfully? | Direct CLI, independent fixed reference workflow |
| E5 CAMI evaluation | How do reference workflows perform on ground truth? | OPAL, AMBER, direct CLI |
| E6 Scalability | Do large matrices and relation queries scale? | AnnData/MuData, Polars, DuckDB/Arrow |
| E7 Provenance / replay | Are results traceable and replayable? | External provenance standards, Workflow Run RO-Crate |
| E8 Fault recovery | Are caching, recovery, and database drift handled properly? | Failure injection |
| E9 Usability | Can non-developers complete analyses independently? | Clean-environment user testing |

## 4.2 E1: Schema competence questions

Must answer:

1. Can sample-level ARG results trace back to locus, contig, MAG, and database
   concept?
2. Can multiple annotations on the same locus be stored with conflicts
   preserved?
3. After subsetting samples or MAGs, do relations remain intact?
4. When merging two cohorts, are database versions and abundance units
   validated?
5. Can `MAG × ARG` or `MAG × function` queries run without materializing huge
   dense tensors?
6. Can same-contig, same-MAG, co-abundance, and external host predictions be
   distinguished?
7. Can any figure trace back to raw inputs and database versions?

All predefined competence questions must pass, with zero unreported dangling
relations.

## 4.3 E2: Round-trip fidelity

~~~text
native format
→ ThetaVerse
→ standardized export
→ ThetaVerse reload
~~~

Metrics:

- ID/order/shape preservation;
- sparse storage type;
- numerical error;
- metadata completeness;
- taxonomy hierarchy;
- measurement unit;
- database/version;
- provenance;
- loss-report completeness.

Pass criteria:

- 100% preservation of representable fields;
- numerical error within preset floating-point tolerance;
- 100% of unrepresentable fields recorded in `loss_report`;
- zero silent loss.

## 4.4 E3: Numerical correctness

Proposed internal thresholds:

- scalar/matrix error \(\le 10^{-8}\);
- distance-matrix correlation near 1;
- ordination Procrustes \(R^2 \ge 0.999\);
- permutation P-values within expected Monte Carlo bounds;
- DA simulations reporting FDR, power, and effect-size bias;
- agreement with reference implementations under matched filtering, database,
  and normalization settings.

## 4.5 E4: Workflow fidelity

Compare under identical inputs, parameters, versions, and databases:

1. Direct CLI;
2. ThetaVerse adapters / reference workflows;
3. An independent pinned reference workflow using the same underlying tools.

Check parameter forwarding, database versions, deterministic checksums,
stochastic semantic equivalence, wrapper overhead, failing samples, resource
overruns, and parser semantics.

Underlying tool accuracy must not be framed as a novel algorithmic advantage of
ThetaVerse itself.

## 4.6 E5: CAMI truth-based evaluation

### Read-based taxonomy

- precision, recall, F1;
- L1 error;
- weighted/unweighted UniFrac;
- false-positive taxa.

### Assembly/MAG

- genome fraction;
- misassemblies;
- completeness;
- purity/contamination;
- ARI;
- HQ/MQ MAG counts.

CAMI's central role is to prove that reference workflows execute, wrappers are
faithful, and unified objects store analytical outputs accurately.

## 4.7 E6: Performance and scalability

Benchmark read/write, filter/subset, aggregate, merge, relation joins, sample
alignment, `MAG × ARG` queries, and backed statistics.

Metrics:

- wall time;
- peak RSS;
- disk size;
- throughput;
- query latency;
- scaling exponent;
- bootstrap 95% confidence intervals.

Must verify:

- no unintended densification;
- backed and in-memory outputs agree;
- largest scales avoid unreasonable OOM caused by object design;
- tasks that are faster, slower, or tied are all reported honestly.

## 4.8 E7–E8: Provenance, replay, and fault recovery

Execution environments:

- local;
- container;
- Slurm/HPC.

Fault injection:

- interruptions at 25%, 50%, and 75% progress;
- deliberately corrupted caches;
- changing a single parameter;
- changing database version;
- changing `schema_version`.

Pass criteria:

- 100% detection of corrupted caches;
- stale caches never reused;
- valid completed steps resume cleanly;
- database changes produce new lineage;
- deterministic steps hash identically;
- any main figure traces back to sample/MAG/contig/gene, tool, parameters, and
  database.

## 4.9 E9: External usability

Invite at least 2–3 non-core developers in clean environments to complete:

1. read-based tutorial;
2. assembly/MAG tutorial;
3. external-output import and downstream statistics tutorial.

Record installation success rate, completion rate, elapsed time, help
requests, output parity, and error types.

## 4.10 Maturity levels

| Level | Definition |
| --- | --- |
| L0 Planned | Design or issue only |
| L1 Import | Reads and standardizes external outputs |
| L2 Adapter | Invokes external tools and passes smoke tests |
| L3 Validated | Equivalence-validated against direct CLI / reference implementations |
| L4 Reference | End-to-end validation on public data with provenance, tutorials, and cases |

The main text and abstract describe only L3–L4 as formally supported; L1–L2
belongs in the Supplement capability inventory.

---

# 5. Real-data questions and scientific narrative

## 5.1 Recommended primary story

> **Across urban wastewater treatment and receiving waters, do total ARG abundance, ARGs physically colocalized with MGEs, and ARGs linked to hosts via contig/MAG relations exhibit distinct environmental dynamics?**

This question exercises assembly/MAGs, taxonomy, ARGs, MGEs, CAZyme/function,
relations, evidence, environmental metadata, and provenance together.

## 5.2 Testable hypotheses

### H1: Total ARGs are not equivalent to ARGs with MGE evidence

Wastewater treatment may reduce total ARG abundance without proportionally
reducing ARGs colocalized with MGE regions.

### H2: Different evidence tiers produce different risk rankings

Abundance, same-contig, same-MAG, and imported host predictions can yield
different high-priority subsets.

### H3: A small set of host lineages sustains the ARG/MGE reservoir

A small number of high-quality MAGs may persistently carry multiple ARGs or
MGEs across treatment stages, with phrasing bounded strictly by evidence type.

### H4: Host functions may explain environmental persistence

Whether hosts carrying high-priority ARG/MGE links harbor specific CAZymes,
carbon-utilization, or environmental-adaptation functions serves as an
ecological interpretation hypothesis.

## 5.3 Analytical workflow

~~~text
Raw reads
→ QC/host removal
→ assembly/read mapping/binning
→ MAG QC/taxonomy/abundance
→ gene calling
→ ARG/MGE/CAZyme/function annotation
→ entity/relation/evidence construction
→ sample-level and MAG-level statistics
→ treatment-stage comparison
→ independent-cohort validation
~~~

Concrete steps:

1. Build sample manifest and environmental metadata;
2. Complete read-based taxonomy/function;
3. Complete assembly, binning, and MAG QC;
4. Construct `gene–contig–MAG–sample` relations;
5. Import and harmonize ARG, MGE, and CAZyme annotations;
6. Separate same-contig, same-MAG, co-abundance, and imported host predictions;
7. Compare influent, treatment, effluent, and receiving waters;
8. Analyze taxonomy and functions of MAGs carrying high-priority relations;
9. Run sensitivity analyses across MAG quality, database versions, and
   relation statuses;
10. Replicate main findings in independent cohorts or public datasets.

## 5.4 Statistical design

- Use `Sample` as the primary statistical unit to avoid gene/locus
  pseudoreplication;
- Control for depth, season, site, batch, and treatment stage;
- Apply BH-FDR for multiple testing;
- Use appropriate transformations and models for compositional data;
- Check co-assembly effects on independence;
- Include non-mobile housekeeping genes as negative controls;
- Include randomized relations as network/enrichment negative controls;
- Report effect sizes and confidence intervals.

## 5.5 Narrative layers

### Framework layer

One object structure handles read-based, MAG-based, ARG, MGE, and functional
analyses with full result traceability.

### Data-model layer

Traditional abundance tables cannot distinguish co-occurrence, colocalization,
bin membership, and external predictions; ThetaSpec preserves those distinctions.

### Biological layer

Identify which ARG/MGE/host/function relations shift across treatment stages or
anthropogenic gradients and replicate them in independent datasets.

## 5.6 Prohibited overstatements

- co-occurrence ≠ co-location;
- same MAG ≠ confirmed host;
- predicted host ≠ experimentally confirmed host;
- MGE association ≠ demonstrated mobility;
- environmental association ≠ horizontal transfer.

## 5.7 GCMeta interoperability case

Target API:

~~~python
tv.io.read_gcmeta_catalogue(...)
tv.catalogue.compare_biomes(...)
tv.catalogue.core_prevalent_genes(...)
tv.catalogue.functional_enrichment(...)
~~~

Complete imports across at least five biomes, shared/unique MAGs,
core/prevalent genes, KEGG/ARG/CAZyme distributions, taxonomy-linked enrichment,
and one cross-module joint analysis impossible through the web portal alone.

This case demonstrates interoperability and programmatic analysis without
claiming to replicate the GCMeta data resource.

---

# 6. Potential applications

## 6.1 Near-term applications

| Application | Users | Primary outputs |
| --- | --- | --- |
| Standard metagenomic project analysis | Bioinformatics researchers | Replayable project bundles, reports, figures |
| Joint read/MAG analysis | Microbiome researchers | Unified taxonomy/function/MAG objects |
| ARG/MGE/CAZyme analysis | Environmental & One Health researchers | Profiles and genomic context |
| Software benchmarking | Method developers | CAMI evaluations, unified metrics, provenance |
| Public resource reanalysis | Database users | Programmatic GCMeta/MGnify analyses |
| Database-update auditing | Long-running projects | Database drift and conclusion-shift reports |

## 6.2 Medium-term applications

- One Health ARG/MGE surveillance;
- Wastewater treatment and receiving-environment risk prioritization;
- Cross-cohort, cross-biome meta-analysis;
- Extreme-environment functional gene and host ecology;
- Joint analysis of public databases and local cohorts;
- Community ecosystem of new readers, adapters, and plugins;
- Reproducible internal team data-asset management;
- Teaching and standardized bioinformatics curricula.

## 6.3 Long-term applications

- ThetaVerse Atlas;
- AI-ready `sample–MAG–gene–function` relational datasets;
- Microbial function and host-relation benchmarks;
- Long-read, Hi-C, virome, and eukMAG extensions;
- Metagenomic data-exchange and evidence-representation standards;
- Trusted data backend for automated analysis or metagenomic agents.

Not all long-term applications belong in the first paper.

---

# 7. Manuscript structure

## Introduction

1. Rich tool ecosystem, yet outputs and data layers remain fragmented;
2. Workflows, generic containers, and databases solve distinct slices;
3. Metagenomics-native relational semantics, cross-tool exchange, and
   relation-level provenance remain missing;
4. Introduce ThetaVerse and its five contributions.

## Results

1. ThetaVerse architecture and scope;
2. ThetaSpec and relational data objects;
3. Reference workflows standardize read- and genome-resolved outputs;
4. Interoperability and numerical correctness;
5. Scalability, provenance, and fault recovery;
6. Environmental multi-layer case study;
7. GCMeta interoperability (movable to Supplement for iMeta).

## Discussion

- Complementarity with existing platforms and public data resources;
- Why ThetaVerse is not a thin wrapper around AnnData/MuData;
- Distinction among readers, adapters, and biological validation;
- Short-read and prokaryote-centered limitations;
- Database dependencies, licensing, and compute requirements;
- Long-read, Hi-C, virome, eukMAG, and plugin ecosystem.

---

# 8. Main figures and Supplement

## Main figures

| Figure | Contents |
| --- | --- |
| Figure 1 | Pain points, three entry paths, layered architecture, module boundaries |
| Figure 2 | ThetaSpec entity–relation–evidence model |
| Figure 3 | Two workflows, typed tasks, provenance, and CAMI |
| Figure 4 | Round-trip, numerical parity, scaling, relation queries, resume |
| Figure 5 | Wastewater–receiving-water ARG/MGE/MAG/function case study |
| Figure 6 | Multi-biome GCMeta interoperability (Supplement option for iMeta) |

## Supplement

- Full capability matrix with `native`/`reader`/`adapter`/`recipe` tags;
- L0–L4 maturity standings;
- Tools, databases, versions, licenses, and citations;
- ThetaSpec field dictionary;
- Relation and evidence types;
- Complete round-trip, statistics, CAMI, performance, and fault-recovery results;
- Golden fixtures, manifests, checksums, and reproduction commands.

---

# 9. Development roadmap

## Phase 0: Scope freeze

- Freeze first-paper core modules;
- Label extra capabilities as extensions;
- Define L0–L4;
- Freeze manuscript claims and baselines.

## Phase 1: ThetaSpec 1.0

- Entity/relation/evidence schemas;
- Unit/database/provenance schemas;
- Validators;
- Migrations;
- Conformance tests.

## Phase 2: Unified objects

- ThetaData API;
- SparseThetaData backed mode;
- MuThetaData relations/evidence/provenance;
- h5ad/h5mu/Zarr/Parquet;
- Relation-aware subset/merge;
- Loss reports.

## Phase 3: I/O and formal modules

- Core readers;
- taxon/function/MAG/ARG/MGE/CAZyme;
- integrate/stats/plotting;
- Golden fixtures;
- Numerical regression tests.

## Phase 4: Reference workflows

- Read-based;
- Genome-resolved;
- Typed tasks;
- Container/database registries;
- Cache/resume;
- Provenance export.

## Phase 5: Benchmarks

- Round-trip;
- Numerical correctness;
- CAMI;
- Runtime/RAM/disk;
- Relation queries;
- Local/container/HPC replay;
- Failure injection;
- External usability.

## Phase 6: Case studies and manuscript

- Wastewater/receiving-water cohort;
- GCMeta interoperability;
- Figures and tables;
- Tutorials;
- Tagged release, DOI, submission package.

---

# 10. iMeta submission gates

> Status update 2026-11-26. ThetaSpec 1.0 is frozen; see
> `docs/developer/thetaspec-freeze-decision.md`. Final freeze of the public API
> still awaits owner confirmation, so the original checklist below is retained
> without treating the schema freeze as full completion of submission gates.

- [ ] ThetaSpec 1.0 and API frozen;
- [ ] ThetaData / SparseThetaData / MuThetaData stabilized;
- [ ] EntityStore / RelationStore / EvidenceStore complete;
- [ ] Core readers pass round-trip checks;
- [ ] Six core domains reach L3;
- [ ] Both workflows reach L4;
- [ ] CAMI and mock validations complete;
- [ ] Numerical correctness meets thresholds;
- [ ] Performance benchmarks reproducible;
- [ ] Local/container/HPC replay complete;
- [ ] Cache/resume/failure injection pass;
- [ ] Real environmental case study complete;
- [ ] GCMeta interoperability complete;
- [ ] 2–3 external users complete tutorials;
- [ ] Installable via package index / conda / container;
- [ ] DOI, CITATION, docs, and benchmarks open.

---

# 11. Criteria for higher-tier journals

## Genome Biology

- ThetaSpec established as a formal, public, versioned specification;
- Conformance suite usable by third-party implementations;
- Adoption by at least two external tools or teams;
- Python/R or cross-language exchange;
- Clear advantage on large-scale relation queries;
- Multi-ecosystem case studies;
- API/schema migration and governance;
- Demonstrated problems solved by relational objects that multi-table joins
  cannot easily handle.

## Cell Genomics

- Emphasize the genome-resolved workflow atop the criteria above;
- Multi-scenario validation across CAMI, mocks, and environmental cohorts;
- Clear added value in relational data and cohort analysis;
- End-to-end genome-to-function closure.

## Currently not recommended

- *Nature Methods*: Framework-only lacks a novel general-purpose inference
  algorithm;
- *Nature Biotechnology*: Requires long-term community adoption and de facto
  standard status;
- *NAR Database Issue*: Unless paired with a continuously updated Atlas,
  Web/API, and long-term releases.

---

# 12. Final deliverables

## Software

- Stable release;
- ThetaSpec 1.0;
- Python API and CLI;
- Two reference workflows;
- Containers and locked environments;
- Notebooks;
- Plugin template.

## Data

- Golden fixtures;
- Benchmark manifests;
- CAMI/mock outputs;
- Performance datasets;
- Wastewater standardized objects;
- GCMeta interoperability objects.

## Documentation

- Installation;
- First analysis;
- Read-based tutorial;
- Genome-resolved tutorial;
- I/O guide;
- ThetaSpec reference;
- Relation/evidence guide;
- Reproducibility guide;
- Capability maturity matrix.

## Manuscript

- Main text;
- 5–6 main figures;
- Supplementary Methods/Tables/Figures;
- Data and Code Availability;
- Graphical abstract;
- Reproduction scripts and archived release.

---

# 13. Summary narrative

Metagenomic research already has a rich ecosystem of profiling, assembly,
binning, and annotation tools, yet their outputs remain fragmented across data
layers, file formats, and database semantics—limiting cross-tool exchange, joint
statistics, and result replay. ThetaVerse introduces ThetaSpec, a
metagenomics-native relational semantic specification, and organizes `sample`,
`contig`, `gene`, `MAG`, `ARG`, `MGE`, `CAZyme`, and `function` data uniformly
through `ThetaData`, `SparseThetaData`, and `MuThetaData`. The framework
provides two resumable reference workflows, modular analyses, open storage,
cross-tool I/O, and relation-level provenance, systematically evaluated through
CAMI, mock communities, numerical parity, scaling, fault recovery, and real
environmental cohorts. ThetaVerse aims not to replace specialized tools, but to
provide an exchangeable, traceable, and extensible data and analysis foundation
for metagenomics.

> **ThetaVerse records not only "how much of a feature is present", but also "what entity it is, where it sits, what it relates to, which evidence supports it, which tool and database version produced it, and whether the conclusion can be fully replayed".**
