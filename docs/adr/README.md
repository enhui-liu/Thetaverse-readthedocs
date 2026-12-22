# Architecture Decision Records

Each ADR records one decision that shaped ThetaVerse: what the situation was,
what was decided, and what it cost. They are written to be read later by
someone deciding whether a constraint still applies.

| ADR | Decision |
| --- | --- |
| [0001](0001-src-layout-and-naming.md) | `src/` layout, one canonical name at every layer, and the legacy-name migration |
| [0002](0002-namespaces-and-lazy-imports.md) | The `io`/`pp`/`tl`/`pl`/`workflows`/`core` namespaces, lazy imports, and optional-dependency extras |
| [0003](0003-external-tool-runner.md) | One `ToolRunner` execution layer for all external executables; never `shell=True` |
| [0004](0004-database-discovery.md) | Reference databases stay outside the wheel and are discovered at runtime |
| [0005](0005-data-model.md) | `ThetaData` and `MuThetaData` as the unified data model |
| [0006](0006-analysis-extensions.md) | Enrichment, multi-cohort integration, machine learning, reporting |
| [0007](0007-documentation-stack.md) | Documentation stack — Sphinx, MyST-NB, sphinx-book-theme |
| [0008](0008-anndata-bridge.md) | AnnData / MuData bridge, dual-accept `pp`/`tl`, and cross-assay operators |
| [0009](0009-foundation-contracts.md) | Ontology, result keys, getters, settings UX, provenance gate |
| [0010](0010-registry-and-domain-extensions.md) | Reader/runner registry, CoDA/phylo/project APIs, BIOM |
| [0011](0011-thetadata-muthetadata.md) | `ThetaData` / `MuThetaData` (AnnData / MuData analog) |
| [0012](0012-docs-ia-and-module-names.md) | User guide / tutorials / API split; topic filenames; `thetadata.py` / `muthetadata.py` |
| [0013](0013-callable-operator-composition.md) | Callable callable operators, contracts, traces and assay mapping |
| [0014](0014-typed-actions-and-trusted-config.md) | Namespaced methods/visualizers, plugin discovery and trusted action-only configs |
| [0015](0015-plugin-conformance-evidence.md) | Versioned manifests and real smoke evidence for plugin support claims |
| [0016](0016-semantic-validation-profiles.md) | Scientific input profiles on shared objects, without artifact wrapping |
| [0017](0017-independent-scientific-reference-gate.md) | Fixed-data numerical comparisons, tolerances and honest optional-reference skips |
| [0018](0018-buildable-plugin-scaffolds.md) | Buildable external plugin projects and catalogue evidence policy |
| [0019](0019-action-first-visualizer-gallery.md) | Real-rendered visualizer catalogue entries and deterministic SVG evidence |
| [0020](0020-machine-checked-api-compatibility.md) | Scheduled deprecations and release-surface breaking-change audits |
| [0021](0021-signed-plugin-catalogue-governance.md) | Ed25519 release reviews and multi-party namespace ownership records |
| [0022](0022-content-addressed-biological-benchmarks.md) | Pinned published cohorts and biological acceptance gates |
| [0023](0023-accessible-visualizer-evidence.md) | Contrast, alternatives and redundant encodings for verified visualizers |
| [0024](0024-static-catalogue-transparency.md) | Revocable keys, hash-chained history and witnessed static checkpoints |
| [0025](0025-independent-multicohort-benchmark.md) | Study-separated biological generalisation gates on a pinned five-cohort release |
| [0026](0026-nested-cohort-model-selection.md) | Training-cohort-only nested parameter selection with complete search evidence |
| [0027](0027-cami-opal-profile-reference.md) | CAMI/Bioboxes interchange and independent OPAL profile-accuracy evidence |
| [0028](0028-cami-amber-genome-binning.md) | External-only CAMI/AMBER genome-binning interchange, metrics and visual evidence |
| [0029](0029-fasta-bin-cami-bridge.md) | Atomic per-bin FASTA/CAMI conversion with sequence-backed validation and audit evidence |
| [0030](0030-cami-taxonomic-binning.md) | Rank-aware CAMI taxonomic assignments, compact NCBI taxonomy and external AMBER parity |
| [0031](0031-taxonomic-hierarchy-distance.md) | Auditable AMBER tail filtering and whole-taxonomy weighted UniFrac parity |
| [0032](0032-longitudinal-first-differences.md) | Strict within-subject first differences and honest volatility visualization |
| [0033](0033-published-longitudinal-mixed-model.md) | Trusted mixed-effects contracts and independent longitudinal-plugin ECAM parity |
| [0034](0034-humann-functional-profile-reference.md) | Real HUMAnN functional-profile reference, parser gates and empirical gallery input |
| [0035](0035-mag-quality-screen.md) | MAG marker-quality screen, CheckM2 evidence provenance and MIMAG boundary |
| [0036](0036-integrity-checked-persistence.md) | Payload hashes on plain-text saves with legacy migration support |
| [0037](0037-strict-expression-phylogeny-runners.md) | Semantic output validation for Salmon and IQ-TREE |
| [0038](0038-annotation-semantic-gates.md) | Assay-type and feature-annotation gates for category analysis |
| [0039](0039-artifact-bridge.md) | Official-API external artifact framework feature-table, taxonomy and phylogeny interchange |
| [0040](0040-pipeline-fingerprints.md) | Deterministic identities for reviewable action pipelines |
| [0041](0041-diversity-artifacts.md) | Official-API external artifact framework alpha-diversity and distance-matrix interchange |
| [0042](0042-sequence-artifacts.md) | Official-API external artifact framework feature-sequence interchange |
| [0043](0043-pcoa-artifacts.md) | Official-API external artifact framework PCoA result interchange |
| [0044](0044-exact-id-attachments.md) | Exact-ID external artifact framework result attachments back into ThetaData |
| [0045](0045-permdisp-dispersion-diagnostic.md) | Pair PERMANOVA with a distance-dispersion diagnostic |
| [0046](0046-pipeline-cache.md) | Safe content-addressed pipeline cache |
| [0047](0047-clr-ols-compositional-model.md) | Auditable covariate-aware CLR differential abundance |
| [0048](0048-negative-binomial-glm.md) | Count-aware Negative-Binomial GLM screening |
| [0049](0049-auditable-dag-pipelines.md) | Auditable in-process DAG pipelines |
| [0050](0050-mudata-project-slicing.md) | MuData-style cross-assay sample and modality slicing |
| [0051](0051-metadata-text-bridge.md) | Strict external-artifact sample-metadata text bridge |
| [0052](0052-mudata-dimensions-and-sparse-export.md) | MuData dimensions and sparse export |
| [0053](0053-backed-h5ad-boundary.md) | Explicit backed H5AD boundary |
| [0054](0054-backed-h5mu-boundary.md) | Explicit backed H5MU boundary |
| [0055](0055-native-sparse-thetadata.md) | Native CSR-backed `SparseThetaData` and sparse persistence |
| [0056](0056-sparse-semantic-and-anndata-bridge.md) | Preserve CSR through semantic gates and AnnData dual-accept |
| [0057](0057-distance-neighbour-graphs.md) | Explicit distance-driven sample-neighbour graphs |
| [0058](0058-graph-spectral-embedding.md) | Graph-aware spectral embedding |
| [0059](0059-auditable-graph-clustering.md) | Auditable sample-graph clustering |
| [0060](0060-explicit-distance-umap.md) | Explicit-distance UMAP ordination |
| [0061](0061-highly-variable-features.md) | Explicit, sparse-aware highly-variable feature selection |
| [0062](0062-pca-feature-selection-boundary.md) | Explicit PCA feature-selection boundary |
| [0063](0063-distance-feature-selection-boundary.md) | Explicit feature selection for sample distances |
| [0064](0064-paired-differential-abundance.md) | Strict paired differential-abundance testing |
| [0065](0065-rank-features-groups.md) | ThetaVerse-native per-group feature ranking |
| [0066](0066-sample-axis-pseudobulk.md) | Auditable sample-axis pseudobulk aggregation |
| [0067](0067-total-normalization.md) | ThetaVerse-native library-size normalization |
| [0068](0068-zero-inflated-negative-binomial-screen.md) | Explicit zero-inflated Negative-Binomial screening |
| [0069](0069-alpha-group-significance.md) | artifact-style alpha-diversity group significance |
| [0070](0070-beta-group-significance.md) | Tidy artifact-style beta-diversity group significance |
| [0071](0071-hurdle-differential-abundance-screen.md) | Explicit two-part presence/positive-count differential-abundance screening |
| [0072](0072-hurdle-component-visualizer.md) | Evidence-separated plotting for hurdle component results |
| [0073](0073-cooccurrence-network-action.md) | ThetaData-native, auditable co-occurrence network method and visualizer |
| [0074](0074-metadata-attachment.md) | Strict external-artifact sample-metadata attachment with explicit ID joins |
| [0075](0075-ancom-compositional-screen.md) | artifact/scikit-bio ANCOM W-statistic with auditable pairwise evidence |
| [0076](0076-ancombc-backend-boundary.md) | Explicit scikit-bio ANCOM-BC formula and global-test backend boundary |
| [0077](0077-composition-structural-zero-dirmult.md) | Explicit scikit-bio structural-zero and Dirichlet-multinomial boundaries |
| [0078](0078-dirmult-mixed-effects-boundary.md) | Explicit Dirichlet-multinomial mixed-effects boundary |
| [0079](0079-rclr-sparse-composition-boundary.md) | Explicit robust CLR boundary for sparse compositions |
| [0080](0080-generalized-mixed-effects-boundary.md) | Explicit generalized mixed-effects boundary |
| [0081](0081-generalized-feature-screen.md) | Feature-wise generalized mixed-effects screening |
| [0082](0082-time-varying-exposure-within-between.md) | Explicit within-between time-varying exposure models |
| [0083](0083-prospective-temporal-classification.md) | Pre-declared prospective temporal classification |
| [0084](0084-nonlinear-mixed-effects.md) | Controlled nonlinear longitudinal trajectory families |
| [0085](0085-zero-truncated-hurdle-model.md) | Fixed-dispersion zero-truncated hurdle positive component |
| [0086](0086-independent-hurdle-reference-gate.md) | Independent fixed-data reference gate for hurdle ZTNB |
| [0087](0087-independent-zinb-reference-gate.md) | Independent fixed-data reference gate for ZINB |
| [0088](0088-prediction-actions.md) | Discoverable Actions for classification protocols |
| [0089](0089-mimag-evidence-screen.md) | Explicit MIMAG marker-evidence screen for MAG quality |
| [0090](0090-predefined-external-validation.md) | Predefined external-validation classification protocol |
| [0091](0091-portable-classifier-artifacts.md) | Portable JSON-safe classifier artifacts without pickle |
| [0092](0092-standalone-classifier-persistence.md) | Standalone SHA-256-checked JSON persistence for portable classifiers |
| [0138](0138-portable-random-forest-artifacts.md) | Versioned, pickle-free RandomForest deployment artifacts |
| [0139](0139-portable-gradient-boosting-artifacts.md) | Versioned, pickle-free GradientBoosting deployment artifacts |
| [0140](0140-portable-linear-svm-artifacts.md) | Versioned, pickle-free linear SVM deployment artifacts |
| [0141](0141-portable-rbf-svm-artifacts.md) | Versioned, pickle-free RBF SVM deployment artifacts |
| [0142](0142-classifier-permutation-importance.md) | Model-agnostic classifier permutation importance |
| [0143](0143-portable-polynomial-sigmoid-svm-artifacts.md) | Versioned, pickle-free polynomial and sigmoid SVM deployment artifacts |
| [0144](0144-custom-ilr-sequential-binary-partitions.md) | Custom, orthonormal sequential binary partitions for ILR |
| [0145](0145-chunked-alpha-diversity.md) | Observation-chunked alpha-diversity metrics for dense and CSR assays |
| [0146](0146-chunked-beta-diversity.md) | Feature-chunked exact beta-diversity distances for dense and CSR assays |
| [0147](0147-chunked-rarefaction.md) | Observation-chunked rarefaction for dense, backed and CSR count assays |
| [0148](0148-chunked-core-metrics.md) | Propagate observation and feature chunking through core metrics |
| [0149](0149-chunked-phylogenetic-core-metrics.md) | Observation chunking for tree-aware core-metrics preparation |
| [0150](0150-chunked-community-summaries.md) | Feature chunking for core-microbiome and top-feature summaries |
| [0151](0151-chunked-sample-filtering.md) | Feature chunking for sample-level QC filtering |
| [0152](0152-chunked-quality-and-semantic-validation.md) | Feature-window QC reports, empty-axis pruning and chunk-aware semantic gates |
| [0153](0153-chunked-total-normalization.md) | Feature-window ThetaVerse-native total normalization |
| [0154](0154-chunked-relative-abundance.md) | Feature-window relative-abundance closure |
| [0155](0155-chunked-log-transform.md) | Feature-window log transformation |
| [0156](0156-chunked-feature-scaling.md) | Feature-window standardisation |
| [0157](0157-chunked-clr.md) | Feature-window centred log-ratio transform |
| [0158](0158-chunked-rclr.md) | Feature-window robust CLR with structural zeros |
| [0159](0159-chunked-ilr.md) | Feature-window isometric log-ratio coordinates |
| [0160](0160-named-palettes.md) | Named palettes, notebook/nature themes and palplot |
| [0161](0161-optional-gpu-acceleration.md) | Optional CuPy / cuML kernels behind settings.gpu_init |
| [0162](0162-sample-proportion-layout.md) | Per-sample stacked composition ordered by group |
| [0163](0163-subtraction-pure-analysis-library.md) | Subtraction — remove the platform/governance layer, benchmarks and the CLI; a pure analysis library |
| [0164](0164-optional-execution-and-capability-evidence.md) | Optional execution, workflow recipes and an evidence-backed native capability inventory |
| [0093](0093-classifier-threshold-calibration.md) | Disjoint-set, auditable classifier threshold calibration |
| [0094](0094-local-classifier-registry.md) | Local content-addressed classifier registry with verified manifest |
| [0095](0095-classifier-drift-audit.md) | Label-free classifier input-drift audit with explicit thresholds |
| [0096](0096-platt-probability-calibration.md) | Portable binary Platt probability calibration without pickle |
| [0097](0097-local-classifier-serving-boundary.md) | Bounded authenticated local JSON serving for portable classifiers |
| [0098](0098-explicit-feature-set-scoring.md) | Explicit sparse-aware taxonomic, marker and pathway set scoring |
| [0099](0099-feature-score-visualizer.md) | Accessible grouped distributions for explicit feature-set scores |
| [0100](0100-pca-variance-ratio-visualizer.md) | Persisted PCA/PCoA variance-ratio visualizer |
| [0101](0101-multiclass-temperature-calibration.md) | Portable multiclass temperature probability calibration |
| [0102](0102-classifier-calibration-visualizer.md) | Auditable binary/multiclass classifier reliability diagrams |
| [0103](0103-prevalence-shift-correction.md) | Auditable prior-shift correction for portable classifier deployment |
| [0104](0104-action-semantic-postconditions.md) | Action-level semantic output postconditions |
| [0105](0105-action-result-type-contracts.md) | artifact-style serialisable action result types and runtime checks |
| [0106](0106-typed-pipeline-boundaries.md) | Typed pipeline input boundaries and static composition checks |
| [0107](0107-typed-external-artifacts.md) | Typed external artifacts with content evidence |
| [0108](0108-semantic-artifact-views.md) | Semantic Artifact views, plugin conversions and atomic typed writes |
| [0109](0109-permanova-interaction-design.md) | Explicit PERMANOVA group-by-metadata interactions |
| [0110](0110-beta-group-significance-visualizer.md) | Accessible beta-group-significance visualizer |
| [0111](0111-alpha-group-significance-visualizer.md) | Explicit alpha-group-significance visualizer |
| [0112](0112-plotly-interactive-backend.md) | Optional Plotly interactive backend |
| [0113](0113-visualization-bridge.md) | Official external artifact framework `.qzv` visualization validation and atomic export |
| [0114](0114-plugin-discovery-evidence.md) | Structured plugin discovery evidence and CI audit |
| [0115](0115-sequence-artifact-export.md) | Official external-artifact sequence-artifact export boundary |
| [0116](0116-feature-axis-chunking.md) | Feature-axis chunking for bounded-memory analysis |
| [0117](0117-chunked-feature-qc.md) | Chunked feature QC and selection |
| [0118](0118-chunked-group-ranking.md) | Chunked ThetaVerse-native group ranking |
| [0119](0119-chunked-differential-abundance.md) | Chunked independent differential-abundance tests |
| [0120](0120-chunked-functional-aggregation.md) | Chunked feature-to-function aggregation |
| [0121](0121-terminal-result-cache.md) | Opt-in cache for terminal analysis tables |
| [0122](0122-pca-feature-loading-visualizer.md) | Signed, aligned PCA feature-loading visualizer |
| [0123](0123-feature-block-pca.md) | Bounded feature-block PCA for wide tables |
| [0124](0124-interactive-taxonomy-and-3d-ordination.md) | Backend-parity taxonomy plots and 3D ordination envelopes |
| [0125](0125-pcoa-biplot.md) | Strict feature-aligned PCoA biplot analysis and rendering |
| [0126](0126-auditable-alpha-rarefaction.md) | Auditable without-replacement alpha rarefaction and uncertainty rendering |
| [0127](0127-auditable-beta-rarefaction.md) | Auditable beta-rarefaction stability, aligned PCoA uncertainty and cluster support |
| [0128](0128-phylogenetic-beta-rarefaction.md) | Explicit UniFrac metrics and tree contracts for beta-rarefaction stability |
| [0129](0129-phylogenetic-core-metrics.md) | One rarefied tree-aware core-metrics workflow for Faith's PD and UniFrac |
| [0130](0130-bundle-orchestration.md) | Typed multi-artifact external study bundles with explicit tree boundaries |
| [0131](0131-bundle-workflow.md) | Downstream execution boundary that preserves external artifact framework bundle provenance |
| [0132](0132-bundle-persistence.md) | Safe persistence for external study bundles without pickled trees |
| [0133](0133-bundle-cache.md) | Content-addressed caching for external artifact framework bundles |
| [0134](0134-parallel-dag-execution.md) | Explicit thread-parallel execution for independent DAG branches |
| [0135](0135-artifact-cli-boundary.md) | Thin official-SDK CLI for external artifact framework artifacts and bundles |
| [0136](0136-process-parallel-dag.md) | Explicit spawned-process execution for trusted DAG branches |
| [0137](0137-concurrent-cache-installation.md) | Cross-process-safe content-addressed cache installation |

## Writing a new one

Number sequentially, and cover: **Context** (what forced the decision — include
the concrete evidence, not a general principle), **Decision** (what was chosen,
stated so it can be checked), and **Consequences** (what improved, what it
cost, and what was deliberately left undone).

Say what was *rejected* and why. The reason a decision looks wrong later is
usually a constraint that was real at the time and is not written down.

Record compatibility impact explicitly when a decision changes an interface
users depend on.
