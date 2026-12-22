# ThetaVerse roadmap: analysis and optional execution

This is the working outline for code, documentation and release preparation.
It follows the task-oriented library architecture and the requested
[ThetaVerse capability matrix](docs/usage/capability-matrix.md). Optional tool
adapters produce results; shared data objects support analysis and plotting.
The public overview is in [README.md](README.md), and the executable examples
and API inventory are in [the documentation](docs/index.md).

## 1. Shared data objects and input/output

`ThetaData` holds one sample-by-feature assay; `SparseThetaData` retains CSR
storage; `MuThetaData` aligns multiple assays, project tables and artifacts.
Metadata, layers, embeddings, distances and provenance stay with the data.

- Keep dense, sparse and backed selection consistent in values, labels and
  ordering. Copies and returned sparse chunks must own their matrix buffers.
- Bound temporary allocations in chunked readers and transforms. Document
  explicit dense conversion boundaries and measure improvements.
- Keep generic tables, persistence and AnnData/MuData/BIOM/Zarr interchange in
  `io`; keep upstream-tool readers in their task packages.
- Preserve integrity checking and read-only backed storage. The library reads
  upstream outputs; optional execution lives in `external`/`workflows`.
  Reference databases are never installed implicitly.

Evidence: `tests/test_core_thetadata.py`, `tests/test_sparse_thetadata.py`,
`tests/test_core_muthetadata.py` and the `tests/test_io_*.py` suites.

## 2. Preprocessing and task namespaces

The working sequence is **read → preprocess → analyse → plot**. Generic
preprocessing lives in `pp`; each scientific task has a physical package.

| Task | Package |
| --- | --- |
| Taxonomic profiles and category aggregation | `taxonomy` |
| ARG annotations and summaries | `arg` |
| Plasmid annotation tables | `plasmid` |
| Strain profiles and comparisons | `strain` |
| Functional profiles and enrichment | `enzyme` |
| Genome quality, annotation and expression tables | `mag` |
| Phylogenetic trees and tree-aware summaries | `phylogeny` |
| Association networks | `network` |
| Repeated-measures analysis | `longitudinal` |
| Classification, ranking and feature scores | `ml` |
| Multi-assay integration and sample aggregation | `integrate` |
| Community diversity and group comparisons | `diversity` |
| Embeddings, neighbours and clustering | `ordination` |
| Differential abundance | `differential` |

Each task's public functions must be importable, discoverable through
`__all__`/`dir`, and documented on its API page. Plotting views remain lazy.
Log records use the implementing task module's name so users can configure
one task independently.

The former `thetaverse.tl` namespace and archived artifact interfaces have been
removed. `io.read_qza` now provides a limited BIOM-backed feature-table import
boundary; it does not restore framework-level artifact execution or replay.
Examples and contribution instructions must use current imports.
Historical provenance operation identifiers are retained for compatibility
with existing saved results; they are not import paths.

## 3. Statistical and prediction contracts

- Keep preprocessing choices, reference groups, random seeds, missing values
  and convergence diagnostics explicit.
- Use deterministic synthetic fixtures and reference comparisons where the
  implementation follows an established method.
- Keep feature selection and fitted preprocessing inside the training split
  when evaluating classifiers; report cohort-specific held-out results.
- Preserve invalid or failed fits as explicit diagnostics instead of treating
  them as non-significant biological results.
- Keep portable model persistence and feature scoring in `ml`, with the same
  public discovery and documentation coverage as classifier fitting.

Evidence: the differential, diversity, longitudinal and ML test suites, plus
`docs/tutorials/cross_cohort.ipynb` and `docs/tutorials/zeller_crc.ipynb`.

## 4. Plotting and user-facing documentation

- Keep shared colors, themes, output formats and `PlotSpec` replay consistent
  across task adapters and the matplotlib/Plotly backends.
- Test the primary rendering path of summary adapters, including keyword
  forwarding and categorical/missing annotation colors.
- Apply the same lint and type checks to plotting as to the data and analysis
  layers. Preserve the original cause when reporting optional-backend errors.
- Organize documentation by the same data → preprocessing → task → plot
  sequence. Remove instructions for deleted platform registries and APIs.

Evidence: `tests/test_plotting.py`, `tests/test_palette.py`,
`tests/test_task_namespaces.py`, `tests/test_docs.py` and the task API pages.

## 5. Reproducibility and performance evidence

The [benchmarks page](docs/usage/benchmarks.md) distinguishes cohort examples,
community-analysis scaling and matrix-operation measurements. Each performance
claim needs its input dimensions, environment, timing procedure and parity
checks. Allocation measurements must be identified separately from process RSS.

- [x] Document dense/sparse copy and chunk memory measurements with a runnable
  script and raw results: `docs/_scripts/benchmark_matrix_memory.py` and
  `docs/_static/benchmarks/matrix_memory.json`.
- [x] Retain the committed community-path scaling measurements and their
  machine context under `docs/_static/benchmarks/`.
- [x] Keep the CRC and cross-cohort tutorials with their pinned cohort tables
  and attribution under `docs/tutorials/`.
- [x] Keep AnnData/MuData interchange examples in
  `docs/tutorials/interop.ipynb`.
- [ ] Archive the cohort data and benchmark artifacts as a versioned,
  citable release with a DOI.
- [ ] Re-run hardware-specific acceleration measurements on the target
  hardware before making new GPU or compiled-backend performance claims.

CI checks lint, formatting, typing, tests, strict documentation rendering and
source/wheel packaging. Documentation rendering and notebook execution are
separate checks: rendering uses `nb_execution_mode=off`; notebook execution is
an explicit validation step with the required analysis extras installed.

## 6. GitHub delivery, release and paper outline

A GitHub submission contains reviewed source changes, regression tests,
updated API/usage documentation and the relevant validation results. Build
artifacts, local environments and generated analysis outputs stay out of the
source commit.

Publication preparation follows this outline:

1. **Framework figure:** upstream tables enter the shared data objects, then
   `pp`, the task namespaces and `pl` compose the downstream analysis.
2. **CRC cross-cohort case study:** separate training and held-out cohorts;
   show both generalization and variation between studies.
3. **Multi-assay case study:** demonstrate aligned taxonomy, function and
   genome-level tables with cross-assay summaries.
4. **Validation and performance:** reference parity, reproducible benchmarks,
   explicit hardware and dependency requirements.
5. **Reproducibility:** provenance, portable model artifacts, `PlotSpec`
   replay and versioned data.
6. **Methods:** data model, module boundaries, scientific assumptions,
   optional dependencies and limitations.

Remaining release work is tracked separately from code submission:

- [ ] Confirm the author list in `CITATION.cff`.
- [x] Prepare a versioned release and check its installation instructions.
      Verified 2026-11-24 with build + three clean-room installs and
      `tests/test_accel.py` on the installed wheel; evidence in
      `docs/developer/release-readiness.md`. Two metadata defects found and
      fixed along the way (a false comment about the shipped generated C, and
      the missing Windows classifier).
- [ ] Publish to PyPI and prepare a conda-forge feedstock.
- [ ] Archive the release and datasets with citation identifiers.
- [ ] Finalize the manuscript, figures and venue with the project owners.

Update this outline as work lands. Keep completion claims tied to checked-in
code, tests, examples and measurements.

## 7. Capability matrix and optional execution

The matrix is generated from `thetaverse.capabilities`; every row links to
public APIs, registered adapters and tests. Maintain the audit date
and distinguish core plugins from ecosystem integrations. Reader support,
command construction and real tool verification remain separate claims.

`external` owns shell-free commands, database discovery, logs and manifests.
`workflows` composes explicit dependencies with bounded concurrency and
content-verified resume. CLI programs and databases are installed separately.
`capabilities.agent_catalog` and `plan_tool` expose discovery and planning.

Acceptance: all matrix links resolve; fourteen recipes can be planned without
installed tools; changed input/output bytes invalidate resume; failed steps
never unblock descendants; optional-wheel API checks run in a separate CI job.
Real database-backed CLI validation must be recorded for the target deployment.
