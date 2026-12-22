# Release notes

## dev (preliminary)

Updated 2026-12-18. The current development line is called `dev`. It is not a
public release. Package metadata remains `0.4.0` until the owner authorizes a
release tag.

### Site layout and executed pages

- Rebuild the navigation as one tree. The home page, the installation guide,
  the example dataset, feature coverage, tutorials, the API reference, release
  notes, the developer guide, community and the repository link form the first
  level; tutorial categories and API modules form the second; pages and the
  generated function and class pages form the third.
- Publish every documentation page that holds Python as an executed notebook,
  so each code cell is followed by the result it produced. A Markdown companion
  beside each notebook keeps the page readable in the repository, and
  `docs/_scripts/notebook_pages.py check` fails when the two diverge.
- Add an executed example dataset page that reads the tutorial fixtures and the
  published-cohort loaders and prints their real shapes.
- Stage the repository-root tutorial collection into the published tree through
  marked toctree comments, so the documentation build alone and the website
  build both pass in strict mode.
- Generate the reference pages of `autosummary` directives written in notebook
  cells, which the line scanner of Sphinx does not see.
- Remove the separate landing page, the tutorial hub pages and their style
  rules. The site opens on the documentation index with the framework figure,
  and the stylesheet keeps only rules that a page uses.
- Build the website in one strict Sphinx run that never executes a notebook.
- Resolve raw HTML anchors in the source link check, so a link from a
  documentation page into the staged tutorial collection is checked before the
  build. The site audit exempts the developer guide from its governance-copy
  rule at either location of the guide.
- Map the surface token of the theme to the raised surface in both themes, so
  card bodies stay readable under their titles. Admonition title bars span
  their box, and lists of child pages render as marked links.
- Set the reading typography to one scale. The body holds the base size with
  normal tracking, each heading level steps down by a fixed ratio, code and the
  child-page lists sit one notch below the prose, and sections are separated by
  spacing instead of a rule drawn above every heading. A notebook code cell keeps
  its spine but takes the project accent colour and the prose line height, so code
  reads as part of the page rather than a foreign block.

### Brand and content audit

- Use the supplied ThetaVerse lockup and mark across the website, documentation,
  tutorials and package resources without redrawing the logo.
- Remove the dedicated external-tool bridge APIs, examples, tests and historical
  evidence while retaining generic AnnData/MuData/H5AD/H5MU/Zarr interchange.
- Align sparse layer and embedding assignment with dense alignment semantics:
  permuted labels are reordered and nonmatching labels are rejected.
- Preserve missing abundance cells as NaN by default; explicit filling is
  recorded in the reader contract and provenance.
- Refresh canonical ecosystem notebooks, developer status references and the
  package README image path.
- Keep public prose, identifiers and generated capability artifacts free of
  reference-framework branding while retaining scientific tool contracts.
- Execute every tutorial notebook in a fresh kernel and commit its real outputs;
  replace the three ecosystem placeholders with labeled local contract examples.

### Tutorial and package rework

- Make `docs/tutorials/index.md` the single public tutorial hub and demote the
  repository-root task collection to an advanced entry point.
- Rewrite the MAG path around user decisions, thin code cells and explicit
  input/output contracts instead of internal audit language.
- Add `tv.datasets.mag_tutorial()` with checksum-verified package data so the
  synthetic fixture works from a checkout and an installed wheel.
- Align examples, MAG API reference, installation commands and troubleshooting
  with the MAG-first user path.
- Rebuild the shared red technical theme from the user-provided local design
  reference without copying code or assets. The reference source was not
  publicly verifiable on 2026-12-05.
- Keep real P1a, E4/E5/E9 and biological validation open.

### MAG-first tutorial rework

- Replace the module-centric tutorial entry with a genome-resolved MAG path.
- Add six executed notebooks covering startup, quality, taxonomy and pairwise
  ANI, sample-level abundance, annotation relations, end-to-end project export
  and an archived public annotation case.
- Add one self-contained synthetic fixture universe with consistent MAG, sample,
  contig, gene and annotation identifiers.
- Keep missing MIMAG evidence explicit and separate quality score filtering from
  high-quality certification.
- Correct the abundance example to select retained MAG columns explicitly.
  `filter_features(keep=...)` retains named features but does not remove other
  features.
- Include verified outputs for the new MAG notebooks and re-execute them in CI.
- Add a canonical output comparison so changed tables, numbers and messages fail CI.
- Move community, interoperability and analysis extensions behind the MAG path.
- Require an explicit `gene_frac` column when `min_gene_frac` is requested; ANI/AF
  screening no longer treats aligned fraction as gene fraction.
- Use one coherent fixture universe in `examples/mag.py` and assert cross-report
  MAG identifier alignment.
- Add explicit sample–assembly–contig links through a declared coassembly.
- Export retained-MAG abundance as percent of retained-MAG TPM and include the
  abundance assay, analysis artifacts and manifest in the evidence bundle.
- Replace the path-based MIMAG limitation with a marker-aware reader and regressions.
- Add a minimal statistical contract to the MAG abundance tutorial and manifest.
- Add `screen_ani_hits` and keep `assign_shared_unique_genomes` as a deprecated alias.
- Make portable bundles path-safe. Included artifacts use bundle-relative paths;
  machine-local absolute paths are recorded in an optional external provenance sidecar.
- Strengthen the MAG example with output-level joins, percentage checks, threshold
  checks and orphan-key assertions across quality, abundance, Bakta and ANI/AF exports.
- Add a fail-closed MAG P1a preflight for pinned short-read single-sample and
  multi-sample profiles. The current local preflight is blocked because required
  tools and databases are unavailable.
- Preserve explicit ANI `af` and `gene_frac` columns, validate fractional counts
  and reject AF/count contradictions in `screen_ani_hits`.
- Share strict quality validation between whole-file and chunked readers and
  reject malformed CheckM `bin_stats_ext` rows instead of silently dropping them.
- Store typed taxonomy and statistical result tables in the end-to-end bundle;
  carry the statistical contract in project-table metadata.
- Validate assay slot axes before bundle export so the writer cannot emit a
  bundle that its reader rejects.
- State the shared-coassembly limitation in the abundance contract and use
  natural-log Shannon units explicitly.
- Compare decoded figure content in the notebook output gate rather than only
  image dimensions.
- Add explicit `metadata-only` and `self-contained` bundle modes, payload
  integrity checks, RO-Crate artifact nodes and legacy mode inference.
- Use unambiguous v2 directory artifact checksums while retaining verification of
  legacy directory records.
- Add `read_mimag_quality` so path-based MIMAG screening preserves recognized
  marker columns instead of silently discarding them.
- Preserve the historical `assign_shared_unique_genomes` defaults and AF fallback
  behind visible deprecation and future-removal warnings.
- Keep `filter_mags_by_quality(path)` column-preserving and honor custom column
  names, matching DataFrame behavior.
- Preserve legacy CoverM long-table priority and duplicate summing when `method`
  is omitted; explicit method selection remains strict by default.
- Add a real-data MAG runbook and distinguish synthetic, archived public
  annotation and planned real-workflow evidence.
- Extend P1a preflight with GUNC, CheckM2 `CHECKM2DB`, dRep help probing,
  database file-or-directory checks, container digest validation, paired-input
  checksums and an explicit Workflow B dependency-gap list.
- Add an archived public genome annotation walkthrough with local-versus-recorded
  hash status, archived Assembly relations without a MAG or binning claim, and
  unresolved data-license status.
- Split the end-to-end notebook into project construction, axis binding,
  statistical tables, manifest, export and reload cells.
- Preserve native pytest exit codes in CI so Windows process faults are not
  collapsed to the shell status 127.
- Point the SciPy intersphinx mapping at the maintained
  `docs.scipy.org/doc/scipy/` inventory.

### Real MAG evidence contracts

- Narrow real P1a to a depth-based MetaBAT2 short-read single-sample slice with
  thirteen required tools, three reference databases, real paired inputs, a
  pinned container and an independent baseline. It is not complete Workflow B.
- Implement the `tools.evidence.mag_pilot` contract:
  `validate --spec pilot.json --output-dir newdir` and
  `run --spec pilot.json --output-dir newdir --allow-execute`, using schema
  `thetaverse.mag-pilot/v1`. The harness is contract-tested; the current real
  pilot remains blocked and no positive workflow has run.
- Define blocked/failed/passed semantics, exit 2 with no positive execution when
  blocked, explicit `pass_scope`, P1a-G0 through P1a-G7 pilot gates, three-way
  comparison, negative controls, cache/resume, resource recording and
  self-contained bundle requirements.
- Add `thetaverse.capabilities.capability_contracts()` with 12 MAG stage
  contracts. dRep and CoverM have `reference_profile_support=false`; reference B
  planning metadata lists `dereplication/dRep`, `abundance/CoverM` and
  `multi-sample coassembly` as `not_implemented_stages`.
- Deduplicate preflight inputs by SHA256 content. Different paths with identical
  bytes cannot satisfy the two-distinct-input requirement or produce
  `inventory_complete`.
- Keep `gene_frac` fail-closed when `min_gene_frac` is requested: an explicit
  column and valid per-row evidence are required, and AF is not silently used as
  gene fraction.
- Expand the real-data runbook, troubleshooting and evidence register with the
  pilot preregistration and evidence boundaries. E4/E5/E9 remain open, the real
  MAG pilot contract is blocked, and the public annotation case remains
  in progress.

### MAG P1a hardening

- Rename the pilot gates to P1a-G0 through P1a-G7 and rename preflight `ready` to
  `inventory_complete`. Preflight reports now keep `execution_authorized=false`
  and `scientific_evidence=false`; inventory completion never authorizes a run.
- Add `execution_mode="host|container"` to the pilot specification. Real
  `real_workflow_pilot` runs require container mode and actual launch through the
  declared runtime/image digest; host mode is restricted to
  `synthetic_contract_test`. Recording a digest alone is not container execution
  or container reproducibility.
- Require full-length FASTQ pair validation, database versions and successful
  structure checks, `disk_usage_bytes`, and peak RSS or explicit `unavailable`.
- Add `check_capability_contract()` and explicit enforcement status:
  `mag.validate_inputs`, `mag.qc`, `mag.relations` and `mag.bundle` are `enforced`;
  the other eight MAG contracts remain `declared_only`. G1 enforces the input
  contract against real files and the full-pair report; QC, relation and bundle
  postconditions remain pending until their outputs exist.
- Require digest-pinned container image references, runtime/image probes,
  read-only evidence mounts and post-execution identity rechecks.
- Strengthen P1a-G5 to move a self-contained bundle to a temporary directory
  before reload, relation validation and per-artifact hash/integrity verification.
- Bind resume to specification, input, tool, database, container,
  `execution_mode`, terminal-report integrity and artifact hashes. Add
  expected-reason negative controls for missing input, invalid pairing,
  tamper-resume and corrupt bundles.
- Clarify that `tools.evidence.mag_pilot` is a preregistration/command-evidence
  harness, not a MAG workflow executor. The 2026-12-05 real pilot remains blocked:
  all thirteen tools, three databases, container runtime/digest, real paired reads
  and an independent baseline are missing, and WSL is unavailable. No positive
  workflow has run; E4/E5/E9 remain open and the public case remains in progress.

### Visual direction

- Derive a red technical theme from the user-provided design tokens without
  copying markup, assets or illustrations.
- Keep light and dark semantic tokens, accessible focus states and responsive
  documentation layouts.

## 0.4.0 (unreleased)

Target version for the next tagged release. Reasoning for the minor bump:
ThetaSpec frozen at 1.0 with registered migrations (non-breaking for saved
artifacts), native-Windows platform support, the extras dependency-graph
repair, and the release pipeline — features and fixes. Most public APIs are
additive; `min_gene_frac` now requires an explicit `gene_frac`, and deprecated
aliases are retained. Review the dev-section changes before tagging.

### Post-merge restoration

- Carry the `io/_gcmeta.py` variable-shadowing fix and type annotations from
  the parallel line that the merge resolution had overwritten.

### Strict documentation build repaired

The docs tier had never run locally against this tree; running it surfaced
four failures CI would only have met after merge, all fixed and re-verified
(`sphinx-build -W`: build succeeded, 0 warnings):

- Register a TextLexer alias for `mermaid` in `docs/conf.py` — the design
  plan's architecture fence names a lexer Pygments does not ship, which the
  strict build treats as an error.
- Stop stubbing `thetaverse.core.settings` in `docs/api/core.md` — it is a
  live instance autosummary cannot stub; the page names it in prose and
  stubs the class and helpers.
- Fix unbalanced RST emphasis in the two `defense` reader docstrings
  (`*_defense_finder_systems.tsv`, `*_padloc.csv` now double-backtick
  literals). Reached the build through reinstalling the tree, since autodoc
  reads the installed package.

### Packaging and release workflow

- Add a `publish-pypi.yml` release workflow (inert until merged and a version
  tag is pushed): build, `twine check`, a guard that the tag matches the
  built wheel's METADATA version — ThetaVerse's version is dynamic, so the
  guard reads it from the artifact rather than the source tree — and package index
  trusted publishing via OIDC with no stored token. The gate note from the
  developer docs sits at the top of the file.
- Document every user-facing extra in `pyproject.toml` with the entry points
  it unlocks (verified against the `require()` gates in the source) and its
  install command.
- Remove two falsifiable docstring claims that referenced a `thetaverse`
  command-line interface which does not exist (`read_gtdbtk`'s normalized
  table provenance and the VFDB reader's error hint); both now describe the
  real API path. A database-fetching CLI command would additionally
  contradict the design that no database is fetched as a side effect.

### Windows test portability and executable discovery

- Make the external-adapter test family runnable on native Windows. The fake
  tool stubs were shebang scripts, which Windows cannot launch; they are now
  generated through a batch launcher that invokes the test interpreter on a
  sibling script, and build-command assertions accept both the verbatim caller
  path and its OS-native rendering. The no-shell invariant under test — every
  path survives as one unsplit, unquoted argv element — is unchanged.
- Fix `thetaverse.external.which` for Windows executable discovery. Windows
  `os.access(X_OK)` treats every readable file as executable, so an override
  environment variable pointing at a data file (e.g. `database.txt`) was
  accepted as a tool executable. A concrete file override is now accepted only
  when its suffix is a launchable one (PATHEXT); a bare command name in the
  override is still resolved through PATH.

### ThetaSpec frozen at 1.0

- Freeze ThetaSpec at `1.0` from `1.0-draft.2` (decision package:
  `developer/thetaspec-freeze-decision.md`). The vocabularies — 14 entity
  types, 11 evidence types, 6 relation statuses, 11 typed relations — are now
  pinned as closed sets (`tests/test_thetaspec_vocabulary.py`), so any change
  is a deliberate, reviewable diff. Growth after 1.0 goes through registered
  migrations with lineage events; no silent broadening.
- Register the `1.0-draft.2 → 1.0` migration and generalize the draft.1→draft.2
  precedent into a chain (`core/migration.py`): each hop is a tag update with
  an explicit lineage event (`schema_freeze` for the final hop), deep draft.1
  artifacts walk the chain in one call, and unknown versions remain rejected.
  The three load paths (relational state, project bundles, measurement
  declarations) accept every `KNOWN_PREDECESSORS` through the chain. A draft.2
  artifact saved before the freeze loads under the frozen code and reports
  schema 1.0 — verified on a committed tutorial artifact. Workflow caches
  invalidate exactly once at upgrade because manifests embed the schema
  version in their execution identity; the first post-upgrade run re-executes.
- Ratify the store absence-marker canonicalization in `spec.table` as part of
  the freeze: one absence marker per optional object column is the
  precondition for strict round-trip verification (E2's "no silent loss"
  must be assertable). Add regression pins for the `set_measurement` conflict
  rule and the typed-rarefaction guard (`tests/test_thetaspec_measurement.py`),
  closing the last two unpinned contract rules before the freeze.

### Packaging repair for release readiness

- Drop the stale `zarr<3` upper bound from the `bundle` extra. The bundle
  read/write paths already support both zarr generations (`create_dataset` on
  zarr 2, `create_array` on zarr 3) and the bundle round-trip tests pass on
  zarr 3.4.1 with pyarrow 26.0.1. The bound made `full` unsatisfiable, because
  the `lazy` extra requires `anndata>=0.13.4` and anndata 0.13.4 requires
  `zarr>=3.1`, and it contradicted `constraints/python312-stable.txt`. This
  blocked the CI stable and latest profiles and the documented developer
  install. Resolution is now verified for `full,test` with and without the
  stable constraints and for `dev`; the baseline constraints still pin
  `anndata==0.10.8`, which conflicts with `lazy` if a user combines them (no
  CI job does).
- Add the missing `Operating System :: Microsoft :: Windows` classifier;
  Windows is a verified platform (three-stack verification and a compiled
  accel wheel built on it).
- Correct a `setup.py` comment that claimed the generated C source ships in
  the sdist. The file is gitignored; the sdist carries the `.pyx` plus the
  Cython build requirement, and the generated-C branch only serves local
  rebuilds.

### Framework-plan alignment under local review

- Adopt the user-supplied Framework-only research plan; classify VF/BGC/defense
  and existing ML/strain/longitudinal interfaces as extensions. Declare
  conservative L0–L4 evidence and keep publication/server changes disabled.
- Add draft entity/relation/evidence stores, structural validation, measurement
  declarations, a dependency graph and machine-readable loss reports. These
  draft stores were subsequently frozen as ThetaSpec 1.0; they are not a complete
  replay implementation.
- Cascade typed sample/MAG subsets; compose projects using explicit namespaces
  without silently pooling incompatible units/database concepts. Preserve CSR
  during project merge and restore sparse object types on JSON reload.
- Separate catalogue MAGs from biological samples, retain native dbCAN input
  and conversion reports, and add shared/unique MAG sets alongside species sets.
- Document the remaining full workflows, schema migration, G0–G5/E1–E9 corpus,
  open storage and wastewater primary case instead of claiming them complete.

### GCMeta catalogue interoperability

- Add offline official metadata/FASTA/archive import, exact filename MD5 checks,
  source fingerprints, scoped contig IDs and many-to-many catalogue membership.
  Preserve conflicting catalogue snapshots explicitly and exclude unresolved
  global cluster assignments only under a caller-selected policy.
- Add complete/partial/unmeasured annotation coverage, entity-level evidence
  deduplication, descriptive species overlap, gene prevalence, taxonomy-linked
  functional distribution and an opt-in Fisher/BH comparison with design checks.
- Add focused BGC, defense, CAZyme, MGE and VF reader namespaces; preserve
  legacy taxonomy/enzyme imports via `taxon`/`function` aliases. Read native
  eggNOG annotations with explicit gene-to-genome identities.
- Add sparse many-to-many functional projection with explicit units and retain
  all parent provenance events during integration. MetaPhlAn/SGB aliases now
  classify as taxonomy rather than strain evidence.
- Add an offline five-environment metadata example and document measured scope,
  conflicting source annotations and the remaining biological validation work.

### Task tutorials and plot labels

- Add task-oriented notebooks, small fixtures with source attribution, and
  website source under `tutorials/`, plus project, network, longitudinal and
  machine-learning examples in the main documentation.
- Shorten lineage labels in volcano plots and stagger overlapping labels in
  volcano and two-dimensional ordination plots, with optional adjustText support.
- Normalize interoperability formatting and type annotations for CI checks;
  remove a duplicate exception handler and assert specific native argument errors.
- Ignore AnnData's `None` layer alias for `X` on import, preserving named
  layers without adding a spurious `"None"` layer.
- Update tutorial observation/count declarations and public API links; support
  pandas column creation in paired-read manifest audits.

### Documentation

- Reorganize the site around reader tasks, with a minimal first analysis, a
  complete community quickstart and a tutorial index that states prerequisites
  and expected products.
- Add a user-facing evidence guide that separates L0–L4 claims from implemented
  interfaces and lists the current semantic guards and open validation gaps.
- Document ThetaSpec as frozen at 1.0 on current entry pages while preserving
  dated pre-freeze audit records and draft migration history.
- Rebuild the API index around core, task, figure and execution roles, and
  reorganize the I/O reference around current workflows rather than past moves.
- Add a maintained crosswalk between site notebooks and the repository-root task
  tutorial collection, and verify tutorial prerequisites against notebook
  execution.
- Apply a common usage, minimal-example, input/output and limits structure to the
  diversity, taxonomy and integrate API pages; execute those examples in the
  documentation tests.
- Add stable cell IDs to ecosystem notebooks and remove generic tutorial-template
  headings from site notebooks.
- Tighten causal and mechanistic wording in tutorials so correlation, model
  importance and network degree are presented as candidate-generating evidence.
- Rebuild the ThetaVerse landing page around a
  relation/evidence workflow, reader paths, feature cards, an evidence band and
  current-release status.
- Add concise top navigation and a structured footer, plus ecosystem and
  community hub pages.
- Tighten landing-page provenance and repository-status claims, add site-shell
  regression tests, and correct light/dark contrast and sidebar disclosure
  labelling found by WCAG scans.
- Harden the release workflow by removing manual dispatch, requiring a version
  tag, adding a clean wheel install gate and pinning resolved Action SHAs.
- Add native Windows to the CI test matrix, run documentation tests in the docs
  job, check local documentation links and validate clean wheel/sdist installs.
- Exclude generated `_metrics.c` from distributions, raise the setuptools build
  floor, pin `pyarrow` in stable constraints and complete top-level type exports.
- Correct API alias coverage, antiSMASH reader documentation and MetaPhlAn/SGB
  assay semantics; add generated detail pages for the main-workflow APIs.
- Allow interactive significance plots to display uncomputed permutation
  p-values instead of rejecting valid zero-permutation results.
- Split package index build and publish into separate jobs so OIDC write permission is
  limited to the publish step, pin build/twine versions and add a Linux Pixi
  lock-drift gate.
- Add a documentation 404 page, robots file and canonical base URL, plus a
  public-release switch checklist and release-candidate dossier.
- Add executable E4, E5, E9 and wastewater evidence protocols, a machine-readable
  validation register and a reconciliation of historical CAMI ADRs with the
  current source tree.
- Pin the PEP 517 build backend exactly and add a release verifier for clean
  wheel/sdist installs, smoke checks, CycloneDX 1.6 SBOM, `pip-audit`, artifact
  manifest and SHA256 checksums. Re-verify downloaded artifacts in the publish
  job and enforce stable constraints after the documentation hosting install.
- Pin Ruff 0.17.6, scope its CI gate to package/tests/tooling and apply the
  formatter to 25 drifted source/test files without semantic changes.
- Harden release verification against empty artifacts, unexpected audit skips,
  source-tree drift and partial output replacement; bind clean release builds
  to their git tag and normalize SBOM generator metadata.
- Exclude tests from the sdist, harden evidence-output writes, require explicit
  trust for real-fastp pilots, validate E9 redirects and assert E4
  negative-control failure mechanisms.
- Add synthetic E4 fastp and E5 CAMI evaluator harnesses, E9 study-pack/preflight
  tooling and a wastewater readiness checker. These produce contract or
  preparation evidence only; E4/E5/E9 and the wastewater case remain open.
- Add evidence-register contract tests and a Framework Plan alignment record;
  keep proposed thresholds distinct from preregistered acceptance criteria.

### Environment compatibility

- Select Intel macOS-compatible NumPy/Numba/LLVM versions in pip and Pixi.
  Check target wheel availability and complete dependency resolution for
  stable/latest Linux, Apple Silicon and Intel macOS profiles in CI.
- Correct plotting-extra coverage, reader namespaces, obsolete tutorial
  error hints and ambiguous table-orientation advice in the user guides.
  Execute the default site notebooks and root task tutorials separately from
  Sphinx in CI.
- Align Python 3.12 dependency floors across pip, conda and Pixi. Publish
  baseline and stable constraints alongside a CI check of current releases.
- Make Apple Silicon and Intel macOS CI failures blocking, and preserve
  resolved dependencies and test reports. Validate Pixi on all three CPU targets.
- Include AnnData/xarray/Dask in lazy I/O installations, AnnData in the Zarr
  extra and PyQt5 in tree rendering. Include lazy I/O in the full extra.
- Use buffer-protocol Cython kernels without NumPy headers, testing the same
  compiled wheel against NumPy 1 and 2. Preserve the compiler-free fallback.
- Support AnnData releases without the newer settings object in the test
  setup, and isolate optional composition tests from core-only coverage.

### Capability and execution expansion

- Add a 40-row ThetaVerse capability inventory, generated Markdown/CSV/JSON, and
  public capability discovery and dry-run planning APIs.
- Embed the complete inventory in README, generated from the same catalog.
  Add input interoperability coverage and `io.read_qza` for BIOM-backed QZA
  feature tables, preserving sparse data and import metadata with payload
  checksum verification. Keep framework-level artifact execution/replay separate.
- Restore 44 optional CLI adapters and Python-package bridges from project
  history, migrating reader calls to the current task namespaces. Add explicit
  checksum-verified downloads and MMseqs2 reference search.
- Add fourteen workflow recipes with dependency validation, bounded concurrency,
  execution logs, locking, output checks and content-verified resume.
- Add SRA Toolkit prefetch/fasterq-dump adapters and an explicit run-to-FASTQ
  recipe. Preserve accession directories and sidecars, validate output presence
  and first FASTQ records, and test execution/resume using simulated tools.
  Real remote downloads remain unverified.
- Include fastp read QC/trimming in the capability inventory. Track both read mates and
  HTML/JSON reports for direct-adapter resume, check paired arguments and
  output paths, and reject missing outputs or empty reports.
- Add explicit Bowtie 2/samtools host removal with a caller-supplied reference.
  Paired-end filtering requires both mates unmapped; secondary/supplementary
  alignments are excluded and FASTQ export follows query-name sorting.
  Distinguish host removal from SortMeRNA rRNA depletion in the capability inventory.
- Restore strict FASTA-bin interchange in `mag`; expose batch correction and
  batch summaries through `integrate`.
- Fix MEGAHIT directory creation, command working-directory fingerprints,
  stale manifests after failed reruns, pySkani/pySylph API calls and pyrodigal
  single-genome training/genetic-code handling. Add live optional-wheel tests.

The optional execution expansion supersedes the runner/workflow removals
recorded below; the old `tl` and platform APIs remain removed.


### Improved

- Reduced temporary allocations in dense and sparse object copies, sparse
  NumPy conversion and dense backed-file writing. Copies remain independent
  of their source objects.
- Sparse row chunks avoid redundant label construction and CSR copies;
  feature chunks no longer copy the entire source CSR before selecting the
  requested columns. Sparse slices retain canonical CSR storage, labels and
  selection order, including reversed and empty selections.
- Completed strict lint and type checking for the plotting modules, including
  theme types, renderer dispatch, file handling and exception chaining.
- Task-module logs now use their current module names, so logging can be
  configured per task. Historical provenance operation identifiers remain
  unchanged for saved-result compatibility.
- Aligned the roadmap, API sections and developer instructions with the
  current data / preprocessing / task / plotting structure. CI now enforces
  strict documentation rendering and builds and imports the packaged wheel.

### Fixed

- GTDB-Tk readers convert missing rank labels to nullable text before filling
  them, preserving unclassified-bin handling in ordinary and chunked reads
  without incompatible-dtype warnings under pandas 3.1.
- CARD, eggNOG and VFDB summary heatmaps and clustermaps now pass the supported
  `log_transform` argument, allowing the primary renderer to run instead of
  falling back after an unexpected-keyword error.
- Annotation color mapping handles categorical columns and missing labels
  consistently while preserving explicit palette overrides.
- ML scoring constants, `score_features`, `save_classifier` and
  `load_classifier` now appear in `thetaverse.ml.__all__`, completion and the
  API reference, matching the already available import paths.
- The tutorial fixture verifier uses the current task readers and is covered
  by an execution test, preventing removed `io` reader paths from lingering.

## 0.3.0 (2026-10-20)

### Changed

- Python support narrowed to **3.12 only** (`requires-python`
  `>=3.12,<3.13`): the CI test matrix, the pixi environment, the conda
  spec and the ruff/mypy targets all track 3.12.

### Fixed

- Compatibility with scikit-bio 0.7.4: `tl.ancombc` unwraps the new
  `ANCOMBCResult` container (deferred `global_test()` post-hoc method,
  `Log(FC)` column name) and `pp.rclr` keeps accepting all-missing rows
  by running its own input validation before delegating the transform.
- The accel CI job installs `setuptools` explicitly (Python 3.12 venvs no
  longer bundle it) so the in-place extension build works again.

### Removed

- The tool-orchestration surface. ThetaVerse is now a pure downstream
  analysis library: upstream tools (MetaPhlAn, HUMAnN, GTDB-Tk, Bakta, CARD,
  dbCAN, eggNOG-mapper, inStrain, …) are run by the user, and the `io`
  readers load the tables they write. Removed along with this:
  - the `thetaverse.external` subpackage — the CLI tool runners
    (`BaktaRunner`, `GtdbtkRunner`, `MegahitRunner`, …) and the in-process
    Python package bridges (`PyrodigalBridge`, `PyhmmerBridge`,
    `PyskaniBridge`, …), together with `get_runner`, `get_bridge`,
    `available_tools`, `verification_matrix` and the runner registry;
  - the tool-running workflow modules (`workflows.annotate`,
    `workflows.gtdbtk`, `workflows.bakta`, `workflows.card`,
    `workflows.dbcan`, `workflows.emapper`, `workflows.plasmidfinder`,
    `workflows.vfdb`) and the `Sample` / `Manifest` / `read_manifest` /
    `write_manifest` contracts. The table-driven workflows remain:
    `workflows.downstream.run_downstream`,
    `workflows.mag_downstream.run_mag_downstream`,
    the artifact-bundle workflow module and
    `workflows.projectify.results_to_mtdata`;
  - the reference-database configuration layer in `core` (`DATABASES`,
    `DatabaseSpec`, `resolve_database`, `settings.set_database`,
    `THETAVERSE_DB_DIR` handling);
  - the `pyeco`, `genes`, `hmmer`, `ani`, `align`, `annotate_io` and
    `annotation` extras;
  - the pipeline-era example `examples/Anammox_analysis.py` and the
    `external` pytest marker;
  - the runner-era exception classes `core.ExternalToolError`,
    `core.ExecutableNotFoundError` and `core.DatabaseNotFoundError`.
- The CAMI/AMBER benchmarking surface: the `tl` accuracy evaluators
  (`genome_binning_accuracy`, `compare_genome_binnings`,
  `taxonomic_binning_accuracy`, `compare_taxonomic_binnings`,
  `taxonomic_profile_accuracy`, `compare_taxonomic_profiles`), the CAMI
  binning and taxonomic-binning readers/writers and the FASTA-bin bridge,
  and the benchmark plots (`plot_binning_accuracy`,
  `plot_taxonomic_binning_accuracy`, `plot_taxonomic_binning_hierarchy`,
  `plot_profile_accuracy`). The taxonomic-profile readers
  `io.read_cami_profile` / `io.read_cami_profile_chunked` remain.
- The legacy handler modules `core.gtdbtk` (`GTDBTKHandler`),
  `core.bakta_parser` (`BaktaHandler`) and `core.analysis_utils`, superseded
  by the `io` readers (`io.read_gtdbtk`, `io.read_bakta`, …) and `tl`
  functions; the dead `Settings` fields `dry_run`, `resume` and `n_jobs`;
  stale generated API-stub build artifacts were pruned from the working tree.

## 0.2.0 (2026-09-16)

ThetaVerse is a pure Python analysis library: **Land** (`io`) → **Curate**
(`pp`) → **Ask** (`tl`) → **See** (`pl`) on shared `ThetaData` /
`MuThetaData` objects.

### Added

- Named plotting palettes (`sc`, Okabe–Ito, Paul Tol) and `notebook` /
  `nature` themes, plus per-sample composition layout.
- Optional CuPy / cuML acceleration behind `tv.settings.gpu_init()`.
- Published-cohort tutorial on the Zeller 2014 CRC stool profile.
- Task-oriented application layers (species, function, MAG, community)
  and a coverage inventory kept in sync by the test suite.
- CI: lint, mypy, a three-interpreter test matrix, and a docs build.

### Changed

- Documentation follows a topic-oriented reference pattern, with a core workflow
  figure and an artifact-interchange concept mapping.
- `workflows.gtdbtk` and `workflows.bakta` are explicit keyword APIs.
- Reference databases are discovered at runtime (`THETAVERSE_DB_DIR` or
  `settings.set_database`); they are no longer bundled.
- `pp.ilr` accepts an explicit sequential binary partition.

### Removed

- The platform/governance layer, the CLI, and the shipped release-evidence
  gates. `import thetaverse` / `tv.pp` / `tv.tl` / `tv.pl` is the product.
- Classifier calibration, prevalence-shift and drift-audit helpers.
  `predict_classifier` fails closed on artifacts that still carry those
  policies.
- The bundled PlasmidFinder database.
