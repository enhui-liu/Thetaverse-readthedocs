# Evidence execution protocols

This document turns the open E4, E5, E9 and wastewater work into executable
protocols. It records no new scientific result. Numeric thresholds below are
proposed pre-registration choices unless the framework plan already fixes them.
The machine-readable status is
[validation-evidence-register.json](validation-evidence-register.json).

## E4: real-tool workflow fidelity

### Question

Do direct CLI execution, the ThetaVerse adapter or reference workflow, and an
independent baseline produce equivalent outputs on the same immutable input?

### Minimum pilot

Start with one small real paired-end sample and one tool family. Expand only
after the pilot passes. Candidate first families are fastp, MetaPhlAn, HUMAnN
and GTDB-Tk or Bakta. The fastp harness below is an executable contract pilot,
not the real-cohort scientific pilot.

### Procedure

1. Freeze input SHA256, tool version, database snapshot hash, parameters, seed,
   thread count, container digest and environment lock.
2. Run the direct CLI, the ThetaVerse path and an independent pinned reference baseline.
3. Preserve raw outputs, stdout, stderr, exit code, wall time, peak RSS and
   disk usage.
4. Compare deterministic outputs after removing only pre-declared timestamps
   and absolute paths.
5. Compare IDs, order, shape, units, database versions and missing-value
   semantics exactly. Compare floating tables with a pre-registered tolerance.
6. Add negative controls for missing databases, corrupt input, zero-exit with no
   output and resource limits.
7. Record every failure before increasing sample size.

### Proposed acceptance criteria

- Input, tool, database, parameter and seed agreement: 100%.
- Required argument transmission: 100%, with no silent default substitution.
- Required output and parser success: 100%.
- Deterministic output checksum: identical after pre-declared normalization.
- Counts and categorical IDs: exact.
- Floating tables: `|delta| <= 1e-8 + 1e-8 * |reference|`, subject to pilot
  confirmation before registration.
- Negative-control detection: 100%.
- Runtime and memory: report; use as pass/fail only with a pre-registered budget.

### Failure classes

Environment or tool missing; baseline unavailable; parameter or database
mismatch; execution failure; missing or invalid output; parser-semantic
mismatch; unresolved randomness; resource limit; cache or provenance mismatch.

### Required artifacts

Run manifest, environment lock, container digest, input and database checksums,
three raw output sets, normalized comparison tables, metrics JSON/CSV, failure
table and audit report.

### Executable synthetic contract harness

The repository-local E4 harness is run from the project root with a supported
Python environment:

```bash
python -m tools.evidence.e4 --output-dir /path/to/new/evidence-dir
```

It constructs one immutable four-pair synthetic paired-end FASTQ fixture and a
deterministic fake fastp that validates the fixture, performs an explicit
identity transform, writes cleaned reads plus HTML/JSON reports, and logs every
argv as JSON Lines. The same input files are then used by:

1. a direct `subprocess` CLI invocation;
2. the ThetaVerse `FastpRunner` adapter with content-addressed resume; and
3. an independent baseline runner implemented in the harness.

The comparison covers exit codes, required flag/value transmission, required
output presence, read IDs/order/shape, versions, argv-log agreement, and
SHA256 after only the normalization declared in `normalization-spec.json`.
FASTQ is byte-compared. JSON and HTML comparison permits only replacement of
the declared input/output directory prefixes; no metric, unit, missing-value,
ID, order, or count field is removed. Synthetic JSON sentinels explicitly
distinguish `null` with a missing reason from an observed zero and preserve
unit strings.

Negative controls include missing HTML and/or JSON reports, empty reports,
missing cleaned output, zero-exit/no-output, corrupt FASTQ, missing executable
resource, changed input with resume, tampered provenance manifest, and tampered
cached output. Each control asserts its intended return code, exception class
and validator message; an unrelated infrastructure failure does not count as
successful detection. A missing database is recorded as not applicable because
this fastp adapter contract has no reference database; the missing executable
resource control is applicable.

The harness writes `manifest.json`, `report.json`, `report.md`,
`comparison.json`, `failure-table.json`, `failure-table.csv`,
`real-pilot-report.json`, the pre-declared normalization specification, and raw
run/control artifacts. The manifest records input SHA256, argv, versions,
UTC timestamps, durations, output hashes, logs, environment details and the
failure table. Adapter version strings derived from `FastpRunner.version()`
are explicitly marked as derived and are not written as reconstructed raw
stdout/stderr logs.

By default the harness discovers a real fastp executable but does not run it
without an explicit trust declaration. Use `--real-fastp <path>` together with
`--trust-real-fastp` only after recording the operator's executable hash and
provenance review. The pilot rejects fake/synthetic version strings, requires
the expected `fastp X.Y.Z` version format, checks fastp-specific
`before_filtering`/`after_filtering` read counts and report identity, and records
the executable SHA256. If no trusted real fastp is available,
`real-pilot-report.json` contains an explicit blocker and the overall harness
status is `blocked`, never `passed`. `--no-real-pilot` forces that blocker for
reproducible contract-only runs. Even when a real-fastp smoke pilot passes, its
scope is one executable on synthetic reads, not a real cohort or a three-way
real-tool equivalence campaign.

A local run on 2026-12-02 produced passing synthetic contract checks and
11/11 detected applicable negative controls. The real-fastp pilot was disabled
for that contract-only run. The focused test file
`tests/test_e4_evidence.py` covers the synthetic contract, trust gate, report
validation, negative-control mechanisms and non-ASCII Windows paths. These are
**contract evidence only**, not L3/L4 biological validation, not
independent-reference baseline evidence, and not closure of E4.

## E5: CAMI truth-based evaluation

### Question

Does the read-based or genome-resolved workflow recover the taxa and genomes in
independent CAMI truth, and does the evaluator agree with an independent
implementation?

### Scenarios

Pre-register at least three CAMI complexity or strain-similarity scenarios and
two mock communities. Do not silently drop samples with missing truth.

### Procedure

1. Freeze raw reads, reference genomes, gold assembly, taxonomy tree, binning
   truth, manifests and database versions.
2. Run the ThetaVerse reference workflow and the direct CLI path.
3. Evaluate with fixed-version OPAL, AMBER or an independently validated
   equivalent.
4. Establish evaluator parity before comparing workflow performance.
5. Report every sample, rank, bin and failure.

### Metrics

- Read-based: precision, recall, F1, L1 error, weighted and unweighted UniFrac,
  false-positive taxa.
- Assembly and MAG: genome fraction, misassembly, completeness,
  purity/contamination, ARI and HQ/MQ counts.
- Scenario coverage: 100%.
- Evaluator parity: exact counts; floating error confirmed with the fixed
  evaluator version.
- Workflow versus direct CLI: pre-registered non-inferiority margin and 95% CI.
- HQ/MQ definitions, for example MIMAG, must be fixed before evaluation.

Biological accuracy is reported, not treated as a framework algorithm advantage.
The underlying tool determines much of that accuracy.

### Implemented synthetic evaluator parity harness

`tools/evidence/e5.py` provides a deterministic, synthetic-only parity check. It
parses CAMI/Bioboxes profiles with `thetaverse.taxonomy.read_cami_profile` and
compares the results with hand-computed fixtures and a separate standard-library
reference implementation. Run it from the repository root with:

```bash
python -m tools.evidence.e5 --output-dir artifacts/e5
```

The harness writes `e5_parity_report.json`. Existing reports are refused unless
`--force` is supplied; symlink outputs and non-finite JSON values are rejected.
The CLI prints an ASCII-safe path so a non-UTF-8 Windows stdout cannot break a
successful report write. All current cases are rank-specific:
the evaluated rank is `species`, feature keys are `species:TAXID`, and each
sample is normalized to sum to one at that rank. Rows at other ranks are
filtered out rather than flattened or counted as independent taxa. Precision,
recall, F1 and L1 error use the normalized rank-specific profiles. False-positive
taxa are predicted positive `species:TAXID` features with zero truth abundance.

Weighted and unweighted UniFrac are defined only for the fixed synthetic tree in
`tools/evidence/fixtures/e5/taxonomy_tree.json`. Non-root branches have unit
length; internal-node mass is the sum of evaluated-rank descendant mass. The
report records the exact formulas, the root exclusion and the zero/zero
convention. These definitions must not be generalized to an official CAMI tree
without a new fixed fixture and parity run.

The report checks duplicate taxon rows, missing rank rows, zero rows, truth
samples missing from predictions, extra prediction samples, all-zero
predictions, negative/NaN/infinite values and taxonomy-tree mismatches. Counts,
sample IDs and taxon IDs must match exactly; floating values use
`abs(delta) <= 1e-12 + 1e-12 * abs(expected)`. A truth sample without a prediction
is scored as an empty prediction. A prediction sample without truth is reported
and left unscored. The existing reader rejects all-zero profiles, so the harness
converts only that known prediction case to a zero profile without changing
reader semantics.

This harness is evaluator software evidence only. Official CAMI data, OPAL and
AMBER were unavailable and were not run. A passing synthetic report is not
official evaluator parity, biological evaluation, workflow validation or E5
closure; E5 remains open.

### Failure classes

Truth or input missing; tool or database missing; execution failure; invalid
profile or bin format; evaluator unavailable; evaluator parity failure;
workflow/CLI mismatch; incomplete sample coverage; insufficient resources;
licence restriction.

### Required artifacts

Scenario manifest, truth checksums, immutable external storage references,
three native output sets, evaluator reports, per-sample/rank/bin metrics,
confusion matrices, MAG quality tables and failure logs.

## E9: external usability

### Status

`not_started`. The study-pack generator and fail-closed preflight are available,
but no participants have been recruited, no tasks have been attempted and no
completion is recorded. Preparation tooling is not usability evidence.

### Executable preparation

Generate a new, empty study pack with:

```console
python tools/evidence/e9.py generate-pack --output-dir /tmp/thetaverse-e9-pack
```

The generator refuses to overwrite a non-empty directory. It writes participant
instructions, four task definitions, a header-only observation table, a result
checker contract, a severity rubric, a summary template and a manifest whose
status is `not_started` with explicit blockers. It never creates participant rows.

Run the preflight with a full commit SHA, or with an artifact reference plus its
SHA256:

```console
python tools/evidence/e9.py preflight --artifact-ref <full-commit-sha> --check-network
python tools/evidence/e9.py preflight --artifact-ref <artifact-url> --artifact-sha256 <sha256> --check-network
```

`--check-network` is optional and explicitly reported. When supplied it performs
read-only HTTP GET availability checks of the public source repository, documentation hosting and
package index entry points; it does not install, publish or mutate any service. Redirects
are not followed, and any final URL is revalidated against HTTPS and the approved
host set. Without that flag, availability is unverified and preflight is
`blocked`. A missing fixed artifact/commit, a branch name, an unpinned artifact,
an invalid entry point or any unavailable entry point also fails closed. A
`ready` preflight establishes only entry-point reachability and a fixed
reference, not installation success or study completion. Report outputs refuse
to overwrite existing files unless `--force` is supplied.

### Question

Can non-core users install the fixed artifact and complete the intended tasks
without developer intervention?

### Participants

Recruit two to three non-core developers. Record background, consent and the
fixed commit or hash-pinned artifact. Public installation links must work before
the test.

### Tasks

1. Install in a clean environment.
2. Complete the read-based tutorial.
3. Complete the assembly/MAG tutorial.
4. Import an external result and run downstream statistics.

Observers record without coaching. Every help request is logged.

### Proposed acceptance criteria

- At least two of three participants complete all tasks.
- Completed-task result agreement: 100%.
- Zero unresolved critical errors.
- Installation success, task time, help requests and error severity are reported
  in full.
- At least one path must execute a complete workflow to support L4; a plan or
  reporter import is insufficient.

### Failure classes

Participant unavailable; environment or installation failure; tutorial or
documentation defect; missing data or tool dependency; task failure; result
mismatch; critical usability issue; protocol deviation.

### Required artifacts

Protocol, anonymised participant IDs, environment manifest, install logs,
consented screen or terminal records, task/time/help/error tables, result
checker report and limitations statement.

## Wastewater main case

### Status

`not_assessed`. The readiness checker and preregistration template are available,
but no qualifying manifest/metadata cohort has been supplied. No biological
independence, treatment effect or validation result is inferred.

### Executable preparation

Use the empty checker templates at
`tools/evidence/templates/wastewater_manifest_template.tsv` and
`tools/evidence/templates/wastewater_metadata_template.tsv`, then run:

```console
python tools/evidence/wastewater.py check --manifest <manifest.tsv> --metadata <metadata.tsv>
python tools/evidence/wastewater.py preregistration-template --output <preregistration.md>
```

The checker requires the declared manifest and metadata columns, unique
`sample_id` values within each file, matching ID sets, complete site/season/depth/
batch values, complete subject/timepoint/replicate/coassembly and host/database
traceability fields, valid paired-read SHA256 values, coverage of influent,
treatment, effluent and receiving-water stages, and a `cohort=validation` flag.
At least 30 samples must be explicitly declared `independent_sample=true` (or
`yes`/`1`). Unique IDs alone are never counted as biological independence.
Repeated `subject_id`, `coassembly_id`, checksums or collection keys are warnings
for human review, not automatic proof of dependence or duplication.

The three statuses are `ready_for_preregistration` (all declared metadata
prerequisites pass), `blocked` (supplied inputs fail one or more prerequisites) and
`not_assessed` (inputs were not supplied). `ready_for_preregistration` is not
approval to interpret treatment effects. Each assessment records the checker
version, UTC assessment time and SHA256/byte identity of both input TSV files.
Report outputs refuse to overwrite existing files unless `--force` is supplied,
and output/input path collisions are always rejected. The checker verifies only
that a `cohort=validation` flag is present; validation-cohort size, power and
stage coverage remain unassessed and must be justified in the preregistration.

### Question

Do treatment stage, site, season and depth explain ARG burden and mobility
evidence after sequencing depth, batch and sampling dependence are controlled?

### Cohort

At least 30 independent samples covering influent, treatment, effluent and
receiving water. The per-stage minimum must be justified by a pre-registered
power analysis. An independent validation cohort is required.

### Procedure

1. Pre-register H1–H4, endpoints, models, minimum detectable effect and
   replication criteria.
2. Validate sample independence, pairing, coassembly groups and batch structure.
3. Run QC, host removal and the A/B workflows with fixed databases.
4. Build sample–contig–gene–MAG–ARG–MGE–evidence relations.
5. Report total ARG, same-contig MGE-associated ARG and same-MAG or host-linked
   ARG separately.
6. Use sample as the statistical unit and control depth, season, site, batch
   and treatment.
7. Apply BH-FDR and report effect sizes with 95% confidence intervals.
8. Include housekeeping genes and random-relation negative controls.
9. Run sensitivity analyses for MAG quality, database version and relation
   status.
10. Replicate the primary result in the independent cohort.

### Proposed acceptance criteria

- Sample count: at least 30, with per-stage power justification.
- Metadata, checksum, tool and database traceability: 100%.
- No unreported dangling relation; evidence type and status retained.
- Primary test: pre-registered BH `q < 0.05` with effect size and 95% CI.
- Negative controls: no systematic false positive; otherwise pause biological
  interpretation.
- Independent validation: pre-registered direction and effect/ranking criterion.

A negative H1–H4 result is valid. It must not be rewritten as confirmation of a
positive hypothesis.

### Failure classes

Cohort unavailable; incomplete metadata; insufficient independence; batch
confounding; insufficient power; workflow failure; missing annotation;
insufficient evidence level; model misspecification; negative-control failure;
failed independent replication.

## Current blockers

- CAMI raw reads, truth and evaluator assets are not present.
- The complete external toolchain and fixed databases are not available.
- No external usability participants are recorded; no fixed artifact/commit has
  passed preflight and public source repository, RTD and package index availability has not been
  verified by an E9 network check.
- No qualifying wastewater or independent validation cohort has been supplied to
  the readiness checker.
