# Real-data MAG runbook

Use this runbook to compare a real paired-read MAG slice across direct CLI,
ThetaVerse component adapters and an independent baseline. It covers what to
preregister, what may execute, how to diagnose failure and when to stop.

The current real P1a pilot is blocked. The
[evidence record](../../developer/dev-real-mag-evidence-2026-12-05.md) lists the
missing tools, databases, container runtime, real reads and independent baseline.
This page does not assert that a positive real workflow has completed.

The user workflow is in sections 1–13. Preflight and L3/L4 boundaries remain in
the advanced appendices. `tools.evidence.mag_pilot` validates preregistration,
runs declared commands and collects evidence; it is not a MAG workflow executor.

## 1. Declare the data state and execution mode before reading anything

| State | What it can establish | What it cannot establish |
| --- | --- | --- |
| `synthetic_teaching_data` | Reader, object, statistical and bundle contracts | Tool equivalence or biology |
| `archived_public_annotation_case` | Re-import, relation and provenance round-trip for an existing public genome annotation | Assembly, binning, abundance or enzyme activity |
| `real_workflow_pilot` | Direct CLI, wrapper and baseline behavior on fixed real inputs | Biological validity without an independent evaluation |

Record whether the project is per-sample assembly or coassembly. A coassembly
has one assembly scope and multiple sample contributors; it does not create
independent genome reconstructions for every sample.

The current P1a target is one real paired-read, short-read, single-sample,
depth-based binning slice. Multi-sample coassembly is not implemented in
reference B and is not part of this runbook's pilot claim.

Set `execution_mode` explicitly:

- `container` is mandatory for `real_workflow_pilot`. The declared runtime must
  actually launch the positive paths with the immutable image digest.
- `host` is only for an explicitly marked `synthetic_contract_test`. It is invalid
  for a real pilot.

A digest without runtime execution is not container evidence. Do not claim
container reproducibility until the runtime path is enforced and exercised.

## 2. Preregister the exact pilot before execution

Create a versioned `pilot.json` before running tools or inspecting outputs. The
implemented harness schema is `thetaverse.mag-pilot/v1`. The object below is the
required shape; every `<...>` value is a deliberate blocker that you must replace
with reviewed, real evidence. It is not a runnable positive workflow.

```json
{
  "schema": "thetaverse.mag-pilot/v1",
  "run_id": "mag-p1a-<accession>-<date>",
  "contract_ids": ["mag.validate_inputs", "mag.qc", "mag.relations", "mag.bundle"],
  "required_contract_ids": ["mag.validate_inputs", "mag.qc", "mag.relations", "mag.bundle"],
  "data_state": "real_workflow_pilot",
  "execution_mode": "container",
  "profile": "short_read_single",
  "sample_accession": "<public-accession>",
  "data_license": "<explicit-license>",
  "inputs": [
    {"path": "<R1.fastq.gz>", "sha256": "<64-hex>", "role": "R1"},
    {"path": "<R2.fastq.gz>", "sha256": "<64-hex>", "role": "R2"}
  ],
  "pairing": {
    "layout": "paired_end",
    "sample_accession": "<public-accession>",
    "r1_role": "R1",
    "r2_role": "R2",
    "method": "full_fastq_records"
  },
  "container": {
    "runtime": "<docker|podman|singularity|apptainer>",
    "image": "<registry/image@sha256:...>",
    "image_digest": "sha256:<64-hex>"
  },
  "tools": [
    {"name": "fastp", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "megahit", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "bowtie2-build", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "bowtie2", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "samtools", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "jgi_summarize_bam_contig_depths", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "metabat2", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "checkm2", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "drep", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "coverm", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "gtdbtk", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "prodigal", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"},
    {"name": "gunc", "path": "<path>", "sha256": "<64-hex>", "version": "<version>"}
  ],
  "databases": [
    {
      "name": "gtdbtk",
      "path": "<database-path>",
      "sha256": "<content-identity>",
      "version": "<release>",
      "structure_check": {"kind": "required_files", "files": ["<required-relative-file>"]}
    },
    {
      "name": "checkm2",
      "path": "<database-path>",
      "sha256": "<content-identity>",
      "version": "<release>",
      "structure_check": {"kind": "required_files", "files": ["<required-relative-file>"]}
    },
    {
      "name": "gunc",
      "path": "<database-path>",
      "sha256": "<content-identity>",
      "version": "<release>",
      "structure_check": {"kind": "required_files", "files": ["<required-relative-file>"]}
    }
  ],
  "parameters": {"threads": "<positive-integer>", "seed": "<integer>"},
  "paths": {
    "direct_cli": {
      "argv": ["<declared-tool>", "<fixed-arguments>"],
      "outputs": [{"name": "<logical-output>", "path": "<relative-output>", "comparison": "json_tolerance"}]
    },
    "thetaverse_adapter": {
      "argv": ["<declared-tool>", "<fixed-arguments>"],
      "outputs": [{"name": "<logical-output>", "path": "<relative-output>", "comparison": "json_tolerance"}]
    },
    "independent_baseline": {
      "argv": ["<declared-tool>", "<fixed-arguments>"],
      "outputs": [{"name": "<logical-output>", "path": "<relative-output>", "comparison": "json_tolerance"}]
    }
  },
  "quality_table": {
    "path": "quality.tsv",
    "format": "tsv",
    "marker_evidence_complete": true
  },
  "normalization": {"text": ["normalize_newlines"]},
  "tolerances": {"absolute": 0.0, "relative": 0.0},
  "acceptance": {
    "output_comparison": "all_declared_outputs",
    "negative_controls": "all_nonzero",
    "tolerances_locked": true
  },
  "negative_controls": [
    {"name": "missing-input", "argv": ["<declared-tool>", "--bad-input"], "expected_nonzero": true, "expected_reason": "missing-input"},
    {"name": "invalid-pairing", "argv": ["<declared-tool>", "--bad-pair"], "expected_nonzero": true, "expected_reason": "invalid-pairing"}
  ],
  "project_bundle": {
    "path": "thetaverse_adapter/project.thetaverse",
    "self_contained": true,
    "manifest_sha256": null
  }
}
```

Complete the preregistration with all of the following before validation:

- sample accession, sequencing layout, expected insert size and data license;
- real R1/R2 byte sizes and SHA256 values; the harness validates every FASTQ
  record, pair order, mate identifiers, sequence/quality lengths and truncation;
- all thirteen tool paths, versions and SHA256 values;
- Taxonomy, quality and chimerism paths, versions, content identity and executed
  `structure_check` results. The built-in check requires named regular files and
  optional directories; a non-empty directory alone is rejected. It is not a
  substitute for an upstream database compatibility validation when one is
  required;
- runtime, image reference, immutable digest and proof that the runtime is
  available;
- direct CLI, ThetaVerse component-adapter and independent-baseline argv, plus
  every effective parameter, thread count, seed and resource limit;
- declared outputs, schemas, IDs, units and stage mapping;
- normalization rules and per-field numerical tolerance;
- negative controls for missing input, invalid pairing, tamper-resume and
  corrupt bundles, plus the broader protocol matrix required for real evidence;
- intended `pass_scope` and evidence level.

Do not fill these fields after seeing results. A missing tool, database,
container/runtime, input, license or baseline keeps the pilot `blocked`.

Validate without executing the positive workflow:

```bash
python -m tools.evidence.mag_pilot validate \
  --spec pilot.json --output-dir newdir
```

The harness has contract tests, but neither a template nor a test pass is
real-run evidence. A `blocked` validation exits 2 and must not launch the positive
workflow. An `inventory_complete` validation means only that preregistration,
input and inventory gates passed; it keeps `execution_authorized=false` and
`scientific_evidence=false`. QC, relation and bundle contracts remain pending
until their outputs exist.

## 3. Fix the three paths and their comparison rules

Use the same real input and effective stages for all three paths:

1. **Direct CLI** — literal upstream commands with pinned versions.
2. **ThetaVerse component adapters** — record resolved executable, database and
   effective arguments. Dereplication and abundance are adapter stages, not
   reference-B-supported stages.
3. **Independent baseline** — pin a workflow baseline before
   execution, including its version and container/environment identity.

The harness rejects an empty, placeholder or byte-identical baseline command, but
it does not parse a MAG stage graph. Review the preregistered stage mapping
separately; three zero exits do not prove stage equivalence.

All three paths must declare the same logical output names and comparison modes.
Compare IDs, membership, integer counts, schemas and units exactly unless a format
conversion is explicitly part of the contract. Floating-point tolerances must be
preregistered. Never normalize away changed thresholds, database versions, row
order, missing rows or missing outputs.

## 4. Execute explicitly and record resources

Only after validation passes and you have reviewed the fixed specification, run
the positive workflow with explicit consent:

```bash
python -m tools.evidence.mag_pilot run \
  --spec pilot.json --output-dir newdir --allow-execute
```

Use a new output directory for a new preregistration. Preserve raw stdout,
stderr, exit codes, resolved argv, logs and all declared outputs. Compute SHA256
for every output. In container mode, retain the runtime launch record and resolved
image identity; a host subprocess does not satisfy P1a-G3.

Record resources for each path and, where exposed, each stage:

| Resource | Required record |
| --- | --- |
| Wall time | start/end or elapsed seconds |
| Peak RSS | `peak_rss_bytes` with method, or `resource_measurement="unavailable"` |
| Disk usage | `disk_usage_bytes` for declared outputs and relevant work/temp directories |
| Compute setting | threads, seed, CPU/GPU if relevant and resource limit |

Do not infer resource use from a successful exit. If a measurement is missing,
keep it missing and state the limitation.

## 5. Interpret status without widening the claim

| State | User action |
| --- | --- |
| `blocked` | Stop. Read `blockers.tsv`, fix prerequisites and validate a new preregistration; no positive workflow should have run. |
| `inventory_complete` | Treat as validation-only. Confirm `execution_authorized=false` and `scientific_evidence=false`; do not run without separate authorization. |
| `failed` | Preserve logs and outputs, identify the failed P1a gate, and do not report a pass. |
| `passed` | Report only the persisted `pass_scope` for this fixed sample, execution mode and contract. |

`partial` means an interrupted or incomplete run. It is not a pass. A P1a pass
covers wrapper fidelity and the evidence-bundle contract on one preregistered
real paired-read sample, with the declared execution mode actually exercised. It
does not establish complete Workflow B, tool accuracy, biological validity,
E4/E5/E9 closure or L3/L4 evidence.

## 6. Run negative controls and check for side effects

Preregister controls for missing tools/databases/container/runtime/input/license,
invalid `execution_mode`, duplicate input contents, malformed or truncated pairs,
checksum mismatch, wrong identity, failed database structure check, non-zero
exits, malformed or missing outputs, undeclared normalization, out-of-tolerance
results, stale/tampered cache, tamper-resume rejection and corrupt or non-portable
bundle payloads after relocation.

Each control must fail for the expected reason and must not execute the positive
workflow when the failure is a prerequisite failure. An unexpected success is a
failed pilot. Keep the control report beside the positive-run report.

## 7. Resume only through verified execution identity

Keep the original specification and run directory together. Resume only through
the harness's declared resume mechanism:

```bash
python -m tools.evidence.mag_pilot run \
  --spec pilot.json --output-dir newdir --resume
```

Do not copy cached outputs into a new run directory or edit a manifest to force a
hit. Resume must verify the specification, input, tool, database, container,
`execution_mode` and artifact hashes before reuse. A mismatch, missing file or
checksum change invalidates resume. The tamper-resume negative control must be
rejected for that reason.

If the installed harness has no resume entry point, start a new directory and
record the rerun as non-resumed. If a partial run cannot be resumed safely,
record `failed`; if prerequisites are no longer valid, record `blocked` before
any new positive execution.

## 8. Map identifiers explicitly

Create a versioned mapping table before joining reports.

| Entity | Required identifier | Scope |
| --- | --- | --- |
| Sample | `sample_id` | Sequencing unit |
| Assembly | `assembly_id` | One assembly event |
| Assembly contributor | `sample_id` + `assembly_id` | Coassembly membership |
| Contig | `contig_id` | Assembly-local sequence |
| MAG | `genome_id` | Bin and assembly scope |
| Gene | `gene_id` | Contig coordinate system |
| Function | `feature_id` | Database and version |

Never align reports by row order. Preserve the original tool identifier beside
the canonical project identifier. Reject duplicate keys, orphan joins and
coordinate-system mismatches before constructing a project.

A useful mapping table has one row per source identifier and records the source
file, source column, original identifier, canonical identifier, entity type and
mapping reason. Keep it with the run manifest so a later reader can reproduce
every join.

## 9. Accept each reader output on its own terms

For every imported table, check:

- raw header and selected column;
- row unit, such as MAG, sample or query–reference pair;
- measurement type and unit;
- duplicate and missing keys;
- zero versus missing values;
- tool version and database version;
- provenance and loss report.

Quality percentages must be finite and in `[0, 100]`. ANI counts must be
non-negative integers. Explicit AF must agree with `matches / fragments`.
Requesting `min_gene_frac` requires an explicit `gene_frac` column with valid
values for every row; AF is not a silent substitute. Long-form abundance tables with
several metrics must select a metric explicitly; duplicate sample–feature rows
are not silently summed in strict mode.

Reader acceptance means the file matches the supported schema. It does not mean
the tool ran correctly or that its biological output is accurate.

## 10. Keep retained and excluded MAGs visible

Apply quality thresholds before abundance normalization. Export both the
retained and excluded MAG lists with the reason for each decision. A quality
score is not a complete MIMAG certification. Missing rRNA, tRNA or strain
heterogeneity evidence remains `insufficient_evidence`.

Record the completeness and contamination thresholds, the quality-score cutoff,
the ANI/AF thresholds and whether gene fraction was available. Run a sensitivity
analysis when the retained set changes. Adding a MAG back can change every
relative abundance because the denominator changes.

## 11. Define the abundance comparison

State the experimental unit, dependence structure, zero policy, distance,
permutation scheme, hypothesis family and FDR procedure. For a coassembly,
record the shared assembly scope and do not describe the samples as independent
genome reconstructions.

Percent of retained-MAG TPM is not percent of the original community. Keep the
TPM table, retained-MAG list and normalization step beside the result. Distinguish
an observed zero from a structural zero or a missing measurement.

For a group comparison, report the effect size and permutation design beside the
p-value. A fixed seed makes a computation reproducible; it does not repair a weak
sampling design or make permutation labels independent when assembly scope is
shared.

## 12. Build the project and export a self-contained bundle

Construct sample, assembly, contig, MAG, gene and function entities from explicit
tables. Keep `contributes_to`, `contains`, `located_on`, `binned_into` and
`annotated_as` as distinct relation types. Inspect the semantic loss report
instead of filling missing context with plausible values.

`trace_entity` is connected-component navigation. Use `mag_feature_context` for
MAG–contig–locus–function paths. Preserve the relation status and evidence ID in
every exported path.

Choose the bundle mode deliberately:

- Use `metadata-only` when artifact payloads remain external. Artifact paths are
  redacted labels, not portable references.
- Use `self-contained` when payloads must move with the bundle. Register the
  artifacts, record checksums, copy payloads under `artifacts/`, and verify
  existing checksums before export.

For P1a-G5, move or copy the self-contained bundle to a temporary directory and
reload it there. Compare:

- entities, relations and evidence across original and relocated reloads;
- assay matrices, axes and `obsp` distances;
- project tables and their metadata;
- provenance topology;
- artifact sets, relative paths and integrity;
- loss report and local provenance sidecar.

Machine-local absolute paths belong in the local provenance sidecar, not in the
portable bundle. A failed payload copy, same-path-only reload or integrity check
is a failed export, not a reason to relabel the bundle self-contained.

## 13. Hand off the result with its limits

Give the next analyst the identifier map, accepted input inventory, retained and
excluded MAG lists, preregistration, three-path comparison, negative-control
report, resource record, analysis settings, exported project, run manifest and
local provenance sidecar. State the data state, execution mode, final status,
`pass_scope` and unresolved evidence gaps in the same handoff.

If the run is still `blocked`, hand off the blocker report and the missing
prerequisites instead of a result. Do not install substitutes, use generated
fixtures as real reads, invent a digest or promote an `inventory_complete` report
to execution authorization.

Continue to {doc}`04-export-reload` for the synthetic capstone or
{doc}`05-public-mag-case` for an archived annotation example. Neither replaces the
validation gates below. See the [troubleshooting guide](../../troubleshooting/index.ipynb)
for execution-mode, runtime, pairing, database, declared-only, tamper-resume and
moved-bundle failures.

## Appendix A: advanced preflight

Run the fail-closed preflight from the repository root only when preparing a real
pilot:

```bash
python -m tools.evidence.mag_preflight \
  --output-dir .build/mag-p1a-preflight-thirteen-tool \
  --profile single \
  --container-digest sha256:REPLACE_ME \
  --input /path/to/reads_R1.fastq.gz \
  --input /path/to/reads_R2.fastq.gz
```

An `inventory_complete` preflight requires executed tool probes, non-empty
databases, a non-placeholder container digest and at least two distinct non-empty
input SHA256 contents with distinct paths. Different paths with identical content
do not count as two inputs. `--no-probe` is inventory-only and cannot be
`inventory_complete`. Every report sets `execution_authorized=false` and
`scientific_evidence=false`. Keep the output directory outside declared inputs,
tool files and databases; protected identities are rechecked after report writes.

Database structure, database version, full-length read pairing and actual
container-runtime execution still require pilot checks. An `inventory_complete`
preflight is not wrapper fidelity, tool accuracy, container reproducibility, L3
or L4 evidence. Missing tools, databases, runtime/digest or input checksums keep
the pilot blocked. See the [P1a preflight protocol](../../developer/mag-p1a-preflight.md).

## Appendix B: advanced L3/L4 validation gates

Keep these gates separate; do not collapse them into one successful notebook run.

1. Synthetic contract tests.
2. Reader acceptance on real tool outputs.
3. Direct CLI versus ThetaVerse component adapters on identical inputs and
   versions.
4. Independent workflow baseline with a pinned version and environment.
5. Community-challenge, mock-community or real-data accuracy evaluation.
6. External usability study.

Same-MAG membership is not confirmed host, CAZyme annotation is not enzyme
activity, and co-occurrence is not co-location. The
[real pilot protocol](../../developer/mag-p1a-pilot-protocol.md) defines the
three-way comparison, P1a-G0 through P1a-G7 gates and `pass_scope`.

## Existing case material

- The synthetic report-to-bundle chain starts at the
  [MAG learning path](index.ipynb).
- The archived public genome case is
  <a href="../advanced/MuThetaData/trace-cazyme-evidence-in-a-public-mag.html">archived public genome annotation notebook</a>.
  The source assembly was deposited as a MAG, but MAG status was not assessed.
  The maintained site walkthrough is {doc}`05-public-mag-case`; it models an
  archived Assembly and does not claim a validated MAG. The
  [case validation record](../../developer/mag-public-case-validation-2026-12-05.md)
  lists asset hashes and boundaries. Native hashes remain recorded-only and the
  data license remains unresolved.
- The planned paired-read profile is
  <a href="../advanced/Metagenome-Workflows/primary-analysis-from-paired-reads.html">primary-analysis-from-paired-reads guide</a>.
  It is not a completed reference workflow.
