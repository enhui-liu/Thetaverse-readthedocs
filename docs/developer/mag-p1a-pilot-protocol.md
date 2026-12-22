# MAG P1a real pilot protocol

Date 2026-12-05. P1a is a **depth-based MetaBAT2, short-read,
single-sample minimal real slice**. It is not the complete Workflow B, a
multi-sample coassembly, a tool-accuracy benchmark or a biological validation.
The current real-environment status is `blocked`; no positive workflow has run.

The `tools.evidence.mag_pilot` harness is a preregistration validator, declared
command runner and evidence collector. It is **not a MAG workflow executor**: it
does not implement assembly, binning, QC or the scientific stage graph, and it
does not turn declared commands into a validated workflow. The current real
specification remains `blocked`; implementation and contract tests are not
evidence of a real run.

## Objective and scope

Compare direct CLI, ThetaVerse component adapters and an independent baseline
on one fixed real paired-read sample. Wrapper fidelity and tool accuracy are
separate questions. A successful wrapper run does not establish genome recovery
quality, biological validity or L3/L4 evidence.

The fixed slice is:

```text
real R1/R2 -> fastp -> MEGAHIT -> bowtie2-build -> bowtie2 -> samtools
-> jgi_summarize_bam_contig_depths -> MetaBAT2 -> CheckM2 + GUNC
-> dRep -> CoverM -> GTDB-Tk -> Prodigal
```

Host removal, alternative binners, assembly refinement, dbCAN/functional
annotation, multi-sample coassembly and strain analysis are outside this slice.
If any is added, issue a new preregistration and dependency inventory before
execution; do not extend a failed or completed run after seeing results.

Reference B is not a complete P1a execution path. Its planning metadata declares
`dereplication/dRep`, `abundance/CoverM` and `multi-sample coassembly` under
`not_implemented_stages`, and the corresponding dRep/CoverM capability contracts
have `reference_profile_support=false`. The P1a ThetaVerse path therefore uses
component adapters for the declared stages, not an unqualified claim that
reference B implements the whole slice.

## Execution mode and container boundary

Every specification must declare `execution_mode` as exactly one of:

- `container` — required for `data_state="real_workflow_pilot"`. Each positive
  path must actually be launched through the declared runtime and immutable
  image digest. Record the runtime identity/version, resolved image digest,
  launched command, exit code and logs. Recording a digest without launching the
  runtime does not satisfy P1a-G3.
- `host` — reserved for an explicitly marked `synthetic_contract_test`. It is
  invalid for a real pilot and cannot support a container-reproducibility claim.

A container digest is identity metadata, not proof of container execution. The
harness requires the image reference to contain the exact declared digest,
probes the declared runtime/image before launch, mounts evidence read-only and
rechecks protected identities after execution. Those controls are software
contracts until a real container run exercises them; do not claim container
reproducibility from contract tests. A host run remains host-subprocess evidence
even when the specification contains a container digest.

## Fixed real inputs and environment

Before execution, record all of the following in the pilot specification.

- one public sample accession, sequencing layout, expected insert size and data
  license/redistribution status;
- real, non-empty R1 and R2 FASTQ files with SHA256, byte size and verified mate
  pairing;
- full-length paired-read validation across every record in both files: equal
  record counts, corresponding order, compatible mate identifiers and no
  truncated mate;
- all thirteen executable paths, version-probe output and SHA256;
- all three database paths, versions, content identity and a successful
  `structure_check` with named regular files or directories, for example
  `{"kind":"required_files","files":["marker",{"path":"other","min_bytes":1}],"required_directories":["taxonomy"]}`;
  a non-empty directory alone is not structure evidence. The built-in filesystem
  check does not by itself prove upstream database compatibility;
- an immutable container image digest and an available runtime when
  `execution_mode="container"`;
- every effective parameter, thread count, seed and resource limit;
- the independent baseline software version and container/environment identity;
- output declarations, normalization rules, numerical tolerances and negative
  controls.

Do not use a stub, synthetic subset, generated fixture or renamed tutorial file
as a real pilot input. Two paths with identical content are not two distinct
reads: preflight deduplicates inputs by SHA256, not by filename. Content
deduplication and full-length pairing are separate checks; both are required.

### Thirteen required tools

| Tool | P1a role |
| --- | --- |
| `fastp` | paired-read quality control |
| `megahit` | single-sample assembly |
| `bowtie2-build` | assembly index construction |
| `bowtie2` | read mapping to the assembly |
| `samtools` | alignment sorting and BAM handling |
| `jgi_summarize_bam_contig_depths` | contig depth table for binning |
| `metabat2` | depth-based MetaBAT2 binning |
| `checkm2` | genome quality assessment |
| `drep` | dereplication |
| `coverm` | sample-by-MAG abundance |
| `gtdbtk` | MAG taxonomy |
| `prodigal` | gene calling |
| `gunc` | chimerism assessment |

### Three required databases

| Database | Typical environment variable | Required evidence |
| --- | --- | --- |
| GTDB-Tk | `GTDBTK_DATA_PATH` | release/version, structure check, path and content identity |
| CheckM2 | `CHECKM2DB` or `CHECKM2_DATA_PATH` | version, structure check, path and content identity |
| GUNC | `GUNC_DB` | version, structure check, path and content identity |

A successful preflight version probe or a non-empty directory is inventory
evidence only; it does not prove database compatibility or structure. The
container must be pinned by digest, not by a mutable tag such as `latest`, and
container mode must probe and launch that exact image reference.

## Pilot specification and CLI

The harness uses schema `thetaverse.mag-pilot/v1`. The specification must
contain real-input identity, license, `execution_mode`, container identity,
tool/database hashes, database versions and structure-check evidence, three-path
argv, declared outputs and units, normalization, tolerance and negative controls.
When `mag.qc` is required, declare the quality-table postcondition as
`{"path": "quality.tsv", "format": "tsv", "marker_evidence_complete": true}`;
the path is relative to the ThetaVerse adapter output directory. Canonical
`contract_id` or `contract_ids` values are audited against
`thetaverse.capabilities.capability_contracts()`. A real pilot should declare
`required_contract_ids` containing `mag.validate_inputs`, `mag.qc`,
`mag.relations` and `mag.bundle`; when supplied, this list must include those four
enforced contracts. P1a-G1 enforces `mag.validate_inputs` against the real files
and full-pair report. `mag.qc`, `mag.relations` and `mag.bundle` are
postconditions: validation reports them as pending, and the run evaluates them
only after the declared quality table, project and bundle exist. Pending is not
passed. The remaining eight contracts are `declared_only`. Validation must not
silently fill in missing identity or scientific settings.

```bash
python -m tools.evidence.mag_pilot validate \
  --spec pilot.json --output-dir newdir

python -m tools.evidence.mag_pilot run \
  --spec pilot.json --output-dir newdir --allow-execute

python -m tools.evidence.mag_pilot run \
  --spec pilot.json --output-dir newdir --resume
```

Use a new output directory for each preregistration. `validate` performs the
fail-closed inventory and contract checks without running the positive workflow.
`run` may execute only after P1a-G0/P1a-G1 pass, the execution mode is valid and
`--allow-execute` is explicit. When prerequisites are missing, both commands
report `blocked`, exit 2 and do not execute the positive workflow. A started run
with a failed execution or acceptance gate reports `failed` and exits non-zero.
Only a run that passes every applicable gate reports `passed`.

## Three-way comparison

Run the same declared stages through:

1. **Direct CLI** — literal upstream commands and pinned versions.
2. **ThetaVerse component adapters** — the corresponding runner calls, with
   resolved executable, database and effective arguments recorded. Do not label
   dRep/CoverM stages as reference-B-supported.
3. **Independent baseline** — a pinned an independent pinned reference workflow configuration, or
   another baseline fixed before execution. Record its versions and any declared
   stage mapping; do not compare different scientific stages under one label.

The harness rejects an empty, placeholder or byte-identical baseline argv, but it
does not parse or execute a MAG stage graph. Preregistered stage mapping and
scientific equivalence therefore remain review evidence; three zero exits alone
do not establish them.

For each path retain raw stdout, stderr, exit code, resolved argv, logs and every
declared output. Compute SHA256 for every output. Compare only preregistered
fields. IDs, row order, units, database version, filtering thresholds and missing
outputs must not be normalized away. Normalize only declared fields such as
timestamps, temporary absolute paths and thread scheduling metadata.

Numerical tolerances must be declared per field before execution. Exact identity
is required for identifiers, membership and integer counts unless a documented
format conversion is part of the contract. A floating-point tolerance is not
permission to hide changed thresholds, missing rows or different tool versions.

## Negative controls

Each control must declare its expected outcome and the positive-workflow side
effects that must not occur. The executable harness currently enforces a minimum
matrix of `missing-input`, `invalid-pairing`, `tamper-resume` and `corrupt-bundle`;
the broader protocol matrix below remains required evidence for a real pilot and
is not silently marked complete by those four checks. At minimum cover:

- missing tool, database, container digest/runtime, real input, license or baseline;
- invalid `execution_mode`, including `host` for a real pilot;
- duplicate input contents, malformed or truncated pairs and checksum mismatch;
- placeholder digest, wrong tool/database identity, failed database structure
  check and undeclared parameter;
- non-zero tool exit, malformed output and missing declared output;
- undeclared normalization or out-of-tolerance comparison;
- stale, missing or tampered cached output, including a tamper-resume control;
- missing, corrupt or non-portable self-contained bundle payload after relocation.

A control passes only when the harness rejects it for the declared reason. A
negative control that unexpectedly succeeds is a failed pilot, not a reason to
weaken the control.

## Acceptance gates

These **P1a-G0 through P1a-G7** are P1a execution gates. They are distinct from
the framework plan's G0–G5 validation-data gates and do not close those framework
gates.

| Gate | Requirement | Required record |
| --- | --- | --- |
| P1a-G0 | Preregistration is complete and immutable: real input/license, execution mode, thirteen tools, three databases, container/runtime, baseline, argv, outputs, normalization, tolerance and controls | validated `thetaverse.mag-pilot/v1` specification |
| P1a-G1 | Real paired inputs are non-empty, content-distinct and paired across the full files; tool versions, database versions/structure checks, container identity and baseline inventory are present | accession/layout record, R1/R2 SHA256 and byte sizes, full-pair report, tool/database/container identities and `mag.validate_inputs` checker result; QC/relation/bundle contracts remain pending |
| P1a-G2 | Positive execution is explicitly authorized | `--allow-execute` record; `inventory_complete` alone never authorizes execution |
| P1a-G3 | All three declared command paths launch with the pinned identities and exit zero; container mode actually launches the probed runtime/image | raw logs, exit codes, resolved argv, runtime/image probe and launched output inventory; this does not prove stage-graph equivalence |
| P1a-G4 | Declared outputs are registered and compared across all three paths; the declared QC table satisfies `mag.qc` when required | hashes, schema/ID/unit checks, preregistered numeric comparison and QC checker result |
| P1a-G5 | A declared self-contained project bundle still reloads with artifact integrity after being moved to a temporary directory; `mag.relations` and `mag.bundle` pass | source and temporary paths, moved-bundle reload, per-artifact inventory/hashes, relation semantics and integrity report |
| P1a-G6 | Every applicable negative control fails closed for the expected reason, including tamper-resume rejection | control outcomes and absence of positive side effects |
| P1a-G7 | Evidence boundaries, failure state and resource measurements are recorded | `pass_scope`, wall time, peak RSS or explicit `unavailable`, `disk_usage_bytes` and loss report |

P1a-G0 through P1a-G7 establish only the declared software/evidence contract on
this sample. CAMI truth, mock-community accuracy, real-data biological validation
and external usability require separate evidence.

## State machine and `pass_scope`

| State | Meaning | Exit behavior |
| --- | --- | --- |
| `blocked` | A prerequisite or contract is missing/invalid before positive execution | exit 2; no positive workflow |
| `inventory_complete` | Validation-only preregistration/inventory threshold; `execution_authorized=false` and `scientific_evidence=false` | validation success only; no execution authorization |
| `failed` | Execution started, or a started run's output/gate/control failed | non-zero; preserve failure artifacts |
| `passed` | Every applicable P1a-G0 through P1a-G7 gate passed for the fixed specification | success only within `pass_scope` |

`partial` is progress information for an interrupted or incomplete run, not a
passing state. Resume only through the harness's declared mechanism and only
when the specification, input, tool, database, container, `execution_mode`,
terminal-report integrity and artifact hashes still match. A mismatch must
invalidate reuse. Editing the report, gates or execution records, or deleting an
artifact record, is tampering rather than a cache miss. If a run cannot be
resumed safely, record `failed`; if its prerequisites are no longer valid,
record `blocked` before any new positive execution.

A passed report must persist a `pass_scope` equivalent to:

> P1a depth-based MetaBAT2 single-sample wrapper fidelity and evidence-bundle
> contract on one preregistered real paired-read sample only, with the declared
> execution mode actually exercised. This excludes complete Workflow B/reference-B
> support, multi-sample coassembly, tool accuracy, biological validity, framework
> G2/G3 truth evaluation, E4/E5/E9 closure and L3/L4 reference-workflow evidence.

## Provenance, bundle and resources

Preserve input, tool, database, container/runtime and baseline identities together
with project entities, relations, evidence, assays, statistical contracts, loss
report and local provenance sidecar. A `self-contained` bundle must copy and
verify declared payloads. P1a-G5 must move or copy it to a temporary directory,
reload it there and verify artifact integrity; a reload from the original path
alone is insufficient. In `metadata-only` mode, artifact paths are labels, not
portable references.

Record wall time, `disk_usage_bytes` and peak RSS for each path and stage where
the runner exposes them. If peak RSS cannot be measured, record `unavailable`
explicitly. Missing resource measurements remain missing; do not infer them from
a successful exit.

## Current status

The expanded 2026-12-05 inventory is `blocked`: all thirteen required tools and
all three databases are missing, no container digest or usable container runtime
is recorded, and no real paired-read FASTQ is present. No independent baseline
is fixed. WSL is unavailable, and Docker, Podman, Singularity and Apptainer are
not available in the current environment. No positive workflow has run.

The current blocked reports are
`.build/p1a-hardening-pilot-final-20261205/` and
`.build/p1a-hardening-preflight-final-20261205/`. Earlier reports under
`.build/mag-real-slice-pilot-20261205/` and
`.build/mag-real-slice-preflight-20261205/` predate the audit hardening. They
remain historical blocked snapshots and cannot be cited as P1a-G0 through
P1a-G7 execution evidence. The earlier nine-tool report at
`.build/mag-p1a-preflight-20261205-real-final/` is also historical and is not a
completed thirteen-tool inventory. See the
[preflight protocol](mag-p1a-preflight.md) and the
[real MAG evidence decision record](dev-real-mag-evidence-2026-12-05.md).
