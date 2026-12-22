# dev real MAG evidence closure decision record

Date 2026-12-05. Scope is the local `dev` working tree, based on `bede78f`.
This round tightened software contracts and hardening documentation around the
real MAG pilot contract, capability contracts, preflight, and ANI semantics;
nothing was committed, pushed, tagged, published, deployed, or modified in DNS.
This update consolidates existing documentation without adding new audit files.

## Decision summary

1. Narrow real P1a to a minimal **depth-based MetaBAT2, short-read,
   single-sample** slice rather than treating full Workflow B or multi-sample
   coassembly as implemented entry points.
2. Require the real pilot to preregister real inputs, licenses, `execution_mode`,
   container runtime/digest, 13 tools, 3 databases, three-way `argv`, outputs,
   normalizations, tolerances, and negative controls. `inventory_complete`
   equals neither scientific evidence nor execution authorization.
3. Adopt `blocked` / `inventory_complete` / `failed` / `passed` status semantics
   and explicit `pass_scope`; return exit code 2 when `blocked` without running
   positive workflows. `inventory_complete` always carries
   `execution_authorized=false` and `scientific_evidence=false`. `partial` is a
   progress state only and must not masquerade as completion.
4. `real_workflow_pilot` must use `execution_mode="container"` and actually
   execute through a container runtime; `host` is only for explicit
   `synthetic_contract_test`. Recording a digest or running a host subprocess
   does not establish container reproducibility.
5. Keep 12 MAG capability contracts and add `check_capability_contract()`. Four
   (`mag.validate_inputs`, `mag.qc`, `mag.relations`, `mag.bundle`) are
   `enforced`, and eight are `declared_only`; metadata, adapters, version
   probes, or synthetic passes must not be written as real-tool validation.
6. Real P1a remains `blocked`, E4/E5/E9 remain `open`, and the public MAG
   annotation case remains `in_progress`.

## Confirmed facts

The expanded P1a inventory as of 2026-12-05 is `blocked`:

- All 13 required tools are missing: `fastp`, `megahit`, `bowtie2-build`,
  `bowtie2`, `samtools`, `jgi_summarize_bam_contig_depths`, `metabat2`,
  `checkm2`, `drep`, `coverm`, `gtdbtk`, `prodigal`, and `gunc`.
- All 3 databases are missing: GTDB-Tk, CheckM2, and GUNC.
- No container digest, usable container runtime, or fixed independent baseline
  is available.
- No real paired-read FASTQ exists in the repository; only generated fixtures
  exist.
- WSL fails to start, and Docker, Podman, Singularity, and Apptainer are all
  unavailable.
- `tools.evidence.mag_pilot` is a preregistration, declared-command execution,
  and evidence-collection harness, not a MAG workflow executor. The real spec
  still validates as `blocked`, and no positive workflow has executed.

`.build/mag-p1a-preflight-20261205-real-final/` is an earlier 9-tool
`--no-probe` snapshot. `.build/mag-real-slice-preflight-20261205/` and
`.build/mag-real-slice-pilot-20261205/` are pre-hardening historical `blocked`
snapshots. None of them can substitute for the 13-tool finding or serve as
execution evidence for P1a-G0 through P1a-G7.

## Evidence stratification

| Layer | What it establishes | What it does not establish |
| --- | --- | --- |
| Synthetic teaching data | Reader, object, statistical, and bundle contracts | Real-tool equivalence or biological claims |
| Archived public projection | Annotation re-import, relations, provenance, bundle round-trips | Native annotation rerun, assembly/binning, or enzyme activity |
| Capability metadata | Input/output/dependency/failure declarations and enforcement boundaries across 12 stages | That declarations ran or postconditions were satisfied |
| Preflight inventory | Presence of tools, databases, container digests, and input content | Full-length pairing, database structure, runtime execution, wrapper fidelity, or scientific accuracy |
| Real workflow pilot | Three-way execution and output comparison on fixed real inputs | Biological or L3/L4 claims beyond `pass_scope` |

The first five MAG notebooks are synthetic teaching data. The sixth archived
public genome case validates only a historical annotation projection. Real P1a
has not executed, and no layer can substitute for another.

## Open audit gaps

| Priority | Gap | Current handling |
| --- | --- | --- |
| High | Missing real tools, databases, container runtime/digest, paired reads, and baseline | Stay `blocked`; do not install, download, or substitute stubs |
| High | `mag_pilot` is not a MAG workflow executor and the real environment remains `blocked` | Use only for preregistration, declared commands, and evidence collection; real execution has not started |
| High | No real run evidence for container enforcement | `real_workflow_pilot` must run in a container through a real runtime; until then, do not claim container reproducibility |
| High | No real three-way output comparison | E4 remains `open`; synthetic `fastp` is contract evidence only |
| High | No CAMI/mock truth or biological validation | E5 remains `open`; quality scores do not substitute |
| Medium | No real-sample evidence for full-length FASTQ pairing or database version/`structure_check` | Placed under P1a-G1; first-record checks or non-empty directories are no longer sufficient |
| Medium | Missing real evidence for resume/tamper handling | Identity must cover spec, input, tool, database, container, `execution_mode`, and artifact hashes; P1a-G6 adds a tamper control |
| Medium | Real payload migration of a self-contained bundle is not yet verified in a MAG pilot | P1a-G5 requires moving to a temporary directory, reloading, and verifying artifact integrity |
| Medium | Real resource recording is incomplete | P1a-G7 records wall time, `disk_usage_bytes`, and peak RSS or explicit `unavailable` |
| Medium | Linux/container paths unavailable; first Windows `0xC0000409` module unlocated | Do not claim passing Windows regressions as Linux/container validation |
| Medium | Public case lacks native files, database, and explicit license | Public case remains `in_progress` |
| Medium | No external participant evidence | E9 remains `open` |

## Minimal real slice design

Fix one sample accession, R1/R2 files, SHA256 digests, data license,
layout/insert size, 13 tool identities, 3 database versions and structure
checks, container runtime/digest, parameters, threads, seeds, resource limits,
and an independent baseline.

The execution chain is:

```text
fastp -> MEGAHIT -> bowtie2-build -> bowtie2 -> samtools
-> jgi_summarize_bam_contig_depths -> MetaBAT2 -> CheckM2 + GUNC
-> dRep -> CoverM -> GTDB-Tk -> Prodigal
```

Three-way comparison must use identical effective stages and fixed identities:

1. Direct CLI;
2. ThetaVerse component adapters;
3. A pre-fixed external reference workflow, an independent genome-resolved
   reference workflow, or another independent baseline.

Wrapper fidelity is kept distinct from tool accuracy. Normalization may touch
only pre-declared fields; IDs, memberships, units, database versions,
thresholds, and missing outputs must not be normalized away. Negative controls
must verify rejection reasons and confirm zero positive-workflow side effects.

### Gates P1a-G0 through P1a-G7

These are pilot execution gates, distinct from the framework plan's G0–G5
validation-data gates.

| Gate | Acceptance scope |
| --- | --- |
| P1a-G0 | Complete, immutable preregistration, schema, canonical contract IDs, and `required_contract_ids` validation |
| P1a-G1 | Real paired inputs, license, full-length pairing, content hashes, tool versions, database version/`structure_check`, container runtime/digest, baseline, and enforced capability checks |
| P1a-G2 | Explicit `--allow-execute` authorization; `inventory_complete` never authorizes execution |
| P1a-G3 | `argv`, logs, exit codes, and declared outputs across all three positive workflows; container mode must execute through the runtime |
| P1a-G4 | Comparison of hashes, schemas, IDs, units, and pre-declared numeric tolerances across three-way declared outputs |
| P1a-G5 | Move the self-contained project bundle to a temporary directory, reload it, and verify artifact integrity plus entities/relations/evidence parity |
| P1a-G6 | All negative controls fail closed with expected reasons, including tamper-resume, with zero positive side effects |
| P1a-G7 | `pass_scope`, failure status, wall time, peak RSS or explicit absence, `disk_usage_bytes`, and loss report |

Only when all applicable gates pass may status be recorded as `passed`.
`pass_scope` covers only P1a wrapper fidelity and the evidence-bundle contract
on that single real sample under the executed mode; it does not cover full
Workflow B, multi-sample coassembly, tool accuracy, biological validation,
framework G2/G3, E4/E5/E9, or L3/L4.

## Implemented capability contracts and enforcement boundaries

`thetaverse.capabilities.capability_contracts()` currently returns 12 versioned
MAG contracts. `enforcement_status` and
`check_capability_contract(contract_id, state)` separate enforceable software
contracts from declaration-only contracts.

| Contract | Implementation status | Enforcement status | Reference profile support |
| --- | --- | --- | --- |
| `mag.validate_inputs` | `implemented` | `enforced` | true |
| `mag.assemble` | `adapter_only` | `declared_only` | true |
| `mag.map_depth` | `component_adapters` | `declared_only` | true |
| `mag.bin` | `adapter_only` | `declared_only` | true |
| `mag.qc` | `adapter_only` | `enforced` | true |
| `mag.dereplicate` | `adapter_only` | `declared_only` | **false** |
| `mag.abundance` | `adapter_only` | `declared_only` | **false** |
| `mag.taxonomy` | `adapter_only` | `declared_only` | true |
| `mag.genes` | `adapter_only` | `declared_only` | true |
| `mag.annotation` | `adapter_only` | `declared_only` | true |
| `mag.relations` | `implemented` | `enforced` | true |
| `mag.bundle` | `implemented` | `enforced` | true |

`enforced` means the checker verifies supplied state and supported
postconditions when invoked; it does not mean external tools ran.
`declared_only` returns `contract_not_enforced_declared_only` and must not be
interpreted as a pass. `mimag_evidence_incomplete` on `mag.qc` is an evidence-gap
token rather than a completeness/contamination threshold failure. The
`mag.bundle` checker validates self-contained manifests and payloads; P1a-G5
also requires reloading after moving to a temporary directory.

Real pilot preregistration should list the four enforced IDs in
`required_contract_ids`. `mag.annotation` belongs to the broader 12-contract
catalogue, while `dbCAN`/HMMER tools and databases sit outside this 13-tool P1a
slice. Reference B's `not_implemented_stages` explicitly include dRep, CoverM,
and multi-sample coassembly; these gaps must not be removed merely because
contracts exist.

## Hardening contracts in this round

- Renamed pilot gates uniformly to `P1a-G0` through `P1a-G7`.
- Renamed preflight `ready` to `inventory_complete`, always recording
  `execution_authorized=false` and `scientific_evidence=false`.
- Added `execution_mode=host|container` to the spec: `real_workflow_pilot`
  requires `container`, while `host` is only for synthetic contract tests.
  Container mode must execute through a real runtime rather than merely
  recording a digest.
- Pairing verification scans every record across full-length FASTQs, checking
  count, order, mate IDs, sequence/quality lengths, and truncation.
- Databases must record version and an executable `structure_check`; a built-in
  filesystem structure check does not constitute upstream database compatibility
  validation.
- Outputs record `disk_usage_bytes`, and record `unavailable` explicitly when
  peak RSS cannot be measured.
- P1a-G5 moves the self-contained bundle to a temporary directory, reloads it,
  and checks artifact integrity.
- Resume verifies spec, input, tool, database, container, `execution_mode`, and
  artifact hashes; P1a-G6 adds a tamper control.
- Capability contracts add `check_capability_contract()` and the `enforced` vs.
  `declared_only` boundary.

### Post-audit hardening additions

- G1 executes only `mag.validate_inputs` on real inputs. `mag.qc`,
  `mag.relations`, and `mag.bundle` are postconditions that remain `pending`
  during validation and are evaluated after quality tables, the project, and
  the bundle are produced—never marked `passed` while pending.
- Input checkers re-open files and verify SHA256, size, role, and pairing
  reports rather than trusting caller-supplied hash validity.
- Container image references must include an exact digest; runtime version and
  image inspect are recorded before launch, evidence paths are mounted
  read-only, and protected identities are re-verified after execution.
- Resume checks terminal report integrity, execution records, and artifact
  manifests, refusing reuse if reports, gates, or execution logs are tampered
  with.
- Negative controls add expected-reason checks covering missing input, invalid
  pairing, tamper-resume, and corrupt bundle; broader protocol matrices remain
  to be proved in a real pilot.
- Database structure checks require named regular files/directories rather than
  any non-empty directory; integer counts compare exactly and unit/schema
  declarations stay consistent across all three paths.
- Moved-bundle checks record source path, temporary path, and per-artifact
  hash/integrity; preflight output directories must not fall inside protected
  database or input paths.

These are software and evidence contracts, not facts already satisfied in a
real environment. Test results for new hardening must reflect the final working
tree; older reports and test counts cannot substitute for verifying new
contracts or running the real pilot.

## Software contract fixes in this round

- `gene_frac` requests are fail-closed: `screen_ani_hits(..., min_gene_frac=...)`
  requires an explicit `gene_frac` column and valid per-row values rather than
  silently substituting AF. The old alias keeps its deprecation warning and
  historical fallback, without representing the scientific default of the new API.
- Preflight deduplicates by SHA256 content: different paths with identical
  bytes cannot form two distinct inputs or yield `inventory_complete`.
- Aligned artifact typed-gate documentation with implementation:
  `Artifact.validate(expected_type=...)` checks a single artifact's exact type;
  `MuThetaData.validate(require_artifact_integrity=True)` checks paths and
  SHA256/size without enforcing a specific `artifact_type`, and no
  `requires="artifact_type:..."` pipeline DSL exists.
- Marked legacy notebook counts in `maturity-inventory.md` as historical
  snapshots rather than current totals.

## Pilot harness boundaries

`tools.evidence.mag_pilot` supports `validate`, `run --allow-execute`, and
`run --resume`. It validates real inputs, licenses, execution mode, container,
13 tools, 3 databases, three-way `argv`, output declarations, normalizations,
tolerances, negative controls, and canonical contract IDs. G1 evaluates input
contracts only; QC, relation, and bundle postconditions are evaluated after
their outputs exist. It runs declared commands and records raw logs, exit
codes, durations, output hashes, `disk_usage_bytes`, and available peak RSS,
comparing pre-declared outputs. Container mode enforces digest-pinned images,
runtime/image probes, read-only evidence mounts, and post-execution identity
re-verification; resume also checks terminal report integrity and execution
records.

The harness does not implement a MAG stage graph, select scientific
parameters, install tools or databases, or equate command success with
biological validation. Actual runtime enforcement in container mode is a
load-bearing condition for P1a-G3; until that path runs, container
reproducibility must not be claimed. No real bundle currently exists for
end-to-end moved-bundle verification, nor do real paired reads, tools,
databases, or a baseline.

## Verification results

Focused regressions in this round: 155 passed across pilot, preflight, and
capability contracts. Full non-slow regressions ran in 13 batches covering all
127 test files, falling back to per-file and per-test execution on Windows
native process crashes, finishing with 4,007 passed, 22 skipped, 19 deselected,
0 failed across 4,029 selected tests. The default Qt backend aborted in PCoA
tests due to a missing Windows platform plugin, while the same test passed under
`MPLBACKEND=Agg`; both the environment workaround and original crash logs are
preserved.

Documentation contracts: 213 passed, 19 deselected; all six MAG notebooks
passed fresh-kernel execution and canonical output checks; `mypy` passed cleanly
across 207 source files; wheel/sdist, `twine`, package-data, and clean-install
smoke checks passed; strict Sphinx and standalone website builds passed; Ruff,
formatting, local links, and `git diff --check` passed. At a 390px viewport,
both the home page and the real-data runbook scored 0 axe-core violations with
no horizontal overflow.

Final `blocked` reports reside in `.build/p1a-hardening-preflight-final-20261205/`
and `.build/p1a-hardening-pilot-final-20261205/`, with no positive workflow
executed. Full logs, grouped regression summaries, and browser inspection
records live in `.build/validation-20261205-p1a-hardening/`.

## Conclusion

Real P1a remains `blocked`. This delivery covers software implementations and
hardening documentation for real-evidence contracts, the pilot harness,
capability checkers, inventory gates, and failure semantics—not real MAG workflow
validation. Passing `P1a-G0` through `P1a-G7` can only be discussed once real
inputs, 13 tools, 3 databases, runtime/digest, and a baseline are pinned inside
a maintainable Linux/container environment.
