# Executable evidence harnesses

These tools turn the E4, E5, E9 and wastewater protocols into repeatable checks.
They do not create scientific results. Run them from the repository root in a
supported Python 3.12 environment with the source tree importable.

## E4 synthetic fastp contract

```bash
python -m tools.evidence.e4 --output-dir .build/e4-contract
```

The harness runs a deterministic fake fastp through direct CLI, the ThetaVerse
`FastpRunner` adapter and an independent baseline. It compares required
arguments, exit codes, output presence, FASTQ IDs/order/shape, normalized
checksums, units and missing-value semantics, then exercises mechanism-specific
negative controls. A real fastp pilot runs only with an explicit
`--real-fastp <path> --trust-real-fastp` declaration after operator hash and
provenance review; it must provide fastp-specific summary fields. Otherwise the
report records an explicit blocker. Use `--no-real-pilot` to skip discovery. A
synthetic pass is contract evidence only and never closes E4.

## E5 synthetic evaluator parity

```bash
python -m tools.evidence.e5 --output-dir .build/e5-parity
```

The harness evaluates fixed synthetic CAMI profiles at the species rank, checks
hand-computed metrics and compares them with an independent standard-library
reference. It covers precision, recall, F1, L1, false positives, fixed-tree
weighted/unweighted UniFrac, sample gaps and invalid inputs. It does not use
official CAMI data, OPAL or AMBER and does not close E5. Existing reports require
`--force` to replace; symlink outputs and non-finite JSON are rejected.

## E9 study preparation

```bash
python -m tools.evidence.e9 generate-pack --output-dir .build/e9-pack
python -m tools.evidence.e9 preflight --artifact-ref <full-commit-sha> --check-network
```

The generator creates an empty `not_started` study pack and refuses to overwrite
a non-empty directory. Preflight is fail-closed and performs read-only public
entry-point checks only when `--check-network` is supplied. Redirects are not
followed and final URLs are revalidated. No participants or task completions are
recorded.

## Wastewater readiness

```bash
python -m tools.evidence.wastewater check --manifest <manifest.tsv> --metadata <metadata.tsv>
python -m tools.evidence.wastewater preregistration-template --output .build/wastewater-preregistration.md
```

The checker assesses declared metadata readiness only. It requires explicit
`independent_sample` declarations and never infers biological independence,
treatment effects, mobility, host linkage or validation success from row counts.
Reports bind both input TSVs by SHA256 and record checker version and assessment
time; output/input collisions are rejected.

## MAG P1a preflight

```bash
python -m tools.evidence.mag_preflight --output-dir .build/mag-p1a-preflight --profile single
```

The preflight inventories the depth-based MetaBAT2 single-sample slice: fastp,
MEGAHIT, bowtie2, bowtie2-build, samtools, jgi_summarize_bam_contig_depths,
MetaBAT2, CheckM2, dRep, CoverM, GTDB-Tk, Prodigal and GUNC, plus GTDB-Tk,
CheckM2 and GUNC databases. It records executable SHA256 and version probes.
An `inventory_complete` report requires executed probes, non-empty databases, a
non-placeholder container digest and at least two distinct non-empty input SHA256
contents with distinct paths. Different paths with identical content are rejected
as `duplicate_input_contents`. `--no-probe` is inventory-only and cannot be
`inventory_complete`. Every report sets `execution_authorized=false` and
`scientific_evidence=false`; it exits 2 when the profile is blocked. Output paths
inside protected inputs, tool files or databases are rejected, and protected
identities are rechecked after report writes.

The `short_read_multi` profile is planning metadata, not an implemented
coassembly workflow. Reference B lists `dereplication/dRep`, `abundance/CoverM`
and `multi-sample coassembly` as `not_implemented_stages`; the dRep/CoverM
capability contracts have `reference_profile_support=false`.

Preflight never runs a MAG workflow and never treats a stub, non-empty database
or successful version probe as real-tool or biological validation. Full-length
pairing, database structure and actual container-runtime execution remain pilot
gates. See `docs/developer/mag-p1a-preflight.md` for the protocol and current
local status.

## MAG P1a pilot contract

The `tools.evidence.mag_pilot` module uses schema `thetaverse.mag-pilot/v1` and
this CLI:

```bash
python -m tools.evidence.mag_pilot validate --spec pilot.json --output-dir newdir
python -m tools.evidence.mag_pilot run --spec pilot.json --output-dir newdir --allow-execute
python -m tools.evidence.mag_pilot run --spec pilot.json --output-dir newdir --resume
```

The specification binds real paired inputs and license, `execution_mode`,
container identity, tool/database hashes and versions, database structure-check
evidence, three-path argv, declared outputs, normalization, tolerance and
negative controls. `real_workflow_pilot` requires `execution_mode="container"`
and actual launch through the declared runtime/image after a digest-pinned
runtime/image probe; `host` is reserved for `synthetic_contract_test`. A recorded
digest without runtime execution is not container evidence.

The harness is a preregistration validator, declared-command runner and evidence
collector, **not a MAG workflow executor**. `validate` does not execute the
positive workflow. `run` requires `--allow-execute`. Missing prerequisites produce
`blocked`, exit 2 and no positive execution; a failed execution/gate produces
`failed`; only all applicable P1a-G0 through P1a-G7 gates can produce `passed`
with an explicit `pass_scope`. `inventory_complete` is validation-only and keeps
`execution_authorized=false` and `scientific_evidence=false`.

P1a requires full-length FASTQ pairing, database version/structure checks,
`disk_usage_bytes`, and peak RSS or explicit `unavailable`. Container mode requires
a digest-pinned image reference, a runtime/image probe, read-only evidence mounts
and post-execution identity rechecks. P1a-G5 moves a self-contained bundle to a
temporary directory before reload and per-artifact integrity verification.
Resume validates specification, input, tool, database, container,
`execution_mode`, terminal-report integrity and artifact hashes; P1a-G6 includes
tamper-resume and corrupt-bundle controls.
Canonical `contract_id` or `contract_ids` values are audited against
`thetaverse.capabilities.capability_contracts()`. A real pilot should declare
`required_contract_ids` with `mag.validate_inputs`, `mag.qc`, `mag.relations` and
`mag.bundle`. G1 enforces the input contract; QC, relation and bundle contracts
remain pending until their outputs exist and are evaluated at G4/G5. The other
eight contracts remain `declared_only`.

The current real P1a state is `blocked`: all thirteen tools and three databases
are missing, with no container digest, usable runtime, real paired reads or fixed
independent baseline. WSL is unavailable. No positive workflow has run. See
`docs/developer/mag-p1a-pilot-protocol.md` and
`docs/developer/dev-real-mag-evidence-2026-12-05.md`.

## Evidence boundary

A passing report means the corresponding software contract executed as
specified. It does not establish real-tool equivalence, biological accuracy,
external usability or a wastewater result. The authoritative status is
`docs/developer/validation-evidence-register.json`; E4, E5 and E9 remain open,
the real MAG pilot contract is blocked, the wastewater main case remains open,
and the archived public genome annotation case remains in progress until its
missing evidence is recorded. An `inventory_complete` preflight is an inventory
threshold with `execution_authorized=false` and `scientific_evidence=false`, not
scientific evidence or execution authorization.
