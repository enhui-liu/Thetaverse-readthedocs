# MAG P1a preflight protocol

Date 2026-12-05. This protocol prepares the inventory threshold for the
depth-based MetaBAT2, short-read, single-sample P1a slice. It does not run a MAG
workflow, authorize execution or close E4, E5, E9 or any biological validation
claim.

## Command

```bash
python -m tools.evidence.mag_preflight \
  --output-dir .build/mag-p1a-preflight-thirteen-tool \
  --profile single \
  --container-digest sha256:REPLACE_ME \
  --input /path/to/reads_R1.fastq.gz \
  --input /path/to/reads_R2.fastq.gz
```

The command is fail-closed. It inventories required executables and databases,
records executable SHA256 and version-probe output, writes
`mag_preflight.json` and `mag_preflight.md`, and exits 2 when the selected
profile is blocked. Existing reports require `--force`.

Explicit paths can be supplied with repeated `--tool NAME=PATH` and
`--database NAME=PATH` options. `--no-probe` records paths and hashes without
running version commands; it is inventory-only and can never produce
`inventory_complete`. It does not establish that the tool executes.

## P1a profile

P1a fixes one real paired-read sample and these stages:

```text
fastp -> MEGAHIT -> bowtie2-build -> bowtie2 -> samtools
-> jgi_summarize_bam_contig_depths -> MetaBAT2 -> CheckM2 + GUNC
-> dRep -> CoverM -> GTDB-Tk -> Prodigal
```

The profile is deliberately smaller than Workflow B. Host removal, alternative
binners, refinement, functional annotation and multi-sample coassembly are not
part of this execution slice.

| Required tool | Role | Required database |
| --- | --- | --- |
| `fastp` | read QC | — |
| `megahit` | assembly | — |
| `bowtie2-build` | assembly index | — |
| `bowtie2` | mapping | — |
| `samtools` | BAM handling | — |
| `jgi_summarize_bam_contig_depths` | contig depth | — |
| `metabat2` | depth-based binning | — |
| `checkm2` | genome quality | CheckM2 (`CHECKM2DB` / `CHECKM2_DATA_PATH`) |
| `drep` | dereplication | — |
| `coverm` | abundance | — |
| `gtdbtk` | taxonomy | GTDB-Tk (`GTDBTK_DATA_PATH`) |
| `prodigal` | gene calling | — |
| `gunc` | chimerism | GUNC (`GUNC_DB`) |

Database paths must be non-empty directories or, where the tool accepts a single
packaged database file, an existing non-empty file. A file/directory existence
check is not a database structure or compatibility check. The real pilot must
record database versions and successful `structure_check` evidence at P1a-G1;
the built-in filesystem check verifies declared structure but is not a substitute
for upstream database compatibility validation. Tool versions, container
runtime/digest, parameters, seeds, input checksums and failure artifacts must also
be recorded before an authorized pilot.

## Input identity and SHA256 content deduplication

`inventory_complete` requires at least two input records, distinct resolved paths
and at least two distinct non-empty SHA256 values. The report records both
`unique_inputs` (content hashes) and `unique_input_paths`.

Preflight deduplicates by **SHA256 content**, not by path. Two different paths
containing identical bytes produce `duplicate_input_contents` and cannot be
`inventory_complete`. This prevents a copied R1 file from masquerading as R2.
Empty, missing or unreadable inputs also remain blocked.

Content deduplication is not read-pair validation. The inventory does not replace
the pilot's full-length FASTQ pairing check, which must cover every record in
both mates, including counts, order, mate identifiers and truncation. Sample
metadata, insert size and biological pairing remain pilot responsibilities.

## Reference B and multi-sample boundary

The `short_read_multi` profile remains a planning matrix, not an implemented
coassembly workflow. The current reference B importer is per-sample. Its planning
metadata explicitly lists these `not_implemented_stages`:

- `dereplication/dRep`;
- `abundance/CoverM`;
- `multi-sample coassembly`.

The 12 contracts returned by `thetaverse.capabilities.capability_contracts()`
mark `mag.dereplicate` and `mag.abundance` with
`reference_profile_support=false`. An `inventory_complete` preflight must not be
read as reference-B support for those stages. P1a uses component adapters and must
prove their behavior in the three-way pilot.

Workflow B additionally requires host removal, mapping, assembly QC, alternative
binners, refinement and annotation dependencies. The preflight report lists
those gaps as `not_inventoried` rather than implying they are available.

## Current local status

The expanded 2026-12-05 real-environment inventory is `blocked`. All thirteen
required executables and all three required databases are missing. No container
digest or usable container runtime was recorded, and no real paired-read FASTQ
is present. WSL is unavailable; Docker, Podman, Singularity and Apptainer are not
available in the current environment. No workflow was run and no stub was treated
as a real tool.

The current thirteen-tool `--no-probe` report at
`.build/p1a-hardening-preflight-final-20261205/` is blocked. The retained report at
`.build/mag-real-slice-preflight-20261205/` predates the audit hardening and is a
historical blocked snapshot. The earlier report at
`.build/mag-p1a-preflight-20261205-real-final/` is a nine-tool historical snapshot
and must not be presented as the current inventory. The pilot harness likewise
has no positive-workflow evidence.

## Evidence boundary and state

An `inventory_complete` preflight requires executed tool probes, non-empty
databases, a non-placeholder container digest and at least two distinct non-empty
input contents with distinct paths. Every preflight report sets:

- `execution_authorized=false`;
- `scientific_evidence=false`.

It is an **inventory threshold**, not scientific evidence and not execution
authorization. The output directory must remain outside declared inputs, tool
files and database directories, and protected identities are rechecked after
report writes. Database structure, database version, full-length read pairing and
actual container-runtime execution are not established by this inventory; they
remain pilot gates.

- `inventory_complete`: inventory prerequisites are present; execution is still
  not authorized.
- `blocked`: a prerequisite is missing or invalid; exit 2 and do not run the
  positive workflow.
- `failed` / `passed`: pilot execution states defined by the
  [pilot protocol](mag-p1a-pilot-protocol.md), not by preflight.

An `inventory_complete` preflight does not establish wrapper fidelity, tool
accuracy, genome recovery, biological validity, L3 reference equivalence, L4
end-to-end evidence or container reproducibility. The first real pilot must compare
direct CLI, ThetaVerse component adapters and an independent baseline on identical
inputs, parameters, versions and databases, with `execution_mode="container"`
actually exercised. Underlying tool accuracy must be evaluated separately with
CAMI, mock communities and real data.
