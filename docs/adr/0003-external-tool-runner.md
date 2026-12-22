# ADR 0003: A single execution layer for external tools

- Status: accepted
- Date: 2026-07-18

## Context

ThetaVerse drives external executables including `bakta`, `rgi`, `run_dbcan`,
`emapper.py`, `gtdbtk`, `plasmidfinder.py`, `diamond`, `blastp`,
`makeblastdb`, `hmmsearch` and others. Each of the seven per-tool workflow
modules had grown its own way of doing the same six things: locating the
executable, locating the database, building the argument list, running the
process, deciding whether to skip work that was already done, and reporting
failure.

The audit found the behaviour genuinely inconsistent. Executable overrides were
spelled `--bakta-exe`, `--rgi-exe`, `--run-dbcan-exe`, `--emapper-exe`,
`--plasmidfinder-exe`. Skip-if-done was `--skip-existing` in three modules and
`--resume` in two. Database discovery consulted `DBCAN_DB_DIR` in one place and
`DBCAN_DB` in another. Some calls captured output, some did not. Some raised on
failure, some returned a code. One database fallback computed a path with
`parents[2]`, which pointed one directory above the repository root and so
silently never resolved.

There was no dry-run anywhere, and no record of what had actually been
executed — which for a pipeline whose outputs take days to regenerate is the
difference between a reproducible result and an unreproducible one.

One thing was already right and is worth stating so it does not regress: no
call site used `shell=True`.

## Decision

Route every external invocation through a single `ToolRunner` base class in
`thetaverse.external`, with a thin subclass per tool that supplies only what is
genuinely tool-specific: the executable name and aliases, the environment
variable that can override it, how to ask it for its version, which reference
database it needs, and how to turn analysis arguments into an argument list.

`ToolRunner` owns everything else:

- **Discovery** — `find_executable()` checks an explicit path, then the tool's
  environment variable, then `PATH` under each known alias, and raises
  `ExecutableNotFoundError` naming the variable to set.
- **Databases** — delegated to `thetaverse.core.config.resolve_database`
  (ADR 0004).
- **Versions** — `version()` invokes the tool once and caches the result.
  A tool that is missing, that fails, or that times out yields `None` rather
  than raising: a missing version string must never block an analysis.
- **Argument construction** — `build_args()` drops `None` and `False`, turns
  `True` into a bare switch, and repeats a flag once per element of a list.
- **Dry run** — logs the exact command and executes nothing.
- **Resume** — skips a command whose declared outputs all exist; a tool-specific
  postcondition validator must still parse semantic evidence before returning.
  Supplying `manifest_dir` upgrades this to content-addressed resume: command,
  working-directory, input/output fingerprints, environment overrides and tool
  version must all match a persisted `EXTERNAL_RUN_MANIFEST_SCHEMA` record.
- **Run manifests** — optional JSON manifests are written atomically after a
  successful command, never follow symlinks, and remain separate from tool
  output directories. A missing, malformed or stale manifest fails closed by
  rerunning rather than trusting an existing path.
- **Logging** — per-command `.stdout` / `.stderr` files under `log_dir`.
- **Errors** — a non-zero exit raises `ExternalToolError` carrying the exit
  status, the argument list, and the tail of stderr, because a tool's real
  diagnosis is almost always in its last few stderr lines.
- **Provenance** — every run appends a record with the argument list, exit
  status, duration, declared inputs and outputs, and the tool version.

Process success and output existence are necessary but not sufficient. Runners
with a stable public output contract validate that contract after both a fresh
run and a resume skip. The MAG downstream family currently applies this to
CheckM2 quality tables, CoverM matrices, skani ANI, QUAST summaries, dRep FASTA
representatives, BUSCO short summaries, GUNC max-CSS tables, GTDB-Tk
classification summaries, legacy CheckM quality tables, Salmon indexes and
quant.sf tables, and IQ-TREE Newick treefiles. Dry-run never
performs these checks and is never scientific evidence.

**Commands are always argument lists, and `shell=True` is never used.** This is
an invariant, not a preference. Genome and database paths on shared HPC
filesystems routinely contain spaces, and a shell would either mangle them or
execute their contents. `tests/test_architecture.py` fails if the string
`shell=True` appears anywhere under `src/`.

## Consequences

**Good.** Adding a tool means writing a subclass with one method. Dry-run and
resume work identically for every tool without each one reimplementing them.
Provenance is automatic rather than something a workflow author must remember.
`thetaverse.external.available_tools()` reports what is installed without
running anything, which makes environment problems diagnosable before a
multi-day pipeline starts. Every adapter is testable with no bioinformatics
software installed, because argument construction is separated from execution.

**Costs.** There are now two ways to invoke a tool: the adapters, and the
existing bespoke code inside the legacy workflow modules. That duplication is
deliberate and temporary. The legacy modules work and are the only tested path
for their tools today, so they were not rewritten blind; migrating them one at
a time, with the adapter's dry-run output diffed against the old command line,
is the safe order. Until then, `external` is the path for new code and the
legacy call sites remain authoritative for their tools.

**Deliberately not done.** No scheduler integration, no parallel execution
across samples, and no automatic retry logic. Those are workflow-level
concerns; putting them in the runner would make the layer that must stay simple
and predictable into the layer where the hardest bugs live. Manifest mode is a
resume/audit boundary, not a distributed scheduler or a claim that every
external tool output has been semantically validated.
