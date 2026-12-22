# 0164 — Optional execution with auditable capability evidence

Status: accepted, 2026-10-25.

The requested external reference-workflow evaluation includes upstream assembly, mapping,
annotation and resumable workflows. This expands the boundary chosen in ADR
0163: a reader alone does not implement those execution capabilities.

Keep the existing task-oriented analysis library and lazy top-level imports.
Reintroduce historical CLI adapters and Python bridges under `external`,
migrate their reader references to current task namespaces, and fix execution
contracts before exposing them. Add a small optional dependency scheduler and
twelve command recipes under `workflows`. Do not restore the removed `tl`,
external artifact framework artifact, platform, distribution or governance layers.

The `capabilities` catalog is the shared source for the Markdown, CSV and JSON
comparison and an agent-facing discovery/planning interface. Each capability
references real public APIs, adapters and regression tests. External reference-workflow statements
carry primary-source links and an audit date; separately installed ecosystem
plugins are distinguished from core actions. Unknown support is not absence.

Command construction, executable discovery and actual functional verification
are separate states. Workflow resume checks persisted content fingerprints;
dry runs are not execution evidence. Reference downloads require an explicit
URL and checksum. The package never downloads databases during import or as
an implicit analysis step. External programs remain separately installed.

Costs include maintaining version-sensitive CLI/API adapters, testing optional
wheels independently, and hashing large declared inputs for strict resume.
The workflow engine provides local bounded concurrency, not a cluster
scheduler or a replacement for workflow managers. Full biological validation
continues to require the relevant datasets, databases and external tools.
