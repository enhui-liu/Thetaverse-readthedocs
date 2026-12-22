# dev evidence closure and compatibility revisions

Date 2026-12-05. Scope is the local `dev` working tree, based on `bede78f`.
Nothing in this round was committed, pushed, tagged, published to a package
index, deployed to a website, or modified in DNS.

For subsequent public-case model revisions, preflight ready-gate hardening, and
Windows full-suite regression diagnostics, see
[dev real evidence boundary audit](dev-real-evidence-audit-2026-12-05.md). This
note preserves the decisions and verification results from the preceding round.

## Assessment

The previous round made the tutorials, bundle handling, and wine-red website
more complete, but also surfaced new issues: strict readers altered legacy
caller behavior, bundle artifact handling had only a boolean toggle, the
path-based MIMAG reader still dropped markers, P1a preflight tool/database
inventories were incomplete, and the tutorials had fixed figure counts and
repetitive narrative.

This round stopped expanding API surface and instead closed compatibility,
protocol, and evidence-boundary gaps. Real P1a remains `blocked`, so protocol
hardening is not presented as real workflow completion.

## Compatibility revisions

### Legacy ANI alias preserves historical behavior

`assign_shared_unique_genomes` retains the legacy `min_gene_frac=0.3` default,
headerless DataFrame support, and the historical fallback treating AF as gene
fraction, while emitting `DeprecationWarning` and `FutureWarning`. The strict
`screen_ani_hits` API does not inherit that fallback.

### Quality filter matches across path and DataFrame inputs

`filter_mags_by_quality(path)` no longer canonicalizes before filtering; instead
it preserves original columns and respects explicit column names. Extra metadata
is no longer dropped, and path and DataFrame inputs return consistent schemas.

### Explicit compatibility mode on readers

`read_mag_quality(strict=False)` and `read_ani_table(strict=False)` preserve
legacy lenient behavior while emitting future-removal warnings. New workflows
default to strict mode. The chunked quality reader documents that streaming is
non-atomic and valid prefixes may be yielded before later errors.

### CoverM long table restores legacy defaults

When `method` is omitted, long tables keep the historical value-header priority
and duplicate summing. Passing an explicit `method` rejects duplicate rows by
default, while `duplicate_policy="sum"` explicitly restores summing. Relative
abundance units across wide and long tables are unified to percent.

### Stable ANI schema

`read_ani_table` continues to return exact `ANI_COLUMNS` by default. Explicit
`af` and `gene_frac` are retained via `include_fractions=True`, which
`screen_ani_hits(path)` enables internally. Headerless tables with more than five
columns now require headers instead of silently dropping columns.

## Bundle protocol

Added explicit `bundle_mode`.

- `metadata-only` copies no artifact payloads; artifact paths are redacted labels
  rather than portable references.
- `self-contained` copies payloads into `artifacts/`, verifies existing
  integrity records before copying, recomputes payload integrity after copying,
  and re-verifies on read.
- Manifest adds `bundle_mode`, `ro_crate`, and `artifact_payload_integrity`.
- Legacy manifests lacking `bundle_mode` infer it from whether
  `artifact_payloads` is non-empty.
- `self-contained` requires matching artifact and payload sets, unique paths,
  and placement under `artifacts/`.
- Original absolute paths enter the loss report and local provenance sidecar
  before redaction.
- In `self-contained` mode, RO-Crate adds artifact `hasPart` entries and
  checksums, without claiming to be a Workflow Run RO-Crate.

Directory artifact checksums now use unambiguous length-prefixed per-file v2
framing, while older records remain verifiable under historical framing.

## MIMAG path reader

Added public `read_mimag_quality`. The canonical `read_mag_quality` contract is
unchanged, while the new reader retains recognized 5S, 16S, and 23S rRNA, tRNA
count, and strain heterogeneity columns. Missing markers remain missing,
non-existent explicit column names raise errors, and CheckM `bin_stats_ext`
marker keys are not guessed.

`summarize_mimag_quality(path)` now routes through this reader. Complete-marker
files can pass, whereas files lacking markers still return
`insufficient_evidence`.

## P1a and the archived public case

P1a preflight added GUNC tool and database checks, CheckM2 `CHECKM2DB`, dRep
help probes, non-empty database directory checks, container digests, and input
checksums. Final preflight on 2026-12-05 remained `blocked`: none of the nine
tools or three databases were found, and no container digest was recorded.

The archived public MAG case `GCA_016722045.1` was registered separately with
explicit validation boundaries. Its projected hashes for 35 contigs, 140 gene
loci, and 458 domain hits match the source record. This case verifies only
annotation re-import, relations, and provenance round-trips—not assembly,
binning, abundance, tool accuracy, or enzyme activity. Data licensing still
requires separate confirmation.

## Tutorial consolidation

- Fixed the start-here entity-relation figure to match real relations such as
  `contains`, `located_on`, and `binned_into`.
- Start-here now verifies fixture hashes instead of merely printing them.
- Removed redundant or inventory-only figures (fixture row counts, workflow,
  phylum counts, relation paths, relation counts, end-to-end quality/taxonomy,
  abundance heatmap, and bundle inventory).
- Removed opening Step/Decision/Output checklists from notebooks, keeping a
  single analytical question.
- Scoped ANI screening explicitly to retained MAGs and recorded it in the
  manifest.
- Included the fixture manifest in end-to-end input hashes.
- Added the real-data runbook linking synthetic, archived public annotation, and
  planned real workflow states.
- Synchronized root tutorials with CoverM long-table defaults and percent units.

## Verification

Final combined targeted regressions: 545 passed, 1 skipped, 19 deselected.
Documentation contract tests: 210 passed, 19 deselected. nbmake: 5 passed, plus
archived public MAG notebook: 1 passed. Canonical outputs and file inventories
matched completely. Strict Sphinx build had 0 warnings, website build succeeded,
runbook and website had no horizontal overflow on mobile, and axe-core scans
reported 0 violations.

The Windows full non-slow suite exited abnormally twice around ~4% progress
with exit code 127 and no test failure details; targeted runs around the exit
point passed. No Linux distribution or container runtime was available locally,
so Linux full regression remains open.

## Self-critique

This round fixed real compatibility and protocol defects, but did not obtain
real MAG workflow evidence. More complete preflight checks made it even clearer
that the environment does not meet pilot conditions.

Trimming figures made tutorials more focused, though `end-to-end` still had a
large code cell that should later be split without adding narrative. The bundle
mode protocol is testable, but `metadata-only` artifact paths remain labels only
and must not be misused as external references.

The next round should enter P1a only after fixing real inputs, toolchain,
databases, and container digest. If the environment remains unavailable, keep
`blocked` rather than substituting synthetic passes for real evidence.
