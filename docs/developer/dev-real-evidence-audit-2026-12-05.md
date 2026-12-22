# dev real evidence boundary audit

Date 2026-12-05. Scope is the local `dev` working tree, based on `bede78f`.
Nothing in this round was committed, pushed, tagged, published to a package
index, deployed to a website, or modified in DNS.

## Assessment

The previous round hardened compatibility, the bundle protocol, and the
tutorials, yet the evidence base still leaned toward software contracts. Adding
more synthetic notebooks would make the site look fuller without narrowing the
gap to a real Workflow B run. This round therefore stopped expanding tutorial
count and focused on three tasks:

1. Capture native Windows exit codes from the full test suite so shell exit code
   127 is not mistaken for a pytest failure, and fix test-stub encoding under
   non-ASCII checkout paths.
2. Make P1a preflight truly fail-closed, and state explicitly that P1a does not
   equal full Workflow B. Whenever any tool, database, container digest, input
   checksum, or independent baseline is missing, the real pilot stays `blocked`.
3. Turn the existing archived public genome projection into an executable
   walkthrough while separating local projection hashes, recorded-only native
   hashes, archived Assembly relations, and data-licensing status.

## Windows full-suite regression

The first native exit-code capture returned `3221226505` (`0xC0000409` in hex),
a Windows fail-fast exception rather than a standard pytest assertion failure.
The log stopped near the first matplotlib plotting test with no failure summary.

`tests/test_compat_anndata.py::test_pl_downstream_accepts_anndata` passed in an
isolated process. That proves only that the isolated test passes; it does not
prove full-suite completion or attribute the native exception to a single
scientific function.

Re-running with CI-equivalent Agg backend and thread settings completed the full
suite with `3833 passed, 18 failed, 22 skipped, 19 deselected`. All 18 failures
came from Windows `.bat` stub launch failures or two E4 trust tests relying on
those stubs. Logs showed GBK bytes decoded as UTF-8: test launchers wrote UTF-8
`.bat` files containing Chinese checkout paths without switching the `cmd` code
page first, whereas the existing CoverM helper used `@chcp 65001` and passed.

This round applied the same code-page prefix across 18 Windows launchers in 16
test files without altering scientific implementations or test assertions.
Re-running those 16 files gave `353 passed, 6 skipped`. A third full-suite run
gave `3856 passed, 1 failed, 22 skipped, 19 deselected`, where the lone failure
was notebook 05 missing embedded outputs after generator rewrites. That notebook
was executed in place with the inline backend, and canonical output plus file
inventories passed across all six MAG notebooks. The final full-suite run gave
`3857 passed, 22 skipped, 19 deselected` with native return code 0. Because the
exact module behind the first native fail-fast exception was not pinpointed, the
stub encoding fix is not claimed as the root-cause fix for that native crash.

CI now invokes pytest via a Python subprocess and prints both the decimal and
hexadecimal native return codes so future Windows native faults are not
normalized to 127 by the shell. No Linux distribution or container runtime was
available locally, so Linux full regression remains open.

## P1a and Workflow B

P1a is a reduced MAG smoke profile covering `fastp`, `MEGAHIT`, `MetaBAT 2`,
`CheckM2`, `dRep`, `CoverM`, `GTDB-Tk`, `Prodigal`, and `GUNC`, plus the
GTDB-Tk, CheckM2, and GUNC databases. It tests tool invocation and output
contracts on fixed inputs, not full-workflow or biological validation.

The current reference B importer remains per-sample; multi-sample coassembly
carries profile labels only without a complete execution implementation. Full
Workflow B also requires host removal, mapping, assembly QC, alternative
binners, refinement, and annotation dependencies, which preflight lists as
`not_inventoried` rather than treating labels as implementations.

The 2026-12-05 real-environment inventory was `blocked`: none of the nine tools
or three databases were found, no container digest was recorded, and no real
paired-end FASTQ existed in the repository. WSL registry entries existed, but
the virtual disk was missing and could not boot; Docker, Podman, Singularity,
and Apptainer were all unavailable. This round installed no system components,
downloaded no large databases, and never ran stubs disguised as a real pilot.

The audit found that the earlier preflight could still be combined into
`ready` via `--no-probe`, empty database files, duplicate inputs, and all-zero
digests. This round tightened readiness to require executed tool probes,
non-empty databases, non-placeholder digests, and at least two distinct
non-empty input checksums. `--no-probe` yields inventory-only output. Database
structure, database versions, and read-pair or sample pairing remain explicitly
marked unverified. Output collisions with input paths are also rejected before
writing.

The real pilot protocol requires direct CLI, ThetaVerse adapters, and an
independent baseline to run on identical inputs, parameters, versions, and
databases, evaluating wrapper fidelity separately from tool accuracy. Missing
tools, databases, container digests, input checksums, or baselines keep status
`blocked`. Non-zero exits, malformed outputs, checksum mismatches, or undeclared
normalizations mark that profile `failed`.

The viable provisioning path is a maintainable Linux x86_64 VM or Linux CI
runner mounting verified inputs and databases under a pinned container digest.
Because the local Windows host lacked a complete Linux filesystem, repairing WSL
entries or installing large bioinformatics tools directly would not substitute
for real-environment verification; no system components were altered in this
round.

## Archived public genome case

The sixth MAG notebook uses a historical annotation projection of
`GCA_016722045.1`. It verifies local projection checksums across 35 contigs,
140 CAZyme-associated gene loci, and 458 passing domain hits while preserving
archived hit identities.

This case validates only annotation re-import,
gene–contig–archived-assembly–function relations, self-contained bundle reload,
and provenance topology round-trips. It is not a real workflow pilot and does
not validate assembly, binning, abundance, dbCAN database identity, annotation
accuracy, or enzyme activity.

The notebook builds no `Sample` or `MAG` entities. Instead it constructs an
`Assembly` with `strategy="archived"` linked to contigs via `contains`, storing
`membership_scope=whole_assembly_projection` and `bin_status=not_assessed` in
Assembly metadata. No `binned_into` relations are created, preventing
whole-assembly scope from being misread as inferred binning.

Because the native genome, GFF, proteins, domain hits, and database are not in
the repository, historical native hashes are recorded without local
re-verification. The run manifest separates locally verified counts (35, 140,
458) from recorded-only counts (4,856 genes). Data licensing is `unresolved`
and redistribution status is `not cleared`; public accessibility does not imply
redistribution clearance.

## Tutorials and documentation

The first five notebooks continue to share the same synthetic fixture universe,
while the sixth is labeled explicitly as an archived public annotation case. The
MAG hub, tutorial index, task map, install guide, runbook, examples, interop,
README, and website all distinguish these three evidence tiers.

Synthetic teaching data, archived public annotation cases, real workflow
pilots, biological validation, and external usability are no longer conflated.
E4, E5, and E9 remain open.

The end-to-end notebook was split into separate cells for project construction,
axis binding, statistical tables, manifest, export, and reload so one giant cell
no longer carries modeling, assertions, and export together.

## Self-critique

The biggest improvement in this round was not adding pages, but refusing to
label software contracts as real evidence. Making P1a preflight stricter and
still ending in `blocked` is the right outcome, not a delivery failure. Making
the public case more concrete also exposed missing native files, database, full
commands, and data license, which must stay explicit.

Key gaps remain open. The Windows full suite passed after fixing test stubs and
notebook outputs, yet the exact module behind the first native fail-fast was
not isolated. Linux and container paths were unavailable, real P1a did not run,
the public case cannot re-run native annotation or prove accuracy, and E9 has
no external participant evidence.

Accordingly, this delivery stands as a `dev` preliminary delivery of software
contracts, evidence boundaries, and reproducible protocols—not real MAG
workflow validation or biological validation.
