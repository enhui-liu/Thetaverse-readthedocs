# Framework plan alignment review and rework record

This report is governed by the user-provided
[ThetaVerse Framework Complete Research and Implementation Plan](../design/ThetaVerse_Framework_Complete_Plan_CN.md).
The original plan path is preserved, with a verbatim copy stored in the
project; the local review directory records SHA256 digests and pre-rework
snapshots. **All changes remain local; nothing was pushed, submitted as a PR,
published, uploaded to a server, or modified in a server workspace.** Release,
DOI, and open benchmark steps in the plan are future deliverables, not
authorization to publish in this round.

> Status update 2026-11-26. This report preserves pre-freeze audit facts and
> therefore still contains draft wording below. ThetaSpec is now frozen at 1.0,
> with known drafts migrated via registered chains; see
> {doc}`thetaspec-freeze-decision` for the decision and evidence, and
> {doc}`maturity-inventory` for current maturity standings.

## Alignment findings

The previous round was not opposite in overall direction, but exhibited
substantive priority and architectural drift that could not be resolved by
rewording alone. In particular, prioritizing "adding GCMeta/annotation readers"
ahead of establishing ThetaSpec and the explicit relational layer meant that the
prior delivery stood as a partial L1 import prototype rather than completion of
Phases 1–4 of the plan.

Parts consistent with the plan and retained:

- Do not replicate GCMeta's database or public services, and do not claim
  complete coverage of all metagenomics;
- Reuse mature tools and preserve existing APIs such as `taxonomy` and `enzyme`;
- Separate complete negatives from unmeasured entries, preserving cross-catalogue
  conflicts and raw scores;
- Retain sparse many-to-many functional projection, source hashes, parent-event
  preservation, and the five-biome metadata case;
- Add no new ARG–MGE–host prediction model or model training.

Items requiring rework:

| Plan requirement | Prior facts and drift | Handling in this round | Current boundary |
| --- | --- | --- | --- |
| §0, §3.2 ThetaSpec as primary contribution | No formal entity/relation/evidence contract; mostly readers and free-form tables | Added draft schema, `Measurement`, `EntityStore`, `RelationStore`, `EvidenceStore`, `LossReport` | `1.0-draft.1`, not frozen ThetaSpec 1.0 |
| §3.3–3.5 Metagenomics-native relational objects | `Catalogue` sat parallel; relations lived largely in project tables | Wired relational composition into `MuThetaData` construction, copy, JSON, and native save/reload | Not all existing readers automatically emit typed entities/relations |
| §1.1, §3.4 Separate `Sample` and `MAG` | `Catalogue` wrote MAG metadata into `sample_metadata`; MAG assay rows mixed into samples | Typed observation entities; separate MAG `EntityStore`; sample index excludes MAGs | Legacy untyped assays remain compatible but cannot pass strict semantic validation |
| §3.8 IDs / foreign keys / coordinates | Local reader checks only; no unified endpoint/contig constraints | Unified validation of canonical IDs, entity/evidence/provenance refs, contig bounds, and assembly scope | Full namespace mapping, all ontologies, and adapter coverage still pending |
| §1.1, §3.5 Evidence semantics | Simple interval relations bounded, but no general evidence store | Explicit `evidence_type`/`status`; raw tool scores retained; `predicted_host` → `observed` forbidden | Does not infer confirmed host, mobility, HGT, or causality |
| §3.8 subset / merge | Generic subsetting ignored biological entity relations; `var` merge dropped conflicting fields | Cascading sample/MAG subsets; matrix merge rejects incompatible units/versions; project merge keeps namespaces and conflicts | Opaque project tables remain archived inputs rather than active relations; conflicting concepts are not auto-reconciled |
| §1.1, §3.8 Units and transforms | `unit` lived mostly in free-form `uns` and could lag after transforms | Explicit entity/type/unit; common `pp` transforms record input/output units, layers, and history | Semantic propagation across all existing stats/export/bridge APIs not yet fully audited |
| §3.6 Provenance graph | Concatenated parent events were a log, not a relational dependency graph | Added independent dependency DAG, raw input/DB nodes, ancestor queries, and contextual RO-Crate JSON-LD | Does not guess dependencies from old logs; not a certified Workflow Run RO-Crate or exact replay |
| §2.2, §4.3 No silent field loss | Reader tests checked mostly projected standard columns | New interfaces record unknown versions and unnormalized fields; dbCAN native tables persist with the project; `loss_report` reloads cleanly | 100% field/round-trip gates across all G0 formats still incomplete |
| §3.9 Core vs. extensions | BGC/defense/VF expanded early, risking inclusion in first-paper claims | Preserved compatible interfaces, explicitly marked as extensions; added machine-readable first-paper scope/maturity | Existence of a namespace does not equal L3/L4 support |
| §3.10 Two complete workflows | 14 local recipes did not equal complete Workflow A/B | Reset full Workflow A/B to L0; documented missing links and formal profiles | No fabricated FASTQ→multi-layer objects or real external tool runs in this round |
| §5 Main case | Five-biome extreme GCMeta was placed in the main-case slot | Restored ≥30-sample wastewater–receiving-water cohort as main case; GCMeta stays an interop case | No qualifying metadata-complete main cohort confirmed yet; accessions/counts are not fabricated |
| §4.10 Maturity | 584/52 tests could not prove biological or workflow fidelity | Added `framework_inventory()` with conservative component grading | Unit tests, L3 equivalence validation, and L4 real end-to-end evidence kept separate |
| §5.7 GCMeta target API | `core_genes` naming diverged; only species overlap exported | Added `core_prevalent_genes` compatibility entry and shared/unique MAG sets | Five-biome KEGG/ARG/CAZyme and cross-module joint real case remain open |

## Implementation status of plan constraints (§3.8)

| §3.8 Constraint | Current status |
| --- | --- |
| 1 Unique entity IDs | Draft store enforces uniqueness of `(entity_type, canonical ID)`; natural IDs stored separately with explicit namespaces |
| 2 Source/target existence | Enforced; rejects unreported dangling endpoints |
| 3 Coordinates within contig | Loci use `0-based-half-open`, checking bounds, parent contig, and assembly consistency |
| 4 Annotation database/version | Unknown values enter loss report; fail strict validation; same-database version conflicts reported explicitly |
| 5 Measurement unit | New typed assays must declare entity, measurement type, and unit together; legacy data does not fabricate declarations |
| 6 per-sample / coassembly | Explicit strategy and input `Sample` relations; subsetting shared coassemblies does not turn them into single-sample reassemblies |
| 7 Cascading subset | Covers modeled owners/paths across main subset, `subset_samples`, and MAG subset; opaque tables do not guess scope |
| 8 Preserve merge conflicts | Project-level namespaces preserve both sides; matrix-level refuses silent mixing of units or database concepts |
| 9 Retain raw prediction scores/evidence | Preserves original scores and `score_type`, never converting to a unified probability |
| 10 `loss_report` | Machine-readable structure implemented and propagated on new paths; full coverage of legacy adapters pending |
| 11 Database upgrades yield new lineage | Graph node IDs are immutable, allowing new DB/run/output branches; automated execution integration pending |
| 12 prediction ≠ observed | `predicted_host` and `external_host_prediction` carry explicit promotion-blocking rules |
| 13 Traceable abundance conversion | Common `pp` transforms and many-to-many projections track unit history; full audit across all transform APIs pending |
| 14 Testable, rollbackable migration | Unknown schema versions are rejected; full semantic migration registry/rollback **not yet implemented** |

These checks cover the explicit draft constraints and do not imply that all
schema competence questions or submission gates have passed.

## Repositioning the two reference workflows

**Formal profile of A:** manifest → FASTQ validation → `fastp` → host removal →
`MetaPhlAn` → `HUMAnN` → sample alignment → `MuThetaData` → analysis. Existing
components do not replace a complete typed pipeline, pinned DB/container
identities, native-output comparisons, relation construction, provenance, and a
public real-data tutorial.

**Formal profile of B:** QC → `MEGAHIT` → mapping/coverage → selected binner →
`DAS Tool` → `CheckM2`/`GUNC` → `GTDB-Tk` → `Prodigal` →
ARG/MGE/CAZyme/function → relational objects. `CONCOCT`/`DAS Tool`/`MOB-suite`
paths, versioned typed outputs, complete chaining, and run evidence still need
completion. Old recipes or partial historical server logs are not promoted to
L4 reference workflows.

Docker/Apptainer, Slurm, complete cache keys including container/database/schema
digests, exact/current-database replay, and 25/50/75% fault injection also
remain to be implemented and verified. Existing runners, statistics, and
plotting calls are not yet all wired into the new DAG; the existence of an
explicit graph interface does not prove that arbitrary main figures already trace
automatically back to raw inputs and databases. Full open bundles and schema
rollback were also incomplete in this round.

## Data and scientific cases

G0: small native format fixtures and relational semantic test cases exist, but
the full plan-specified fixture layout—expected entities/relations, loss
reports, checksums, and cross-format conformance corpus—is not yet complete.

G1: numerical unit tests exist, which do not substitute for reference
comparisons under matched settings against `scikit-bio`, external artifact
frameworks, `vegan`, and official R method implementations with preset
tolerances, Procrustes, Monte Carlo, and FDR/power gates.

G2/G3: at least three CAMI scenarios and two mock validations remain to run.
This round launched no server jobs, downloaded no large datasets, and treated no
unknown ground truth as a benchmark.

G4: scalability on \(10^5 \times 10^5\) sparse matrices and large relation
queries is not yet proved. New project-merge tests forbid accidental sparse
densification; the relational layer currently executes in memory on pandas. JSON
convenience export still materializes sparse matrices and must not be used for
large-scale exchange; native persistence keeps CSR.

G5: the primary scientific story must treat `Sample` as the statistical unit,
control for site/season/batch/depth/treatment, handle coassembly and sampling
dependence, include housekeeping and randomized-relation negative controls, and
report effect sizes and CIs. No real urban water-system cohort satisfying these
conditions has been assembled yet.

The five-biome GCMeta metadata case stands as input, count, and conflict-check
evidence. Historical figures of 46,228 membership records, 40,487 MAGs, and 54
conflicting MAGs belong to prior runs and are not presented as a completed
KEGG/ARG/CAZyme full-function case; the updated objects write separate local
outputs with explicit scope markers.

## Development order after rework

1. Freeze first-paper scope and L0–L4 evidence rules; decide release only after
   local review passes.
2. Expand and review the ThetaSpec draft: field dictionary, ontologies,
   versioning, scope, migration, and conformance.
3. Unify formal readers onto typed stores and loss reports to complete open
   exchange for relation-aware objects.
4. Complete Reference Workflows A/B along with container/database registries and
   cache/replay.
5. Deliver E1–E9 evidence covering schema, I/O, numerics, CLI fidelity,
   CAMI/mock, performance, recovery, and usability.
6. Establish the wastewater–receiving-environment sample case, then complete
   GCMeta/MGnify external interoperability.

Do not substitute extra API counts for these steps. Existing extension APIs
remain compatible without driving core first-paper development.

## Local review entry points

Selected source regressions in this round: **974 passed, 4 skipped, 1
deselected**. The deselected item is a pre-existing Windows `HOME`/`USERPROFILE`
fixture difference left untouched. API doc coverage: **69 passed** (other doc
tests did not run in that command). After building and isolated-installing an
unreleased local wheel, relational and atomic-save tests passed (**34 passed**).
Ruff and whitespace checks passed. Neither the full Sphinx site nor any
server/container/HPC benchmark was executed. Limited retries were added for
Windows temporary directory sharing/access locks exposed by save tests;
persistent validation failures still raise errors and restore prior outputs,
covering atomic save only rather than full E8 fault injection.

- Authoritative plan: `docs/design/ThetaVerse_Framework_Complete_Plan_CN.md`.
- Implementation: `core/spec.py`, `core/relations.py`, `core/lineage.py`, with
  object and persistence integration.
- Cross-layer queries/merging: `integrate/_relations.py`,
  `integrate/_project_merge.py`.
- Tests: `tests/test_thetaspec_relations.py` (covers only part of E1/E2/E7, not
  the full conformance suite).
- First-paper scope: `capabilities.framework_inventory()`; the older 40-row
  external reference workflow table is a supplementary interface list.
- Pre-rework snapshots, authoritative document hash, latest tests, and local
  demo outputs: in the review directory beside the project.

All prior implementation results remain traceable. This report never writes
uncompleted future work as finished, nor infers upload authorization from
release checklists in documentation.
