# Maturity inventory: what the paper may claim

The framework plan (`docs/design/ThetaVerse_Framework_Complete_Plan_CN.md`,
section 4.10) grades every capability L0–L4 and fixes the claiming rule: the
main text and abstract may describe only **L3–L4** as formally supported;
L1–L2 belongs in the Supplement capability inventory. This document records
where each domain actually stands, with the evidence that puts it there.

## What counts as evidence

Two classes, and the difference matters for what travels:

- **Repository evidence** — tests, fixtures, committed benchmarks and executed
  notebooks. Verifiable by anyone from a clean checkout.
- **Environment evidence** — real-tool runs. The external verification matrix
  (`thetaverse.external.verification_matrix()`) reported 59 tool adapters in a
  historical 2026-11-24 snapshot; on that machine all 59 were
  `missing_executable` or `missing_package`. Adapter maturity therefore cannot
  be raised from that environment, only assessed. The expanded 2026-12-05 MAG
  P1a inventory is also blocked: all thirteen required tools and three databases
  are missing.

## Inventory

For non-adapter components, L2 records executable contract/smoke validation. An
external adapter is not awarded L2 until a real executable has been invoked and
smoke-tested; simulated tools remain software evidence only.

| Domain | Level | Repository evidence | Gap to the next level |
| --- | --- | --- | --- |
| Core data model and ThetaSpec semantics | L2 | round-trip tests (`test_io.py`), structural rejection of invalid graphs, subset/merge/coassembly relation tests (`test_thetaspec_relations.py`), three-stack byte-identical results, closed-vocabulary pins and the freeze migration chain (`test_thetaspec_vocabulary.py`; ThetaSpec frozen at `1.0` on 2026-11-26, decision in `thetaspec-freeze-decision.md`) | independent reference conformance and the E1 gate as a recorded CI-grade pass |
| I/O readers (MetaPhlAn, kraken2, HUMAnN, GTDB-Tk, CARD, dbCAN, eggNOG, VFDB, PlasmidFinder, CAMI, QZA, BIOM, GCMeta) | L1 | per-format reader tests with fixtures, machine-readable loss reports, unit and database-version preservation tests | G0 golden fixtures with expected parquet relations and checksums, per the plan's fixture layout |
| Numerical methods (alpha/beta diversity, ordination, PERMANOVA, differential abundance) | L3 | scikit-bio reference tests (`test_s3_numerical_reference.py`), anammox parity, three-stack invariance | remaining reference implementations (vegan, official R method implementations) are deliberately out of scope and must stay unclaimed |
| Machine learning, longitudinal, network | L2 | unit tests plus executed tutorials on real cohorts (Zeller 2014, MMUPHin) with BH-corrected statistics | independent reference equivalence and independent-cohort validation beyond the tutorial cohorts |
| External tool adapters (59 in the verification matrix) | L1 | adapter semantics tests: dry-run planning, zero-exit rejection, resume validation, output validators (`test_external_*.py`); synthetic three-path fastp contract harness (`tools/evidence/e4.py`); 12 MAG capability contracts with four executable checkers and eight declared-only boundaries | real executable smoke tests for L2, then E4 three-way comparison (direct CLI vs adapter vs an independent pinned reference workflow) on a tools-equipped machine |
| Real MAG P1a depth-based MetaBAT2 single-sample workflow | L0 for real execution; L1 component contracts | preregistration protocol, thirteen-tool/three-database fail-closed preflight, SHA256 content deduplication, input/QC/relation/bundle checkers, digest-pinned container probe, read-only evidence mounts, post-execution identity checks, terminal-report integrity, `tools.evidence.mag_pilot` harness and evidence register; no positive workflow has run | provision real paired reads, tools, databases, container and baseline; pass P1a-G0 through P1a-G7 within the declared `pass_scope`; `inventory_complete` is not execution authorization and pending postconditions are not passes |
| Workflow engine, provenance, fault recovery | L2 | execution-contract campaign `test_e7_e8_fault_recovery.py` (26 tests): interruption at 25/50/75% of a chain, 15-field manifest corruption sweep all detected, unreadable manifests, tampered/missing outputs, stale-lock refusal, database change producing new lineage, deterministic manifests, per-step traceability | independent reference equivalence plus container and HPC execution environments; real MAG cache/resume and complete input/tool/database/container identity remain pilot gates |
| GCMeta catalogue interoperability | L1 | catalogue tests: official headers, membership semantics, conflicting snapshots preserved, annotation coverage and deduplication, enrichment with independence checks, round-trip (`test_gcmeta_catalogue.py`) | the plan's five-biome comparative case as a runnable analysis |
| Tutorials | material for L4, not L4 itself | Historical pre-MAG-rework snapshot (not recomputed): 18 executed notebooks, 145 code cells with embedded outputs, 32 figures, real-cohort cases with published-signature cross-checks. This is not a current inventory. | E9 requires 2–3 non-developers completing the maintained path in a clean environment with recorded success rates |

## What cannot be claimed yet

Stated plainly so the manuscript does not inherit them by accident:

1. **Real-tool workflow fidelity (E4).** The synthetic fastp harness verifies
   orchestration and failure contracts only. The expanded thirteen-tool MAG P1a
   inventory is blocked, and no adapter has a recorded equivalence run against
   its direct CLI and an independent pinned reference workflow in any environment currently
   available to this repository. Adapters may be described as implemented and
   semantically tested, not as validated equivalents.
2. **CAMI truth-based evaluation (E5).** The CAMI reader exists; no
   OPAL/AMBER-style evaluation has been run, and the three required scenarios
   (G2 data) are not in the repository.
3. **External usability (E9).** Tutorials exist; no external user test has
   been run.
4. **The wastewater main case.** The plan's primary story is a WWTP cohort of
   at least 30 samples across influent, treatment, effluent and receiving
   water. The real cohorts in hand are CRC/gut (Zeller, MMUPHin,
   upstream reads-to-tables workflows). The main-case data does not exist yet.
5. **Replay.** `core/lineage.py` states explicitly that the lineage graph
   does not execute tools or promise exact replay; provenance records are
   complete enough to reconstruct how a dataset reached its state. The E7–E8
   campaign proves the tested fault cases, not arbitrary exact replay or a
   real MAG cache/resume campaign. Complete input/tool/database/container cache
   identity and container/HPC execution remain open. Nothing beyond the tested
   scope may be written.
6. **Performance.** Committed matrix-memory benchmarks exist; the
   target-hardware rerun is open, so no new GPU or compiled-backend
   performance claim is available.

## Claiming checklist for the manuscript

For every capability sentence in the main text, confirm: an L3 or L4 row above
covers it, the evidence is repository-resident or the run is recorded with
version and date, and none of the six open items above is being assumed. The
four prohibited equivalences from the plan (section 5.6) — co-occurrence is
not co-location, same MAG is not confirmed host, predicted host is not
experimentally confirmed, MGE association is not demonstrated mobility —
apply to every results sentence, not only the wastewater case.
