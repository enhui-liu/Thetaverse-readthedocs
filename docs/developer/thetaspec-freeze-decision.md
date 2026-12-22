# ThetaSpec 1.0 freeze decision package

**DECISION (2026-11-26): Option A executed — ThetaSpec frozen at `1.0`.**

The owner delegated the choice with the constraint that it fit the project and
follow scientific reasoning. The rationale, in the order that decided it:

1. **The contract has demonstrated empirical stability.** draft.1→draft.2 was
   a pure tag update ("compatible_draft_tag_update", no semantic migration),
   and the entire adversarial verification campaign — 18 executed tutorials,
   the 3404-test gate run, three-stack byte-identical results — ran against
   draft.2 semantics without finding a spec defect. Two stable drafts with
   zero semantic churn is exactly the condition a draft period exists to
   establish.
2. **The guards survived contact with real data.** The MAG-replicate,
   integer-count and predicted-host-promotion guards all fired correctly
   during tutorial execution. A contract that correctly refuses invalid use
   under adversarial use is ready to be a contract.
3. **"The main case may need new vocabulary" does not argue for deferral.**
   Post-1.0 growth goes through the same registered-migration mechanism the
   draft series already proved (Part 3b). Freezing changes the *promise* —
   semantics change only via auditable migrations — not the ability to grow.
   The growth policy is fixed here (see below).
4. **Option B was rejected** because its extension machinery would solve a
   problem nothing exercises yet (YAGNI), its spec-surface split weakens the
   plan's "unified contract" narrative, and inspection showed the bridge and
   catalogue are *consumers* of the contract, not vocabulary extensions of it
   — freezing the vocabularies does not couple ThetaSpec to an external
   release cadence. **Option C was rejected** as over-caution at direct cost
   to the paper's central claim under the plan's own claiming discipline.

Ratifications executed with the freeze (Part 4 items): the absence-marker
canonicalization in `spec.table` is **ratified** — it is the precondition for
strict E2 round-trip verification, without which "no silent loss" cannot be
asserted. `conflicting`/`unknown` statuses are **kept** as the external-table
entry vocabulary (Part 1 sweep; narrowing would reject user tables while
breaking nothing first-party). Growth policy: post-1.0 vocabulary changes are
registered migrations with lineage events (minor spec versions); no silent
broadening — enforced by the vocabulary pins in
`tests/test_thetaspec_vocabulary.py`.

Implementation state: the freeze is implemented as of 2026-11-26 —
`THETASPEC_VERSION = "1.0"` (``spec.py:13``), the chain migration of Part 3b is
implemented in `core/migration.py` (predecessor map, per-hop lineage events,
`schema_freeze` node for the final hop), the three load paths
(`relations.py`, `io/_bundle.py`, `set_measurement`) accept all
`KNOWN_PREDECESSORS` through the chain, and the vocabulary pins are in place.
A post-freeze full-suite rerun produced 3426 passed with a failure set
identical to the pre-freeze gate, item by item, and a draft.2 artifact saved
before the freeze loads under the frozen code reporting schema 1.0. All
changes are uncommitted and await user review; nothing has been pushed,
published or deployed.

---

The remainder of this document is the decision package as it was compiled
before the decision, kept verbatim as the evidence base. Where it says the
document "prepares but does not make" the decision, that applied at compile
time and is superseded by the section above.

This document prepares — and deliberately does not make — the decision to
freeze ThetaSpec at version 1.0. Per the framework plan
(`docs/design/ThetaVerse_Framework_Complete_Plan_CN.md`, section 3.2), ThetaSpec
is the paper's most important contribution; per section 5.6, claims about it
must not outrun what is defined and tested. The version at compile time was
`1.0-draft.2` (`src/thetaverse/core/spec.py:13`). The inventory was compiled
read-only on 2026-11-24; at that stage the only files touched were this
document and its `toctree` entry.

Method: every surface element below was read from source and mapped to the
tests that pin it, with two independent search passes per guard (the first
pass produced one false negative — the MAG replicate guard is in fact pinned —
which is why message-text greps alone were not trusted). Anything that could
not be verified is marked as such rather than inferred.

## Part 1 — inventory of the draft.2 semantic surface

| # | Surface element | Definition | Pinned by | User-visible dependency |
| --- | --- | --- | --- | --- |
| 1 | Closed entity-type set (14 types) | ``spec.py:14-31``; rejection at ``relations.py:62`` | indirect only: relation-pair validation exercises the types; no test asserts the full set or the unknown-type rejection | every store construction; `entity_type` on every ThetaData |
| 2 | Typed relation graph — 11 relation types, each with allowed endpoint pairs | ``relations.py:23-48`` | `tests/test_thetaspec_relations.py::test_structural_errors_are_rejected_not_silently_dropped` (8 fault classes: dangling endpoint, missing evidence, missing lineage, duplicate ID, coordinate, contig scope, assembly scope, host-promotion) | `build_project`, `RelationalState`, project merge/subset |
| 3 | Relation status vocabulary + predicted-host rule | ``spec.py:32-34``; ``relations.py:149`` ("predicted host cannot be promoted to observed") | same fault-parametrized test, `prediction` fault | project validation; underpins the 5.6 wording rules |
| 4 | Evidence type vocabulary (11 types) | ``spec.py:35-49`` | exercised through the same fixture; no closed-set assertion | evidence store; the ARG–MGE–host narrative |
| 5 | Unperformed assay ≠ negative outcome | ``relations.py:92-98`` | `test_unperformed_assay_cannot_be_a_negative` (``test_thetaspec_relations.py:263``) | loss-report semantics; "no missing value is a negative" |
| 6 | Unknown annotation versions preserved but not certified | ``relations.py`` validate(strict) path | `test_unknown_annotation_versions_preserved_but_not_certified` (line 253) | database-version handling in every reader |
| 7 | Measurement contract — entity/measurement/unit declared together; fixed unit pairings | ``spec.py:92-128`` (`Measurement.__post_init__`, `fixed_units`) | indirect: fixture-execution tests assert `entity_type`/`unit` on results (e.g. ``test_s3_core_analysis.py:70,283``); the incompatible-pair rejection is pinned since 2026-11-26 in `tests/test_thetaspec_measurement.py` | `read_abundance_table(..., measurement_type=, unit=)`; the rarefy precondition hit by the preprocess tutorial |
| 8 | Sample-level statistics guard — MAG rows are not replicates | ``core/statistics.py:8-19``; applied in differential and diversity entry points | `test_mag_rows_are_not_sample_replicates` (``test_s3_core_analysis.py:362``, parametrized over mantel/procrustes/PERMANOVA-family) | the guard the annotation/end_to_end/interop tutorials hit; the pseudoreplication rule the paper argues for |
| 9 | Curated integer-count entry | e.g. fractional chao1 rejection | `test_fractional_chao1_rejected_by_curated_entry` (``test_s3_core_analysis.py:374``) | diversity entry points |
| 10 | `set_measurement` conflict rule | ``spec.py:128``; conflict raise at :176 | `tests/test_thetaspec_measurement.py` (pinned 2026-11-26: identical redeclaration accepted, any field difference conflicts, incompatible pairing rejected, pairing evaluated before the conflict rule, partial and empty declaration rules) | `thetadata.py`, `io/_contracts.py`, `enzyme/_projection.py`, `io/_migration.py` |
| 11 | Typed-rarefaction guard | ``pp/_measurement.py:33`` | `tests/test_thetaspec_measurement.py` (pinned 2026-11-26: declared relative_abundance rejected, declared read_count accepted, undeclared legacy passthrough, undeclared layer rejected) | the preprocess tutorial needed this exact guard satisfied |
| 12 | `spec.table` canonicalization (identifiers; single absence marker) | ``spec.py:196-221`` | indirect: `test_io_interop.py::test_parent_relations_survive_assay_return_and_h5mu` (the test that caught the non-canonical absence markers) | all three stores; every project round-trip |
| 13 | LossReport schema `thetaverse.loss-report/v1` | ``spec.py:59-89`` | round-trip and reader loss-report tests | machine-readable "what did not survive" contract |
| 14 | Draft migration draft.1 → draft.2 | ``core/migration.py:10-59`` | `tests/test_s2_relational_project.py:333-346` | loading artifacts saved by earlier drafts; unknown versions rejected (``migration.py:20,38``) |
| 15 | Draft version constant | ``spec.py:13`` | asserted literally as `"1.0-draft.2"` in `test_draft_contract_and_complete_hand_sized_project` (``test_thetaspec_relations.py:196``) — a freeze touches this test mechanically | introspection, manifests (`_runner.py` embeds it in `execution_identity`) |

Resolved 2026-11-26 (was the one known-unverified item): a full source sweep
found **no first-party writer** of `relation_status = "conflicting"` or
`"unknown"`. The builders emit exactly three statuses — `mapped`
(``integrate/_builder.py:238``), `inferred_membership` (:365),
`imported_prediction` (:537). The vocabulary values exist for **user-supplied
relation tables**: `RelationStore` validates against the vocabulary
(``relations.py:134-135``) and the predicted-host rule explicitly accepts
`conflicting` alongside `imported_prediction` (``relations.py:144-148``). The
`conflicting` string in `arg/_ontology.py:41` is a different axis
(`mapping_status` on ARO ontology mappings, which rejects conflicting rows at
:79 rather than storing them). Freeze relevance: keeping the two statuses is a
contract promise that external tables may carry them; dropping them would
reject such tables without breaking anything first-party. That is now a small
owner decision (checklist item 4) instead of an unknown.

## Part 2 — stability layering

**Tier A — load-bearing; freezing is a version bump plus ratification.**
Items 2, 3, 5, 6, 8, 9, 12, 13. These carry user-visible behavior, are pinned
by tests (behavior-level, not message-text), and were exercised end-to-end by
the gate record and the tutorials. The E7-E8 campaign additionally pins the
execution-contract side: manifests embed `schema_version`, so a ThetaSpec
change invalidates caches by construction.

**Tier B — must be decided before a 1.0 freeze.**

1. ~~Two contract rules ship without regression tests~~ **Resolved
   2026-11-26**: both are now pinned by `tests/test_thetaspec_measurement.py`
   (11 tests; see items 10 and 11). Freezing no longer certifies untested
   behavior on these two rules.
2. There is no stated policy for extending the entity/relation/evidence
   vocabularies after 1.0. The plan's main case (section 5.1, wastewater) may
   need new relation types (e.g. receiving-water context); whether that
   happens through a minor-version migration or an extension mechanism is a
   design decision, not code.
3. `conflicting` and `unknown` statuses have no first-party writer (sweep of
   2026-11-26, above): keep them as the external-table entry vocabulary, or
   narrow the vocabulary to what the builders produce. Owner decision.

**Tier C — fluid; keep in draft or define an extension path.**

1. External adapter contracts track independently versioned tools; freezing
   them inside ThetaSpec would couple the schema to a third party's release
   cadence.
2. The GCMeta catalogue namespace (audited 2026-11-10, one audit cycle old).
3. The paper's main-case data does not exist yet (maturity inventory,
   "cannot be claimed" item 4); vocabulary it would demand is unknown, which
   is itself an argument against freezing every list closed today.

## Part 3 — freeze options and consequences

**Option A — freeze as-is to 1.0.**
Mechanics: bump ``spec.py:13``, update the literal assertion at
``test_thetaspec_relations.py:196``, and — mandatory in every option — register a
`1.0-draft.2 → 1.0` migration in `core/migration.py`. The current code
rejects unknown sources (``migration.py:19-20``, 37-38), so without that
registration every 0.3.0 artifact would fail to load after the freeze.
Consequences: the paper can describe a frozen, versioned contract (strongest
E1 posture); Tier B items 1 and 2 are pinned as of 2026-11-26, so nothing certified is
untested; the migration burden on 0.3.0 artifacts is one registered tag
migration with an explicit lineage event, matching the draft.1→draft.2
precedent (``migration.py:24-59``). **Selected — see the decision at the top.**

**Option B — freeze the stable core only.**
Declare Tier A items as ThetaSpec 1.0 and move the bridge/catalogue surfaces
(Tier C) behind an explicit extension namespace that carries its own version.
Consequences: cleanest claims — nothing frozen is unpinned; extension policy
becomes part of the frozen contract itself. Cost: a spec-surface split now
(reader-by-reader audit of which declarations are core versus extension), more
work than A, and the split itself wants a small design note. **Rejected.**

**Option C — defer with release conditions.**
Keep `1.0-draft.2` until the absence-marker decision (Part 4) is ratified, the
extension policy exists on paper, and the main-case data question is answered.
Consequences: no freeze certification; per the claiming rules the paper
describes a draft contract with defined semantics and registered migrations —
still honest, but the flagship sentence weakens from "frozen contract" to
"specified draft with stable core". Migration burden: none beyond the existing
draft mechanism. **Rejected.**

## Part 3b — migration design: `1.0-draft.2 → 1.0` — **implemented 2026-11-26**

The mechanism generalizes the existing draft.1→draft.2 precedent
(``migration.py:24-59``). It is now implemented exactly as designed:

1. **Version bump.** `THETASPEC_VERSION = "1.0"` (``spec.py:13``). ✅
2. **Migration chain.** `migration.py` holds the predecessor map
   `{"1.0-draft.1": "1.0-draft.2", "1.0-draft.2": "1.0"}`; both
   `migrate_measurement` and `migrate_relational_payload` walk the chain, so
   deep artifacts (draft.1) migrate through the intermediate tag in one call,
   and unknown versions are still rejected. ✅
3. **Lineage event.** The final hop records a node of kind `schema_freeze`
   with `changes: ["draft_to_frozen_tag"]` and the interpretation
   "no biological reinterpretation or database upgrade"; intermediate hops
   keep the `schema_migration` node. Pinned by
   `test_freeze_migration_from_draft2_is_one_explicit_lineage_hop` and
   `test_deep_draft1_artifacts_walk_the_chain_to_the_freeze`. ✅
4. **`set_measurement` inline migration** picks the chain up automatically. ✅
5. **Mechanical touches, swept 2026-11-26.** No committed fixture under
   `tests/fixtures` or `tests/data` carries a draft tag. Draft literals live
   in test source only: `test_s2_relational_project.py` (draft.1 migration
   material — kept, with the freeze-hop sibling tests added), the literal
   assertion at ``test_thetaspec_relations.py:196`` (now `"1.0"`), and the two
   draft.1 acceptors, generalized to `KNOWN_PREDECESSORS` through the chain:
   ``relations.py`` (RelationalState) and ``io/_bundle.py`` (bundle manifest). ✅
6. **Cache consequence, stated because it is user-visible.** Workflow
   manifests embed the schema version in `execution_identity`
   (`external/_runner.py`, `_execution_identity`), so every cached workflow
   step invalidates exactly once at upgrade; the first post-upgrade run
   re-executes rather than resuming. This is the intended semantics of a
   schema change under the E7-E8 contract and should be mentioned in the
   release notes.
7. **No rollback.** Migrations are one-way by design; `1.0` is expected to be
   the terminal tag of this chain.

## Part 4 — intersection with recent (uncommitted) library changes

One recent change is a semantic decision made under defect-repair authority
and needed explicit ratification or rollback at freeze time:

- **Absence-marker canonicalization** in `spec.table`, 2026-11-24: all three
  stores now surface one absence marker in optional object columns, because
  in-memory construction produced NaN while both serialization paths
  (`.tvtdata`, `.h5mu`) produced None, making strict round-trip comparison
  impossible (`test_io_interop.py` failure, fixed and re-verified with
  286 related tests). Rationale: pandas-native missing semantics. **Ratified
  with the freeze** — it is the precondition for strict E2 round-trip
  verification.

Two other recent changes are not spec-level and needed no ratification: the
package description rewording (cosmetic) and the `bundle` extra's zarr bound
(packaging).

## Decision checklist for the owner — **resolved 2026-11-26**

1. ~~Pick an option~~ → **Option A executed** (rationale at the top).
2. ~~Ratify or roll back the absence-marker canonicalization~~ → **Ratified**.
3. ~~Approve the draft.2→1.0 migration design~~ → **Approved and implemented**
   (Part 3b, all seven items checked).
4. ~~Extension policy~~ → **Fixed**: post-1.0 vocabulary changes are
   registered migrations with lineage events, no silent broadening, enforced
   by `tests/test_thetaspec_vocabulary.py`; `conflicting`/`unknown` stay as
   the external-table entry vocabulary.
5. Mechanical freeze touches — all executed (Part 3b item 5).

Document status: everything above the horizontal rule is the recorded
decision; the parts below are the evidence base compiled read-only
(2026-11-24 / 2026-11-26). All implementation changes are uncommitted and
await user review.
