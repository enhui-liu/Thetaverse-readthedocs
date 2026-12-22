"""First-paper scope and conservative, evidence-based maturity declarations."""

from __future__ import annotations

import copy

MATURITY_LEVELS = {
    "L0": "Planned: design only; complete capability not delivered",
    "L1": "Import: readable/standardized results; not CLI or biological equivalence",
    "L2": "Adapter: execution and smoke test; not full reference equivalence",
    "L3": "Validated: direct CLI/reference equivalence with recorded evidence",
    "L4": "Reference: public end-to-end data, lineage, tutorial and case validation",
}
_ROWS = [
    (
        "ThetaSpec",
        "core",
        "L2",
        "Frozen at 1.0 with validators and migration chain; independent conformance and E1 remain open",
    ),
    (
        "ThetaData/SparseThetaData/MuThetaData",
        "core",
        "L2",
        "Round-trip, relational, subset and merge contracts; independent reference conformance remains open",
    ),
    (
        "taxon",
        "core",
        "L1",
        "Readers and analysis exist; golden-fixture and six-domain L3 evidence incomplete",
    ),
    (
        "function",
        "core",
        "L1",
        "Native imports/projection exist; complete KO/module/pathway validation pending",
    ),
    (
        "mag",
        "core",
        "L1",
        "Readers and component adapters exist; real-tool reference workflow and P1a pilot remain open",
    ),
    ("arg", "core", "L1", "Existing harmonization; ontology/version/locus conformance incomplete"),
    ("mge", "core", "L1", "Typed import/context; no new host or mobility prediction model"),
    (
        "cazyme",
        "core",
        "L1",
        "Legacy format imports; full versioned MAG/CGC context validation pending",
    ),
    (
        "integrate",
        "core",
        "L2",
        "Typed queries, subset, merge and coassembly relations; complete independent conformance pending",
    ),
    (
        "numerical methods",
        "core",
        "L3",
        "Alpha/beta diversity, ordination, PERMANOVA and differential abundance have recorded reference tests",
    ),
    (
        "plotting",
        "core",
        "L2",
        "Executed plotting contracts and tutorials; no independent rendering-equivalence claim",
    ),
    (
        "workflow_A",
        "reference_workflow",
        "L0",
        "Component recipes are not the complete MetaPhlAn+HUMAnN reference profile",
    ),
    (
        "workflow_B",
        "reference_workflow",
        "L0",
        "Complete DAS Tool/MAG/annotation/relations reference profile not delivered; dRep dereplication, CoverM abundance and multi-sample coassembly are not implemented",
    ),
    (
        "GCMeta",
        "interoperability_case",
        "L1",
        "Catalogue import and round-trip; five-biome comparative case remains open",
    ),
    (
        "tutorials",
        "core",
        "L2",
        "Executed notebooks are material for L4; external usability and real-data end-to-end validation remain open",
    ),
    (
        "wastewater_case",
        "primary_case",
        "L0",
        "No verified >=30-sample complete-metadata cohort yet",
    ),
    ("vf", "extension", "L1", "Existing VFDB reader; outside first-paper core claims"),
    ("bgc", "extension", "L1", "Native output readers; outside first-paper core claims"),
    ("defense", "extension", "L1", "Native output readers; outside first-paper core claims"),
    (
        "strain",
        "extension",
        "L1",
        "Existing API retained for compatibility; outside dev MAG-first and first-paper core claims",
    ),
    (
        "longitudinal",
        "extension",
        "L2",
        "Existing API and tutorial contracts; outside dev MAG-first and no independent-cohort claim",
    ),
    (
        "network",
        "extension",
        "L2",
        "Existing API and tutorial contracts; outside dev MAG-first and no independent-cohort claim",
    ),
    (
        "cross_cohort_ML",
        "extension",
        "L2",
        "Existing API and tutorial contracts; no new training/model work in this plan",
    ),
    ("agent/GPU/eukMAG/Web", "extension", "L0", "No first-paper claim or new deployment"),
]


def framework_inventory():
    """Return first-paper roles and conservative capability-level maturity.

    L1 is not assigned to every operation within a namespace: this inventory
    rates the complete planned component. Component smoke tests never upgrade
    an entire reference workflow. L3 is limited to components with recorded
    reference or executed-family evidence; L4 remains unclaimed.
    """
    return copy.deepcopy(
        [
            {
                "component": name,
                "role": role,
                "maturity": level,
                "formal_support": level in {"L3", "L4"},
                "evidence_boundary": notes,
                "publication_allowed": level in {"L3", "L4"},
            }
            for name, role, level, notes in _ROWS
        ]
    )
