"""The frozen 1.0 vocabularies are exactly these sets — no more, no fewer.

ThetaSpec 1.0 was frozen from draft.2 on 2026-11-26 (decision package:
docs/developer/thetaspec-freeze-decision.md). These pins make every
vocabulary change a deliberate, reviewable diff instead of a silent
broadening: adding an entity type, evidence type, relation status or typed
relation must edit this file, which is the freeze's extension gate.

Beyond the closed sets, the rejection paths are pinned so unknown
vocabularies fail loudly at store construction — the pseudoreplication and
evidence-semantics rules depend on these sets staying closed.
"""

from __future__ import annotations

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError
from thetaverse.core.migration import KNOWN_PREDECESSORS
from thetaverse.core.relations import _RELATIONS
from thetaverse.core.spec import (
    ENTITY_TYPES,
    EVIDENCE_TYPES,
    RELATION_STATUS,
    THETASPEC_VERSION,
)


def test_frozen_version_tag() -> None:
    assert THETASPEC_VERSION == "1.0"
    assert {"1.0-draft.1", "1.0-draft.2"} == KNOWN_PREDECESSORS


def test_entity_vocabulary_is_exactly_the_frozen_set() -> None:
    assert {
        "Sample",
        "Assembly",
        "Contig",
        "GeneLocus",
        "MAG",
        "TaxonConcept",
        "FunctionConcept",
        "ARGLocus",
        "ARGConcept",
        "MGERegion",
        "MGEType",
        "CAZymeLocus",
        "HostCandidate",
        "Catalogue",
    } == ENTITY_TYPES


def test_evidence_vocabulary_is_exactly_the_frozen_set() -> None:
    assert {
        "same_contig",
        "same_mag",
        "co_abundance",
        "external_host_prediction",
        "long_read",
        "hi_c",
        "coordinate_overlap",
        "binning",
        "sequence_annotation",
        "taxonomic_assignment",
        "imported_metadata",
    } == EVIDENCE_TYPES


def test_relation_status_vocabulary_is_exactly_the_frozen_set() -> None:
    assert {
        "observed",
        "imported_prediction",
        "inferred_membership",
        "mapped",
        "conflicting",
        "unknown",
    } == RELATION_STATUS


def test_typed_relation_graph_is_exactly_the_frozen_set() -> None:
    assert set(_RELATIONS) == {
        "contains",
        "contributes_to",
        "located_on",
        "binned_into",
        "classified_as",
        "annotated_as",
        "overlaps",
        "same_contig",
        "same_mag",
        "co_abundant_with",
        "predicted_host",
    }


def _entities_with(entity_type):
    return pd.DataFrame(
        {"entity_type": [entity_type], "entity_id": ["x1"]},
    )


def test_unknown_entity_type_is_rejected() -> None:
    with pytest.raises(ValidationError, match="unknown entity type"):
        tv.core.EntityStore(_entities_with("Phantom"))


def test_unknown_evidence_type_is_rejected() -> None:
    evidence = pd.DataFrame({"evidence_id": ["e1"], "evidence_type": ["vibes"]})
    with pytest.raises(ValidationError, match="unknown evidence type"):
        tv.core.EvidenceStore(evidence)


def _relations_with(status, pair=("ARGLocus", "MGERegion")):
    entities = pd.concat(
        [
            _entities_with(pair[0]).assign(entity_id="a1"),
            _entities_with(pair[1]).assign(entity_id="b1"),
        ],
        ignore_index=True,
    )
    relations = pd.DataFrame(
        {
            "relation_id": ["r1"],
            "source_type": [pair[0]],
            "source_id": ["a1"],
            "target_type": [pair[1]],
            "target_id": ["b1"],
            "relation_type": ["same_contig"],
            "relation_status": [status],
            "scope": ["assembly"],
            "evidence_id": ["e1"],
            "provenance_id": ["p1"],
        }
    )
    evidence = pd.DataFrame({"evidence_id": ["e1"], "evidence_type": ["same_contig"]})
    graph = {"nodes": {"p1": {"kind": "tool_execution"}}, "edges": []}
    return entities, relations, evidence, graph


def test_unknown_relation_status_is_rejected() -> None:
    entities, relations, evidence, graph = _relations_with("rumored")
    with pytest.raises(ValidationError, match="unknown relation status"):
        tv.core.RelationalState(
            entities=entities,
            relations=relations,
            evidence=evidence,
            provenance_graph=tv.core.ProvenanceGraph.from_dict(graph),
        )


def test_unsupported_relation_pair_is_rejected() -> None:
    entities, relations, evidence, graph = _relations_with("mapped", pair=("MAG", "Sample"))
    relations["relation_type"] = "contains"
    with pytest.raises(ValidationError, match="unsupported typed relation"):
        tv.core.RelationalState(
            entities=entities,
            relations=relations,
            evidence=evidence,
            provenance_graph=tv.core.ProvenanceGraph.from_dict(graph),
        )
