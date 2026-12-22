"""Registered schema migrations preserve meaning; unknown versions are rejected.

Each hop in :data:`_MIGRATION_CHAIN` is a tag update with an explicit lineage
event, never a biological reinterpretation. The chain terminates at the frozen
``THETASPEC_VERSION``; sources outside the chain are rejected, not guessed.
"""

from __future__ import annotations

import copy

from .exceptions import ValidationError
from .spec import THETASPEC_VERSION

_MIGRATION_CHAIN = {
    "1.0-draft.1": "1.0-draft.2",
    "1.0-draft.2": "1.0",
}

#: Tags that load paths accept and upgrade through the chain to the current
#: version. Importers use this instead of hard-coding predecessor literals.
KNOWN_PREDECESSORS = frozenset(_MIGRATION_CHAIN)


def _migrate_tag(source):
    if source not in _MIGRATION_CHAIN:
        raise ValidationError(f"no registered schema migration from {source!r}")
    return _MIGRATION_CHAIN[source]


def migrate_measurement(declaration):
    """Upgrade through the registered chain, preserving unknown fields."""
    result = copy.deepcopy(declaration)
    source = result.get("schema_version")
    visited = set()
    while source != THETASPEC_VERSION:
        if source in visited:
            raise ValidationError(f"migration cycle at {source!r}")
        visited.add(source)
        result["schema_version"] = _migrate_tag(source)
        source = result["schema_version"]
    return result


def migrate_relational_payload(payload, *, target_version=THETASPEC_VERSION):
    """Registered chain migration with one explicit lineage event per hop.

    IDs, coordinates, units, evidence scores, original metadata and database
    versions are unchanged. No historical tool execution is reconstructed.
    This function accepts decoded tables, not executable serialized objects.
    """
    if target_version != THETASPEC_VERSION:
        raise ValidationError("unsupported schema migration target")
    result = copy.deepcopy(payload)
    source = result.get("schema_version")
    visited = set()
    while source != target_version:
        if source in visited:
            raise ValidationError(f"migration cycle at {source!r}")
        visited.add(source)
        target = _migrate_tag(source)
        graph = result.get("provenance_graph") or {"nodes": {}, "edges": []}
        if hasattr(graph, "to_dict"):
            graph = graph.to_dict()
        graph = copy.deepcopy(graph)
        nodes, edges = graph.setdefault("nodes", {}), graph.setdefault("edges", [])
        frozen_hop = target == THETASPEC_VERSION
        base = "schema-freeze" if frozen_hop else "schema-migration"
        key, counter = base, 0
        while key in nodes:
            counter += 1
            key = f"{base}-{counter}"
        parents = set(nodes) - {parent for parent, child in edges}
        nodes[key] = {
            "kind": "schema_freeze" if frozen_hop else "schema_migration",
            "source_schema": source,
            "target_schema": target,
            "changes": (["draft_to_frozen_tag"] if frozen_hop else ["compatible_draft_tag_update"]),
            "interpretation": "no biological reinterpretation or database upgrade",
        }
        edges.extend([parent, key] for parent in sorted(parents))
        result["provenance_graph"] = graph
        result["schema_version"] = target
        source = target
    return result
