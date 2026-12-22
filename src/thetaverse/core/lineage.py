"""Explicit dependency DAG, separate from the legacy chronological event log."""

from __future__ import annotations

import copy
import json
import re
from urllib.parse import quote

from .exceptions import ValidationError
from .spec import identifier


class ProvenanceGraph:
    """Immutable-ID nodes and parent→child dependency edges, with cycle checks.

    A graph records lineage. It does not execute tools or promise exact replay.
    Old log entries are not promoted to dependency edges by temporal proximity.
    """

    def __init__(self, nodes=None, edges=None):
        self._nodes = copy.deepcopy(nodes or {})
        self._edges = [tuple(edge) for edge in (edges or [])]
        self.validate()

    @property
    def nodes(self):
        return copy.deepcopy(self._nodes)

    @property
    def edges(self):
        return list(self._edges)

    def add(self, node_id, kind, *, parents=(), **metadata):
        node_id, kind = identifier(node_id, "node_id"), identifier(kind, "kind")
        if isinstance(parents, str):
            raise ValidationError("parents must be an iterable of node IDs")
        parents = list(parents)
        candidate = {"kind": kind, **copy.deepcopy(metadata)}
        if node_id in self._nodes:
            raise ValidationError("provenance node ID already exists; create a new version/lineage")
        trial = self.copy()
        trial._nodes[node_id] = candidate
        trial._edges.extend((parent, node_id) for parent in parents)
        trial.validate()
        self._nodes, self._edges = trial._nodes, trial._edges
        return node_id

    def validate(self):
        for key, node in self._nodes.items():
            identifier(key, "node_id")
            identifier(node.get("kind"), "node.kind")
            if "sha256" in node and not re.fullmatch(r"[a-f0-9]{64}", str(node["sha256"])):
                raise ValidationError("provenance sha256 must be a lowercase SHA256 digest")
        pending = {key: set() for key in self._nodes}
        for parent, child in self._edges:
            if parent not in pending or child not in pending:
                raise ValidationError("dangling provenance edge")
            pending[child].add(parent)
        complete = set()
        while pending:
            ready = {key for key, parents in pending.items() if parents <= complete}
            if not ready:
                raise ValidationError("provenance graph contains a cycle")
            complete.update(ready)
            for key in ready:
                del pending[key]
        return self

    def ancestors(self, node_id):
        if node_id not in self._nodes:
            raise ValidationError(f"unknown provenance node {node_id!r}")
        found, frontier = {node_id}, {node_id}
        while frontier:
            parents = {a for a, b in self._edges if b in frontier} - found
            found.update(parents)
            frontier = parents
        return {key: copy.deepcopy(value) for key, value in self._nodes.items() if key in found}

    def copy(self):
        return ProvenanceGraph(self._nodes, self._edges)

    def to_dict(self):
        return {"nodes": self.nodes, "edges": [list(edge) for edge in self._edges]}

    @classmethod
    def from_dict(cls, payload):
        return cls((payload or {}).get("nodes"), (payload or {}).get("edges"))

    def to_ro_crate(self, *, name="ThetaVerse lineage"):
        """Export contextual lineage as RO-Crate 1.1-compatible JSON-LD.

        Payload is not bundled. This is not a certified Workflow Run RO-Crate
        profile implementation and contains no executable replay recipe.
        """

        def node_id(key):
            return "#node-" + quote(key, safe="")

        graph = [
            {
                "@id": "ro-crate-metadata.json",
                "@type": "CreativeWork",
                "about": {"@id": "./"},
                "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
            },
            {
                "@id": "./",
                "@type": "Dataset",
                "name": name,
                "description": "Contextual lineage only; external payloads are references.",
                "mentions": [{"@id": node_id(key)} for key in self._nodes],
            },
        ]
        for key, node in self._nodes.items():
            graph.append(
                {
                    "@id": node_id(key),
                    "@type": "CreativeWork",
                    "name": key,
                    "additionalType": "urn:thetaverse:lineage:" + quote(node["kind"]),
                    "description": json.dumps(node, ensure_ascii=False),
                    "isBasedOn": [{"@id": node_id(a)} for a, b in self._edges if b == key],
                }
            )
        return {"@context": "https://w3id.org/ro/crate/1.1/context", "@graph": graph}
