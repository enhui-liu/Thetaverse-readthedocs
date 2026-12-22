"""ThetaSpec 1.0 entities, typed relations, evidence and structural validation."""

from __future__ import annotations

import copy
import math
import re

import pandas as pd

from .exceptions import ValidationError
from .lineage import ProvenanceGraph
from .spec import (
    ENTITY_TYPES,
    EVIDENCE_TYPES,
    RELATION_STATUS,
    THETASPEC_VERSION,
    LossReport,
    detached_frame,
    table,
)

_RELATIONS = {
    "contains": {("Sample", "Assembly"), ("Sample", "Contig"), ("Assembly", "Contig")},
    "contributes_to": {("Sample", "Assembly")},
    "located_on": {
        (kind, "Contig") for kind in ["GeneLocus", "ARGLocus", "CAZymeLocus", "MGERegion"]
    },
    "binned_into": {("Contig", "MAG")},
    "classified_as": {("MAG", "TaxonConcept")},
    "annotated_as": {
        ("GeneLocus", "FunctionConcept"),
        ("GeneLocus", "ARGConcept"),
        ("ARGLocus", "ARGConcept"),
        ("CAZymeLocus", "FunctionConcept"),
        ("MGERegion", "MGEType"),
    },
    "overlaps": {("ARGLocus", "MGERegion"), ("GeneLocus", "MGERegion")},
    "same_contig": {("ARGLocus", "MGERegion")},
    "same_mag": {("ARGLocus", "MGERegion")},
    "co_abundant_with": {("ARGLocus", "MAG"), ("MGERegion", "MAG")},
    "predicted_host": {
        ("MGERegion", "MAG"),
        ("MGERegion", "TaxonConcept"),
        ("HostCandidate", "MAG"),
        ("HostCandidate", "TaxonConcept"),
    },
}
_LOCUS_TYPES = {"GeneLocus", "ARGLocus", "CAZymeLocus", "MGERegion"}


class EntityStore:
    """Canonical (type, ID) keys; local IDs must first be explicitly namespaced.

    Natural IDs can be retained in external_id. No string parsing invents scope.
    Every locus uses zero-based half-open contig coordinates.
    """

    def __init__(self, frame=None):
        self._table = table(frame, ["entity_type", "entity_id"], "entities")
        if set(self._table.entity_type) - ENTITY_TYPES:
            raise ValidationError("unknown entity type")
        if self._table.duplicated(["entity_type", "entity_id"]).any():
            raise ValidationError(
                "duplicate canonical entity IDs; namespace local identifiers explicitly"
            )

    @property
    def table(self):
        return detached_frame(self._table)

    @property
    def keys(self):
        return set(zip(self._table.entity_type, self._table.entity_id))

    def __len__(self):
        return len(self._table)

    def ids(self, entity_type):
        return self._table.loc[self._table.entity_type.eq(entity_type), "entity_id"].tolist()


class EvidenceStore:
    """Unmodified evidence labels/scores; unperformed assays remain missing."""

    def __init__(self, frame=None):
        self._table = table(frame, ["evidence_id", "evidence_type"], "evidence")
        if self._table.evidence_id.duplicated().any():
            raise ValidationError("duplicate evidence IDs")
        if set(self._table.evidence_type) - EVIDENCE_TYPES:
            raise ValidationError("unknown evidence type")
        if "assay_status" in self._table:
            if set(self._table.assay_status.dropna()) - {"performed", "not_performed", "unknown"}:
                raise ValidationError("invalid assay status")
            if "outcome" in self._table:
                invalid = self._table.assay_status.eq("not_performed") & self._table.outcome.notna()
                if invalid.any():
                    raise ValidationError("unperformed assay has no positive/negative outcome")
        if "original_score" in self._table:
            numeric = pd.to_numeric(self._table.original_score, errors="coerce")
            present = self._table.original_score.notna()
            if numeric[present].isna().any() or not numeric[present].map(math.isfinite).all():
                raise ValidationError("original_score must be finite when present")
            if present.any() and (
                "score_type" not in self._table
                or self._table.loc[present, "score_type"].isna().any()
            ):
                raise ValidationError("original score requires its original score_type")

    @property
    def table(self):
        return detached_frame(self._table)

    def __len__(self):
        return len(self._table)


class RelationStore:
    """Typed endpoints and evidence foreign keys; never a generic probability."""

    COLUMNS = (
        "relation_id",
        "source_type",
        "source_id",
        "relation_type",
        "target_type",
        "target_id",
        "scope",
        "evidence_id",
        "relation_status",
        "provenance_id",
    )

    def __init__(self, frame=None):
        self._table = table(frame, self.COLUMNS, "relations")
        if self._table.relation_id.duplicated().any():
            raise ValidationError("duplicate relation IDs")
        if set(self._table.relation_status) - RELATION_STATUS:
            raise ValidationError("unknown relation status")
        for item in self._table.to_dict("records"):
            pair = (item["source_type"], item["target_type"])
            if pair not in _RELATIONS.get(item["relation_type"], set()):
                raise ValidationError(f"unsupported typed relation {item['relation_type']}: {pair}")
            if item["relation_type"] == "predicted_host" and item["relation_status"] not in {
                "imported_prediction",
                "conflicting",
                "unknown",
            }:
                raise ValidationError("predicted host cannot be promoted to observed")

    @property
    def table(self):
        return detached_frame(self._table)

    def __len__(self):
        return len(self._table)


class RelationalState:
    """Composition attached to MuThetaData; draft conformance, not a new format."""

    def __init__(
        self,
        *,
        entities=None,
        relations=None,
        evidence=None,
        provenance_graph=None,
        schema_version=THETASPEC_VERSION,
        loss_report=None,
        conflicts=None,
    ):
        from .migration import KNOWN_PREDECESSORS, migrate_relational_payload

        if schema_version in KNOWN_PREDECESSORS:
            payload = migrate_relational_payload(
                {
                    "schema_version": schema_version,
                    "provenance_graph": provenance_graph.to_dict()
                    if provenance_graph is not None
                    else None,
                }
            )
            schema_version = payload["schema_version"]
            provenance_graph = ProvenanceGraph.from_dict(payload["provenance_graph"])
        if schema_version != THETASPEC_VERSION:
            raise ValidationError(
                f"unsupported relational schema {schema_version!r}; explicit migration required"
            )
        self.schema_version = schema_version
        self.entities = EntityStore(
            entities.table if isinstance(entities, EntityStore) else entities
        )
        self.relations = RelationStore(
            relations.table if isinstance(relations, RelationStore) else relations
        )
        self.evidence = EvidenceStore(
            evidence.table if isinstance(evidence, EvidenceStore) else evidence
        )
        self.provenance_graph = (
            provenance_graph.copy() if provenance_graph is not None else ProvenanceGraph()
        )
        self.loss_report = LossReport.from_dict(
            loss_report.to_dict() if isinstance(loss_report, LossReport) else loss_report
        )
        self.conflicts = detached_frame(conflicts) if conflicts is not None else pd.DataFrame()
        self.validate(strict=False)

    def validate(self, *, strict=True):
        """Always enforce integrity; strict additionally requires annotation context.

        Import may retain unknown database versions as explicit losses. Such
        imports do not pass strict conformance merely because loading succeeds.
        """
        report = LossReport.from_dict(self.loss_report.to_dict())
        entities, relations, evidence = (
            self.entities.table,
            self.relations.table,
            self.evidence.table,
        )
        keys, ids = self.entities.keys, set(evidence.evidence_id)
        graph_nodes = set(self.provenance_graph.nodes)
        self.provenance_graph.validate()
        ev = evidence.set_index("evidence_id")
        for row in relations.to_dict("records"):
            if (row["source_type"], row["source_id"]) not in keys or (
                row["target_type"],
                row["target_id"],
            ) not in keys:
                raise ValidationError(f"dangling relation endpoint: {row['relation_id']}")
            if row["evidence_id"] not in ids or row["provenance_id"] not in graph_nodes:
                raise ValidationError(
                    f"dangling evidence/provenance reference: {row['relation_id']}"
                )
            origin = ev.loc[row["evidence_id"]]
            compatible = {
                "overlaps": {"coordinate_overlap"},
                "same_contig": {"same_contig", "coordinate_overlap"},
                "same_mag": {"same_mag", "binning"},
                "co_abundant_with": {"co_abundance"},
            }
            if (
                row["relation_type"] in compatible
                and origin.evidence_type not in compatible[row["relation_type"]]
            ):
                raise ValidationError("relation type contradicts evidence type")
            assay_status = origin.get("assay_status")
            if (
                pd.notna(assay_status)
                and assay_status == "not_performed"
                and row["relation_status"] not in {"unknown", "conflicting"}
            ):
                raise ValidationError("unperformed assay cannot support a positive relation")
            if (
                origin.evidence_type == "external_host_prediction"
                and row["relation_status"] == "observed"
            ):
                raise ValidationError("imported host prediction cannot become observed")
            if (
                row["relation_type"] == "predicted_host"
                and origin.evidence_type != "external_host_prediction"
            ):
                raise ValidationError("host prediction requires external_host_prediction evidence")
            if row["relation_type"] in {"annotated_as", "classified_as", "predicted_host"}:
                for field in ["source_tool", "tool_version", "database", "database_version"]:
                    value = origin.get(field)
                    if pd.isna(value) or str(value).strip().lower() in {"", "unknown", "none"}:
                        report.add(
                            field, "annotation context is unknown", relation_id=row["relation_id"]
                        )
                for field in ["parameter_hash", "input_hash", "output_hash"]:
                    if not re.fullmatch(r"[a-f0-9]{64}", str(origin.get(field))):
                        report.add(
                            field,
                            "annotation context needs an explicit SHA256 fingerprint",
                            relation_id=row["relation_id"],
                        )
            for field, entity_type in [("sample_id", "Sample"), ("assembly_id", "Assembly")]:
                value = row.get(field)
                if pd.notna(value) and (entity_type, str(value)) not in keys:
                    raise ValidationError(f"dangling relation {field}")
        records = {(r["entity_type"], r["entity_id"]): r for r in entities.to_dict("records")}
        for row in relations.to_dict("records"):
            source = records[(row["source_type"], row["source_id"])]
            target = records[(row["target_type"], row["target_id"])]
            origin = ev.loc[row["evidence_id"]]
            if (
                row["relation_type"] in {"annotated_as", "classified_as"}
                and pd.notna(target.get("database"))
                and target.get("database") == origin.get("database")
            ):
                version = target.get("database_version")
                if (
                    pd.notna(version)
                    and pd.notna(origin.get("database_version"))
                    and version != origin.get("database_version")
                ):
                    report.add(
                        "database_version",
                        "concept and evidence reference conflicting versions",
                        relation_id=row["relation_id"],
                        concept_version=version,
                        evidence_version=origin.get("database_version"),
                    )
            if row["relation_type"] == "located_on" and source.get("contig_id") != row["target_id"]:
                raise ValidationError("located_on contradicts the locus contig")
            if row["relation_type"] in {"overlaps", "same_contig"}:
                if source.get("contig_id") != target.get("contig_id"):
                    raise ValidationError(
                        "same-contig/overlap evidence must refer to the same contig"
                    )
                if row["relation_type"] == "overlaps" and min(
                    source.get("end", 0), target.get("end", 0)
                ) <= max(source.get("start", 0), target.get("start", 0)):
                    raise ValidationError("overlaps relation has no coordinate overlap")
            if row["relation_type"] == "same_mag":
                bins = relations[relations.relation_type.eq("binned_into")]
                left = set(bins.loc[bins.source_id.eq(source.get("contig_id")), "target_id"])
                right = set(bins.loc[bins.source_id.eq(target.get("contig_id")), "target_id"])
                if not left.intersection(right):
                    raise ValidationError("same_mag requires a shared explicit bin membership")
            a, b = source.get("assembly_id"), target.get("assembly_id")
            if (
                row["relation_type"] in {"located_on", "binned_into"}
                and pd.notna(a)
                and pd.notna(b)
                and a != b
            ):
                raise ValidationError("relation crosses incompatible assembly scopes")
        for key, row in records.items():
            kind = row["entity_type"]
            for field, target_kind in [
                ("sample_id", "Sample"),
                ("assembly_id", "Assembly"),
                ("contig_id", "Contig"),
            ]:
                value = row.get(field)
                if pd.notna(value) and (target_kind, str(value)) not in keys:
                    raise ValidationError(f"dangling entity {field}: {key}")
            if kind == "Contig":
                self._integer(row.get("length"), "Contig.length", positive=True)
            if kind in _LOCUS_TYPES:
                start = self._integer(row.get("start"), "start")
                end = self._integer(row.get("end"), "end")
                if row.get("coordinate_system") != "0-based-half-open" or start >= end:
                    raise ValidationError(
                        "locus coordinates require zero-based half-open intervals"
                    )
                contig = records.get(("Contig", row.get("contig_id")))
                if contig is None or end > self._integer(
                    contig.get("length"), "Contig.length", positive=True
                ):
                    raise ValidationError(
                        "locus extends beyond its declared contig or has no contig"
                    )
                if kind != "MGERegion" and row.get("strand") not in {"+", "-", "."}:
                    raise ValidationError("locus strand must be +, - or explicitly unknown '.'")
            if kind == "Assembly":
                if row.get("strategy") not in {"per_sample", "coassembly", "archived"}:
                    raise ValidationError(
                        "explicit per_sample/coassembly/archived strategy required"
                    )
                parents = relations.loc[
                    (relations.target_type == "Assembly")
                    & (relations.target_id == key[1])
                    & relations.source_type.eq("Sample"),
                    "source_id",
                ].unique()
                if row["strategy"] == "per_sample" and (
                    len(parents) != 1 or row.get("sample_id") != parents[0]
                ):
                    raise ValidationError(
                        "per-sample assembly must reference exactly its declared sample"
                    )
                if row["strategy"] == "archived" and len(parents) != 0:
                    raise ValidationError(
                        "archived assembly must not have contributing sample relations"
                    )
                if row["strategy"] == "coassembly" and len(parents) < 1:
                    raise ValidationError(
                        "coassembly requires explicit contributing sample relations"
                    )
        if strict and report.blocking_issues:
            raise ValidationError(f"ThetaSpec conformance incomplete: {report.blocking_issues[0]}")
        return report

    @staticmethod
    def _integer(value, label, *, positive=False):
        if isinstance(value, bool):
            raise ValidationError(f"{label} must be an integer")
        try:
            numeric = float(value)
        except (ValueError, TypeError) as exc:
            raise ValidationError(f"{label} must be an integer") from exc
        if not math.isfinite(numeric) or numeric != int(numeric) or numeric < int(positive):
            raise ValidationError(f"invalid {label}")
        return int(numeric)

    def copy(self):
        return RelationalState.from_payload(self.to_payload())

    def to_payload(self):
        return {
            "schema_version": self.schema_version,
            "entities": self.entities.table,
            "relations": self.relations.table,
            "evidence": self.evidence.table,
            "provenance_graph": self.provenance_graph.to_dict(),
            "loss_report": self.validate(strict=False).to_dict(),
            "conflicts": self.conflicts.copy(deep=True),
        }

    @classmethod
    def from_payload(cls, payload):
        if not payload:
            return cls()
        values = copy.deepcopy(payload)
        values["provenance_graph"] = ProvenanceGraph.from_dict(values.get("provenance_graph"))
        return cls(**values)

    def subset(self, selectors):
        """Prune explicit entity selections, owned loci and incident relations.

        Historical graph nodes are retained: discarded outputs do not erase the
        raw inputs used by a shared coassembly or an earlier analysis operation.
        """
        entities, relations = self.entities.table, self.relations.table
        chosen = {}
        for kind, ids in selectors.items():
            if kind not in ENTITY_TYPES or isinstance(ids, str):
                raise ValidationError("selectors map known entity types to explicit ID lists")
            ids = set(ids)
            available = set(entities.loc[entities.entity_type.eq(kind), "entity_id"])
            if ids - available:
                raise ValidationError(f"unknown {kind} subset IDs")
            chosen[kind] = ids
        if "MAG" in chosen:
            contigs = set(
                relations.loc[
                    relations.relation_type.eq("binned_into")
                    & relations.target_id.isin(chosen["MAG"]),
                    "source_id",
                ]
            )
            chosen["Contig"] = contigs & chosen.get("Contig", contigs)
        if "Sample" in chosen:
            assemblies = set(
                relations.loc[
                    relations.source_type.eq("Sample")
                    & relations.source_id.isin(chosen["Sample"])
                    & relations.target_type.eq("Assembly"),
                    "target_id",
                ]
            )
            chosen["Assembly"] = assemblies & chosen.get("Assembly", assemblies)
            # All contributors to a retained coassembly remain contextual
            # entities. They are not reintroduced as measured project samples.
            coassemblies = set(
                entities.loc[
                    entities.entity_type.eq("Assembly")
                    & entities.entity_id.isin(chosen["Assembly"])
                    & entities.get("strategy", pd.Series(index=entities.index, dtype=object)).eq(
                        "coassembly"
                    ),
                    "entity_id",
                ]
            )
            contributors = set(
                relations.loc[
                    relations.source_type.eq("Sample")
                    & relations.target_type.eq("Assembly")
                    & relations.target_id.isin(coassemblies),
                    "source_id",
                ]
            )
            visible_samples = chosen["Sample"].copy()
            chosen["Sample"] |= contributors
            entities = entities.copy()
            sample_rows = entities.entity_type.eq("Sample")
            entities.loc[sample_rows, "subset_context_only"] = ~entities.loc[
                sample_rows, "entity_id"
            ].isin(visible_samples)
        keep = [
            r.entity_type not in chosen or r.entity_id in chosen[r.entity_type]
            for r in entities.itertuples()
        ]
        entities = entities.loc[keep].copy()
        while True:
            keys = set(zip(entities.entity_type, entities.entity_id))
            kept = []
            for row in entities.to_dict("records"):
                valid = True
                for field, kind in [
                    ("sample_id", "Sample"),
                    ("assembly_id", "Assembly"),
                    ("contig_id", "Contig"),
                ]:
                    value = row.get(field)
                    if pd.notna(value) and (kind, str(value)) not in keys:
                        valid = False
                kept.append(valid)
            if all(kept):
                break
            entities = entities.loc[kept].copy()
        keys = set(zip(entities.entity_type, entities.entity_id))
        retained = [
            (
                (r.source_type, r.source_id) in keys
                and (r.target_type, r.target_id) in keys
                and (pd.isna(getattr(r, "sample_id", None)) or ("Sample", r.sample_id) in keys)
                and (
                    pd.isna(getattr(r, "assembly_id", None)) or ("Assembly", r.assembly_id) in keys
                )
            )
            for r in relations.itertuples()
        ]
        relations = relations.loc[retained].reset_index(drop=True)
        evidence = self.evidence.table
        evidence = evidence[evidence.evidence_id.isin(relations.evidence_id)]
        losses = copy.deepcopy(self.loss_report.to_dict())
        active_relations = set(relations.relation_id)
        losses["issues"] = [
            issue
            for issue in losses["issues"]
            if "relation_id" not in issue or issue["relation_id"] in active_relations
        ]
        return RelationalState(
            entities=entities.reset_index(drop=True),
            relations=relations,
            evidence=evidence.reset_index(drop=True),
            provenance_graph=self.provenance_graph,
            loss_report=losses,
            conflicts=self.conflicts,
        )
