"""Build an explicit gene/contig/MAG project without predicting biological links."""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pandas as pd

from ..core import MuThetaData, ProvenanceGraph, RelationalState
from ..core.exceptions import ValidationError
from ..core.relations import RelationStore
from ..core.spec import LossReport, detached_frame, identifier


def canonical_id(namespace, entity_type, external_id, *, scope="project"):
    """Encode explicit components injectively; do not infer scope from ID spelling."""
    return "::".join(
        quote(identifier(value, label), safe="")
        for label, value in [
            ("namespace", namespace),
            ("entity_type", entity_type),
            ("scope", scope),
            ("external_id", external_id),
        ]
    )


def normalize_gene_coordinates(frame):
    """Convert explicitly labelled 1-based inclusive or 0-based half-open rows.

    Native input is retained separately by build_project. Unknown coordinate
    systems, fractional positions and empty/reversed intervals are rejected.
    """
    out = detached_frame(frame)
    required = {"start", "end", "strand", "coordinate_system"}
    if missing := required - set(out):
        raise ValidationError(f"gene table lacks {sorted(missing)}")
    import numpy as np

    for column in ("start", "end"):
        values = pd.to_numeric(out[column], errors="coerce")
        array = values.to_numpy(dtype=float, na_value=np.nan)
        if not np.isfinite(array).all() or (array != np.floor(array)).any():
            raise ValidationError("coordinates must be finite integers")
        out[column] = values.astype("int64")
    systems = out.coordinate_system
    if not systems.isin(["0-based-half-open", "1-based-inclusive"]).all():
        raise ValidationError("explicit supported coordinate_system is required")
    native = systems.eq("1-based-inclusive")
    if (out.loc[native, "start"] < 1).any():
        raise ValidationError("one-based coordinates must start at one or later")
    out.loc[native, "start"] -= 1
    if (out.start < 0).any() or out.start.ge(out.end).any():
        raise ValidationError("invalid half-open interval")
    if not out.strand.isin(["+", "-", "."]).all():
        raise ValidationError("strand must be +, - or explicitly unknown '.'")
    out["coordinate_system"] = "0-based-half-open"
    return out


def _table(frame, columns, label):
    if frame is None:
        return pd.DataFrame(columns=columns)
    if not isinstance(frame, pd.DataFrame) or frame.columns.has_duplicates:
        raise ValidationError(f"{label} must be a DataFrame with unique columns")
    if missing := set(columns) - set(frame):
        raise ValidationError(f"{label} lacks {sorted(missing)}")
    return detached_frame(frame)


def _digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def build_project(
    namespace: str,
    *,
    contigs: pd.DataFrame,
    genes: pd.DataFrame,
    mags: pd.DataFrame | None = None,
    membership: pd.DataFrame | None = None,
    samples: pd.DataFrame | None = None,
    assemblies: pd.DataFrame | None = None,
    assembly_samples: pd.DataFrame | None = None,
    annotations: Mapping[str, pd.DataFrame] | None = None,
    annotation_contexts: Mapping[str, Mapping] | None = None,
    table_sources: Mapping[str, str | Path] | None = None,
    provenance_graph: ProvenanceGraph | None = None,
    provenance_parents=(),
    name: str | None = None,
) -> MuThetaData:
    """Construct typed stores from explicit normalized input tables.

    Required columns are contig_id/length, gene_id/contig_id/start/end/strand/
    coordinate_system, genome_id for MAGs, and contig_id/genome_id for membership.
    Optional assembly_id scopes repeated local IDs; ambiguous references fail.
    Assemblies require assembly_id/strategy. Per-sample and coassembly strategies
    require explicit sample linkage; an archived assembly may have no sample link.
    No assembly, sample, binning or host relationship is inferred from names.

    Annotation tables require feature_id and a gene identifier (gene_id,
    protein_id or entity_id). Context declares feature_type (FunctionConcept or
    ARGConcept), database/version, tool/version and original score semantics.
    Tool parameter/input/output hashes are never manufactured from a different
    normalized table. Missing context is a LossReport, not complete conformance.
    Every raw table and its attrs remain archived, including unknown columns.
    """
    identifier(namespace, "namespace")
    raw = {
        "samples": _table(samples, ["sample_id"], "samples"),
        "assemblies": _table(assemblies, ["assembly_id", "strategy"], "assemblies"),
        "assembly_samples": _table(
            assembly_samples, ["sample_id", "assembly_id"], "assembly_samples"
        ),
        "contigs": _table(contigs, ["contig_id", "length"], "contigs"),
        "genes": _table(
            genes, ["gene_id", "contig_id", "start", "end", "strand", "coordinate_system"], "genes"
        ),
        "mags": _table(mags, ["genome_id"], "mags"),
        "membership": _table(membership, ["contig_id", "genome_id"], "membership"),
    }
    annotations = dict(annotations or {})
    contexts = dict(annotation_contexts or {})
    if set(contexts) - set(annotations):
        raise ValidationError("annotation context has no corresponding table")
    if set(table_sources or {}) - set(raw):
        raise ValidationError("unknown table_sources key")
    loss = LossReport()
    entities: list[dict[str, Any]] = []
    relations: list[dict[str, Any]] = []
    evidence: list[dict[str, Any]] = []
    graph_nodes: dict[str, dict[str, Any]] = {}
    graph_edges: list[tuple[str, str]] = []
    if provenance_graph is not None:
        provenance_graph.validate()
        graph_nodes, graph_edges = provenance_graph.nodes, provenance_graph.edges
    if isinstance(provenance_parents, str) or set(provenance_parents) - set(graph_nodes):
        raise ValidationError("provenance_parents must name explicit existing lineage nodes")
    lookup: dict[tuple[str, str, str], str] = {}
    external_lookup: dict[tuple[str, str], dict[str, str]] = {}
    id_maps: dict[str, list[dict[str, str]]] = {}
    tables: dict[str, pd.DataFrame] = {}
    contracts: dict[str, dict[str, Any]] = {}
    provenance_parents = (
        [provenance_parents] if isinstance(provenance_parents, str) else list(provenance_parents)
    )

    def node(label, kind, **metadata):
        key = canonical_id(namespace, "provenance", label)
        if key in graph_nodes:
            raise ValidationError("duplicate provenance label")
        graph_nodes[key] = {"kind": kind, **metadata}
        return key

    def archive(label, frame, source=None):
        key = "raw::" + label
        tables[key] = detached_frame(frame)
        tables[key].attrs = copy.deepcopy(frame.attrs)
        contracts[key] = {
            "role": "archival",
            "description": "unmodified import input, not the current entity view",
        }
        digest = _digest(source) if source is not None else None
        return node(
            "input::" + label,
            "import_input",
            table=key,
            **(
                {"sha256": digest, "path": str(Path(source).resolve())}
                if source is not None
                else {"source_identity": "in_memory_table", "raw_tool_file_unknown": True}
            ),
        )

    input_nodes = {
        label: archive(label, frame, (table_sources or {}).get(label))
        for label, frame in raw.items()
    }
    import_node = node(
        "build_project",
        "operation",
        operation="integrate.build_project",
        namespace=namespace,
        claims="explicit_import_not_new_biological_inference",
    )
    graph_edges.extend((parent, import_node) for parent in input_nodes.values())
    graph_edges.extend((parent, import_node) for parent in provenance_parents)

    def scope(row):
        value = row.get("assembly_id")
        return identifier(value, "assembly_id") if pd.notna(value) else "project"

    def add_entity(kind, natural, row, *, row_scope="project", **fields):
        natural = identifier(natural, kind + " external ID")
        key = (kind, row_scope, natural)
        if key in lookup:
            raise ValidationError(f"duplicate scoped {kind} ID {natural!r}")
        canonical = canonical_id(namespace, kind, natural, scope=row_scope)
        lookup[key] = canonical
        external_lookup.setdefault((kind, natural), {})[row_scope] = canonical
        entities.append(
            {
                "entity_type": kind,
                "entity_id": canonical,
                "external_id": natural,
                "source_scope": row_scope,
                "source_fields": copy.deepcopy(row),
                **fields,
            }
        )
        id_maps.setdefault(kind, []).append(
            {"external_id": natural, "source_scope": row_scope, "canonical_id": canonical}
        )
        return canonical

    def resolve(kind, natural, row_scope=None):
        natural = identifier(natural, kind + " reference")
        possibilities = external_lookup.get((kind, natural), {})
        hits = (
            list(possibilities.values())
            if row_scope is None
            else ([possibilities[row_scope]] if row_scope in possibilities else [])
        )
        if len(hits) != 1:
            raise ValidationError(
                f"{kind} reference {natural!r} is missing or ambiguous; declare assembly_id"
            )
        return hits[0]

    def row_scope(row):
        return scope(row) if pd.notna(row.get("assembly_id")) else None

    def edge(
        source_type,
        source,
        relation,
        target_type,
        target,
        *,
        eid,
        status="mapped",
        provenance=import_node,
        **extra,
    ):
        key = canonical_id(namespace, "relation", str(len(relations)))
        relations.append(
            dict(
                zip(
                    RelationStore.COLUMNS,
                    [
                        key,
                        source_type,
                        source,
                        relation,
                        target_type,
                        target,
                        namespace,
                        eid,
                        status,
                        provenance,
                    ],
                )
            )
            | extra
        )
        return key

    structural_ids = {}

    def structural(label):
        if label not in structural_ids:
            eid = canonical_id(namespace, "evidence", "input_table::" + label)
            structural_ids[label] = eid
            source = raw[label].attrs.get("source", {})
            evidence.append(
                {
                    "evidence_id": eid,
                    "evidence_type": "imported_metadata",
                    "source_tool": source.get("tool"),
                    "tool_version": source.get("tool_version"),
                    "project_source_table": "raw::" + label,
                    "assay_status": "unknown",
                    "interpretation": "explicit table declaration, not independently validated biology",
                }
            )
        return structural_ids[label]

    for row in raw["samples"].to_dict("records"):
        add_entity("Sample", row["sample_id"], row)
    assembly_rows = {}
    for row in raw["assemblies"].to_dict("records"):
        strategy = row["strategy"]
        if strategy not in {"per_sample", "coassembly", "archived"}:
            raise ValidationError("explicit per_sample/coassembly/archived strategy required")
        sample = resolve("Sample", row["sample_id"]) if pd.notna(row.get("sample_id")) else None
        if strategy == "archived" and sample is not None:
            raise ValidationError("archived assembly must not claim a biological sample link")
        if strategy == "coassembly" and sample is not None:
            raise ValidationError("coassembly has contributors, not one owning sample")
        key = add_entity("Assembly", row["assembly_id"], row, strategy=strategy, sample_id=sample)
        assembly_rows[row["assembly_id"]] = row
        if strategy == "per_sample":
            if sample is None:
                raise ValidationError("per_sample assembly needs sample_id")
            edge("Sample", sample, "contains", "Assembly", key, eid=structural("assemblies"))
    for row in raw["assembly_samples"].to_dict("records"):
        aid = resolve("Assembly", row["assembly_id"])
        sid = resolve("Sample", row["sample_id"])
        if assembly_rows[row["assembly_id"]]["strategy"] != "coassembly":
            raise ValidationError("assembly_samples is for explicit coassembly contributors")
        edge("Sample", sid, "contributes_to", "Assembly", aid, eid=structural("assembly_samples"))
    if raw["assembly_samples"].duplicated(["sample_id", "assembly_id"]).any():
        raise ValidationError("duplicate assembly contributor rows")

    def assembly_fields(row):
        return (
            {"assembly_id": resolve("Assembly", row["assembly_id"])}
            if pd.notna(row.get("assembly_id"))
            else {}
        )

    for row in raw["contigs"].to_dict("records"):
        aid = assembly_fields(row)
        cid = add_entity(
            "Contig", row["contig_id"], row, row_scope=scope(row), length=row["length"], **aid
        )
        if aid:
            edge(
                "Assembly", aid["assembly_id"], "contains", "Contig", cid, eid=structural("contigs")
            )
    for row in raw["mags"].to_dict("records"):
        add_entity(
            "MAG",
            row["genome_id"],
            row,
            row_scope=scope(row),
            **{
                key: row[key] for key in ("completeness", "contamination", "taxonomy") if key in row
            },
            **assembly_fields(row),
        )
    gene_rows = normalize_gene_coordinates(raw["genes"])
    gene_map = []
    for row in gene_rows.to_dict("records"):
        cid = resolve("Contig", row["contig_id"], row_scope(row))
        gid = add_entity(
            "GeneLocus",
            row["gene_id"],
            row,
            row_scope=scope(row),
            contig_id=cid,
            start=row["start"],
            end=row["end"],
            strand=row["strand"],
            coordinate_system="0-based-half-open",
            **assembly_fields(row),
        )
        rid = edge("GeneLocus", gid, "located_on", "Contig", cid, eid=structural("genes"))
        gene_map.append({"gene_id": gid, "contig_id": cid, "relation_id": rid})
    for row in raw["membership"].to_dict("records"):
        cid = resolve("Contig", row["contig_id"], row_scope(row))
        mid = resolve("MAG", row["genome_id"], row_scope(row))
        edge(
            "Contig",
            cid,
            "binned_into",
            "MAG",
            mid,
            eid=structural("membership"),
            status="inferred_membership",
        )
    membership_keys = [
        key for key in ("assembly_id", "contig_id", "genome_id") if key in raw["membership"]
    ]
    if raw["membership"].duplicated(membership_keys).any():
        raise ValidationError("duplicate explicit membership rows")
    gene_contigs = {row["gene_id"]: row["contig_id"] for row in gene_map}
    contig_mags: dict[str, set[str]] = {}
    for row in relations:
        if row["relation_type"] == "binned_into":
            contig_mags.setdefault(row["source_id"], set()).add(row["target_id"])

    concept_keys, run_rows = {}, []
    for label, frame in annotations.items():
        identifier(label, "annotation label")
        frame = _table(frame, ["feature_id"], label)
        context = copy.deepcopy(dict(contexts.get(label, {})))
        source = frame.attrs.get("source", {})
        context.setdefault("source_tool", source.get("tool"))
        context.setdefault("tool_version", source.get("tool_version"))
        context.setdefault("database_version", source.get("database_version"))
        context.setdefault("output_hash", source.get("sha256"))
        kind = context.get("feature_type", "FunctionConcept")
        if kind not in {"FunctionConcept", "ARGConcept"}:
            raise ValidationError("feature_type must be FunctionConcept or ARGConcept")
        status = context.get("assay_status", "unknown")
        if status not in {"performed", "not_performed", "unknown"} or (
            status == "not_performed" and not frame.empty
        ):
            raise ValidationError("annotation rows contradict assay_status")
        parent = archive("annotations::" + label, frame, context.get("output_file"))
        graph_edges.append((parent, import_node))
        if context.get("source_provenance_id") is not None:
            source_node = context["source_provenance_id"]
            if source_node not in graph_nodes:
                raise ValidationError("annotation source_provenance_id is absent")
            graph_edges.append((source_node, parent))
        if context.get("output_file") is not None:
            actual = _digest(context["output_file"])
            if context.get("output_hash") is not None and context["output_hash"] != actual:
                raise ValidationError("annotation output hash contradicts supplied file")
            context["output_hash"] = actual
        if (
            context.get("source_provenance_id") is not None
            and context.get("output_hash") is not None
        ):
            source_digest = graph_nodes[context["source_provenance_id"]].get("sha256")
            if source_digest is not None and source_digest != context["output_hash"]:
                raise ValidationError("source lineage hash contradicts annotation output")
        if "parameters" in context:
            actual = hashlib.sha256(
                json.dumps(
                    context["parameters"], sort_keys=True, separators=(",", ":"), allow_nan=False
                ).encode()
            ).hexdigest()
            if context.get("parameter_hash") is not None and context["parameter_hash"] != actual:
                raise ValidationError("parameter hash contradicts supplied parameters")
            context["parameter_hash"] = actual
        for index, path in enumerate(context.get("input_files", [])):
            digest = _digest(path)
            parent_key = node(
                f"annotation::{label}::input::{index}",
                "raw_input",
                path=str(Path(path).resolve()),
                sha256=digest,
            )
            graph_edges.append((parent_key, parent))
        if len(context.get("input_files", [])) == 1:
            actual = _digest(context["input_files"][0])
            if context.get("input_hash") is not None and context["input_hash"] != actual:
                raise ValidationError("input hash contradicts supplied file")
            context["input_hash"] = actual
        elif len(context.get("input_files", [])) > 1 and context.get("input_hash") is not None:
            loss.add(
                "input_hash_policy",
                "individual files verified; aggregate hash policy is not verified by this importer",
                annotation=label,
            )
        for field in (
            "source_tool",
            "tool_version",
            "database",
            "database_version",
            "parameter_hash",
            "input_hash",
            "output_hash",
        ):
            if context.get(field) is None:
                loss.add(
                    field, "annotation context was not supplied; not inferred", annotation=label
                )
        if status == "unknown":
            loss.add(
                "assay_status",
                "positive rows do not establish complete assay coverage",
                annotation=label,
            )
        for issue in frame.attrs.get("loss_report", {}).get("issues", []):
            loss.issues.append({**copy.deepcopy(issue), "annotation": label})
        current = []
        for index, row in enumerate(frame.to_dict("records")):
            candidates = [
                row[k] for k in ("gene_id", "protein_id", "entity_id") if pd.notna(row.get(k))
            ]
            if not candidates or len(set(candidates)) != 1:
                raise ValidationError("annotation needs one consistent explicit gene identifier")
            gid = resolve("GeneLocus", candidates[0], row_scope(row))
            if pd.notna(row.get("genome_id")):
                mid = resolve("MAG", row["genome_id"], row_scope(row))
                if mid not in contig_mags.get(gene_contigs[gid], set()):
                    raise ValidationError(
                        "annotation genome_id contradicts explicit gene-contig-MAG membership"
                    )
            accession = identifier(row["feature_id"], "feature_id")
            database, version = context.get("database"), context.get("database_version")
            concept_scope = json.dumps(
                [
                    database,
                    version,
                    context.get("ontology"),
                    label if database is None or version is None else None,
                ],
                ensure_ascii=False,
            )
            concept_key = (kind, concept_scope, accession)
            if concept_key not in concept_keys:
                concept_keys[concept_key] = add_entity(
                    kind,
                    accession,
                    {},
                    row_scope=concept_scope,
                    database=database,
                    database_version=version,
                    ontology=context.get("ontology"),
                )
            concept = concept_keys[concept_key]
            eid = canonical_id(namespace, "evidence", f"{label}::{index}")
            record = {
                "evidence_id": eid,
                "evidence_type": "sequence_annotation",
                "assay_status": status,
                **{
                    k: context.get(k)
                    for k in (
                        "source_tool",
                        "tool_version",
                        "database",
                        "database_version",
                        "parameter_hash",
                        "input_hash",
                        "output_hash",
                    )
                },
                "native_fields": copy.deepcopy(row),
            }
            if context.get("score_column") is not None:
                if context["score_column"] not in row or not context.get("score_type"):
                    raise ValidationError(
                        "original score needs its explicit source column and score_type"
                    )
                record.update(
                    original_score=row[context["score_column"]], score_type=context["score_type"]
                )
            evidence.append(record)
            rid = edge(
                "GeneLocus",
                gid,
                "annotated_as",
                kind,
                concept,
                eid=eid,
                status="imported_prediction",
                provenance=parent,
            )
            current.append(
                {"gene_id": gid, "feature_id": concept, "evidence_id": eid, "relation_id": rid}
            )
        table_name = "annotations::" + label
        tables[table_name] = pd.DataFrame(
            current, columns=["gene_id", "feature_id", "evidence_id", "relation_id"]
        )
        contracts[table_name] = {
            "role": "current",
            "entity_refs": {"gene_id": "GeneLocus", "feature_id": kind},
            "evidence_refs": ["evidence_id"],
            "relation_refs": ["relation_id"],
        }
        run_rows.append(
            {
                "annotation": label,
                "assay_status": status,
                "hit_rows": len(frame) if status != "not_performed" else None,
                "context": context,
                "interpretation": "declared_scope_only_no_inferred_sample_abundance",
            }
        )
    if raw["assemblies"].empty:
        loss.add("Assembly.strategy", "no assembly strategy or biological sample linkage supplied")
    tables["gene_map"] = pd.DataFrame(gene_map, columns=["gene_id", "contig_id", "relation_id"])
    contracts["gene_map"] = {
        "role": "current",
        "entity_refs": {"gene_id": "GeneLocus", "contig_id": "Contig"},
        "relation_refs": ["relation_id"],
    }
    tables["annotation_runs"] = pd.DataFrame(run_rows)
    contracts["annotation_runs"] = {
        "role": "archival",
        "description": "original performed/not-performed/unknown declarations",
    }
    for kind, rows in id_maps.items():
        tables["id_map::" + kind] = pd.DataFrame(rows)
        contracts["id_map::" + kind] = {"role": "current", "entity_refs": {"canonical_id": kind}}
    state = RelationalState(
        entities=pd.DataFrame(
            entities,
            columns=list(
                dict.fromkeys(["entity_type", "entity_id", *[k for row in entities for k in row]])
            ),
        ),
        relations=pd.DataFrame(relations, columns=list(RelationStore.COLUMNS)),
        evidence=pd.DataFrame(evidence),
        provenance_graph=ProvenanceGraph(graph_nodes, graph_edges),
        loss_report=loss,
    )
    project = MuThetaData(
        name=name,
        relational=state,
        uns={"tables": tables, "table_contracts": contracts, "build_namespace": namespace},
    )
    sample_meta = raw["samples"].set_index("sample_id")
    sample_meta.index = [resolve("Sample", value) for value in sample_meta.index]
    project.sample_metadata = sample_meta
    project.provenance.record(
        "integrate.build_project",
        namespace=namespace,
        inputs=list(table_sources or {}),
        n_entities=len(entities),
        n_relations=len(relations),
    )
    project.validate_semantics(strict=False)
    return project
