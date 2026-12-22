"""Explicit relation queries; no probabilistic host prediction is performed."""

from __future__ import annotations

from ..core.exceptions import ValidationError


def query_relations(project, *, relation_type=None, evidence_type=None, relation_status=None):
    """Return typed edges with original evidence; never collapse evidence classes."""
    project.relational.validate(strict=False)
    frame = project.relations.table.merge(
        project.evidence.table,
        on="evidence_id",
        how="left",
        validate="many_to_one",
        suffixes=("", "_evidence"),
    )
    for column, value in [
        ("relation_type", relation_type),
        ("evidence_type", evidence_type),
        ("relation_status", relation_status),
    ]:
        if value is not None:
            allowed = [value] if isinstance(value, str) else list(value)
            frame = frame[frame[column].isin(allowed)]
    return frame.reset_index(drop=True)


def trace_entity(project, entity_type, entity_id, *, max_hops=6):
    """Return the bounded typed-graph component reachable from one entity.

    This is connected-component navigation, not a MAG-specific biological path
    and not a claim that every reached node is an ancestor or a host. Use
    :func:`mag_feature_context` when the question is specifically about
    MAG–contig–locus–concept paths. ``max_hops`` explicitly bounds exploration.
    """
    if (entity_type, entity_id) not in project.entities.keys:
        raise ValidationError("unknown entity")
    if isinstance(max_hops, bool) or not isinstance(max_hops, int) or max_hops < 1:
        raise ValidationError("max_hops must be a positive integer")
    frame = query_relations(project)
    found, retained = {(entity_type, entity_id)}, set()
    for _ in range(max_hops):
        frontier = set()
        for row in frame.itertuples():
            a, b = (row.source_type, row.source_id), (row.target_type, row.target_id)
            if a in found or b in found:
                retained.add(row.relation_id)
                frontier.update([a, b])
        frontier -= found
        if not frontier:
            break
        found.update(frontier)
    selected = frame[frame.relation_id.isin(retained)].copy()
    lineage = {}
    for node in selected.provenance_id.unique():
        lineage.update(project.provenance_graph.ancestors(node))
    return {
        "entities": project.entities.table.loc[
            [(r.entity_type, r.entity_id) in found for r in project.entities.table.itertuples()]
        ].reset_index(drop=True),
        "relations": selected.reset_index(drop=True),
        "lineage": lineage,
    }


def mag_feature_context(project, *, feature_type="ARGConcept"):
    """Long MAG–contig–locus–concept paths without a dense MAG×gene tensor.

    Uses explicit located_on, binned_into and annotated_as edges. Membership
    means same-MAG context, not a confirmed host or a demonstrated transfer.
    Evidence IDs for every path component remain visible to the caller.
    """
    frame = query_relations(project)
    calls = frame[frame.relation_type.eq("annotated_as") & frame.target_type.eq(feature_type)]
    loci = frame[frame.relation_type.eq("located_on")]
    bins = frame[frame.relation_type.eq("binned_into")]
    paths = calls[
        ["source_type", "source_id", "target_id", "evidence_id", "relation_status"]
    ].rename(
        columns={
            "target_id": "feature_id",
            "evidence_id": "annotation_evidence_id",
            "relation_status": "annotation_status",
        }
    )
    locations = loci[["source_type", "source_id", "target_id", "evidence_id"]].rename(
        columns={"target_id": "contig_id", "evidence_id": "location_evidence_id"}
    )
    membership = bins[["source_id", "target_id", "evidence_id", "relation_status"]].rename(
        columns={
            "source_id": "contig_id",
            "target_id": "mag_id",
            "evidence_id": "binning_evidence_id",
            "relation_status": "membership_status",
        }
    )
    result = paths.merge(locations, on=["source_type", "source_id"], validate="many_to_many").merge(
        membership, on="contig_id", validate="many_to_many"
    )
    result["interpretation"] = "inferred_MAG_membership_not_confirmed_host"
    return result.reset_index(drop=True)
