"""Namespaced project composition preserves units, evidence and source conflicts."""

from __future__ import annotations

import copy
from collections.abc import Mapping
from urllib.parse import quote

import pandas as pd

from ..core import MuThetaData, ProvenanceGraph, RelationalState, SparseThetaData, ThetaData
from ..core.exceptions import ValidationError
from ..core.project_tables import namespace_project_tables
from ..core.provenance import combine_provenance
from ..core.spec import detached_value
from ..core.thetadata import _SparseMatrixView


def merge_projects(projects: Mapping[str, MuThetaData]) -> MuThetaData:
    """Compose cohorts with explicit per-project namespaces, without pooling X.

    All canonical IDs are prefixed. Natural/source IDs and original artifacts
    remain available. Conflicting database versions and units remain separate;
    this function never asserts that equal strings represent equal concepts.
    Reconciliation and quantitative pooling require an explicit later mapping.
    """
    if not isinstance(projects, Mapping) or not projects:
        raise ValidationError("supply a nonempty mapping of project namespaces")
    frames, nodes, evidence, relations, metadata = [], {}, [], [], []
    edges: list[tuple[str, str]] = []
    assays, artifacts, parent_metadata, conflicts = {}, {}, {}, []
    measurement_context: dict[str, tuple[str, dict[str, object]]] = {}
    losses = []
    project_tables, table_contracts, inherited_conflicts = {}, {}, []
    for label, project in projects.items():
        if not isinstance(label, str) or not label.strip() or not isinstance(project, MuThetaData):
            raise ValidationError(
                "project namespaces must be nonempty strings with MuThetaData values"
            )
        prefix = quote(label, safe="") + "::"

        def rename(value, p=prefix):
            return p + str(value)

        project.validate_semantics(strict=False)
        entity = project.entities.table
        if "source_entity_id" in entity or "source_project" in entity:
            entity["merge_history"] = [
                [
                    *copy.deepcopy(
                        row.get("merge_history", [])
                        if isinstance(row.get("merge_history"), list)
                        else []
                    ),
                    {
                        "source_entity_id": row.get("source_entity_id"),
                        "source_project": row.get("source_project"),
                        "canonical_id": row["entity_id"],
                    },
                ]
                for row in entity.to_dict("records")
            ]
        entity["source_entity_id"] = entity.entity_id
        entity["source_project"] = label
        entity["entity_id"] = entity.entity_id.map(rename)
        for column in ["sample_id", "assembly_id", "contig_id"]:
            if column in entity:
                entity[column] = entity[column].map(lambda x: rename(x) if pd.notna(x) else x)
        frames.append(entity)
        rel = project.relations.table
        rel["source_project"] = label
        for column in [
            "relation_id",
            "source_id",
            "target_id",
            "evidence_id",
            "provenance_id",
            "sample_id",
            "assembly_id",
        ]:
            if column in rel:
                rel[column] = rel[column].map(lambda x: rename(x) if pd.notna(x) else x)
        relations.append(rel)
        ev = project.evidence.table
        if "project_source_table" in ev:
            ev["project_source_table"] = ev.project_source_table.map(
                lambda x: rename(x) if pd.notna(x) else x
            )
        ev["source_project"] = label
        for column in ["evidence_id", "provenance_id"]:
            if column in ev:
                ev[column] = ev[column].map(lambda x: rename(x) if pd.notna(x) else x)
        evidence.append(ev)
        nodes.update({rename(key): value for key, value in project.provenance_graph.nodes.items()})
        edges.extend((rename(a), rename(b)) for a, b in project.provenance_graph.edges)
        meta = project.sample_metadata.copy()
        meta.index = meta.index.map(rename)
        metadata.append(meta)
        parent_metadata[label] = detached_value(project.uns)
        for issue in copy.deepcopy(project.loss_report.issues):
            if "relation_id" in issue:
                issue["relation_id"] = rename(issue["relation_id"])
            issue["merge_project"] = label
            losses.append(issue)
        prior_conflicts = project.relational.conflicts.copy(deep=True)
        if not prior_conflicts.empty:
            prior_conflicts["merge_project"] = label
            inherited_conflicts.append(prior_conflicts)
        tables, contracts = namespace_project_tables(project, rename)
        project_tables.update(tables)
        table_contracts.update(contracts)
        for name, assay in project.assays.items():
            if assay.entity_type is None:
                raise ValidationError(
                    "declare observation entity and measurement before relational project merge"
                )
            previous = measurement_context.get(name)
            context = assay.uns["thetaspec_measurement"]
            if previous is not None and previous[1] != context:
                conflicts.append(
                    {
                        "kind": "measurement",
                        "assay": name,
                        "left_project": previous[0],
                        "right_project": label,
                        "left_value": previous[1],
                        "right_value": context,
                    }
                )
            measurement_context[name] = (label, copy.deepcopy(context))
            obs, var = assay.obs.copy(), assay.var.copy()
            obs.index = obs.index.map(rename)
            if "entity_type" in var:
                var.index = pd.Index(
                    [
                        rename(key) if pd.notna(kind) else key
                        for key, kind in var.entity_type.items()
                    ],
                    name=var.index.name,
                )

            def values(item):
                return item.to_scipy() if hasattr(item, "to_scipy") else item.to_numpy()

            def aligned(item, index, columns):
                array = values(item)
                return (
                    _SparseMatrixView(array, index=index, columns=columns)
                    if hasattr(array, "tocsr")
                    else pd.DataFrame(array, index=index, columns=columns)
                )

            cls = SparseThetaData if isinstance(assay, SparseThetaData) else ThetaData
            matrix = assay.to_scipy() if isinstance(assay, SparseThetaData) else assay.X.to_numpy()
            labels = (
                {"obs_names": obs.index, "var_names": var.index}
                if isinstance(assay, SparseThetaData)
                else {}
            )
            if not isinstance(assay, SparseThetaData):
                matrix = pd.DataFrame(matrix, index=obs.index, columns=var.index)
            assays[prefix + name] = cls(
                matrix,
                obs=obs,
                var=var,
                **labels,
                layers={k: aligned(v, obs.index, var.index) for k, v in assay.layers.items()},
                obsm={k: aligned(v, obs.index, v.columns) for k, v in assay.obsm.items()},
                varm={k: aligned(v, var.index, v.columns) for k, v in assay.varm.items()},
                obsp={k: aligned(v, obs.index, obs.index) for k, v in assay.obsp.items()},
                uns=detached_value(assay.uns),
                assay_type=assay.assay_type,
                name=assay.name,
                provenance=assay.provenance,
            )
        for key, artifact in project.artifacts.items():
            artifact = copy.deepcopy(artifact)
            artifact.name = prefix + key
            if artifact.sample is not None:
                artifact.sample = rename(artifact.sample)
            artifacts[artifact.name] = artifact
    entity = pd.concat(frames, ignore_index=True)
    concept_key = (
        entity["external_id"].where(entity["external_id"].notna(), entity.source_entity_id)
        if "external_id" in entity
        else entity.source_entity_id
    )
    for _, group in entity.groupby([entity.entity_type, concept_key], sort=False):
        for column in ["database", "database_version", "ontology"]:
            if column in group and group[column].nunique(dropna=True) > 1:
                conflicts.append(
                    {
                        "kind": "concept_context",
                        "entity_type": group.entity_type.iloc[0],
                        "source_entity_id": group.source_entity_id.iloc[0],
                        "field": column,
                        "versions": group[["source_project", column]].to_dict("records"),
                    }
                )
    state = RelationalState(
        entities=entity,
        relations=pd.concat(relations, ignore_index=True),
        evidence=pd.concat(evidence, ignore_index=True),
        provenance_graph=ProvenanceGraph(nodes, edges),
        conflicts=pd.concat([*inherited_conflicts, pd.DataFrame(conflicts)], ignore_index=True)
        if inherited_conflicts
        else pd.DataFrame(conflicts),
        loss_report={"issues": losses},
    )
    result = MuThetaData(
        assays,
        sample_metadata=pd.concat(metadata),
        artifacts=artifacts,
        relational=state,
        uns={
            "merge_source_metadata": parent_metadata,
            "tables": project_tables,
            "table_contracts": table_contracts,
        },
        provenance=combine_provenance(*(p.provenance for p in projects.values())),
    )
    result.provenance.record(
        "integrate.merge_projects",
        namespaces=list(projects),
        policy="preserve_namespaced_alternatives",
        n_conflicts=len(conflicts),
    )
    result.validate_semantics(strict=False)
    return result
