"""Explicit foreign-key contracts for current project tables and archival inputs."""

from __future__ import annotations

import copy

import pandas as pd

from .exceptions import ValidationError
from .spec import detached_frame


def table_contracts(project):
    contracts = project.uns.get("table_contracts", {})
    if not isinstance(contracts, dict):
        raise ValidationError("table_contracts must be a mapping")
    if set(contracts) - set(project._table_registry()):
        raise ValidationError("table contract refers to a missing project table")
    return contracts


def filter_project_tables(project, state):
    """Prune declared current foreign keys; retain archival/opaque tables intact."""
    contracts = table_contracts(project)
    result = {}
    for name, frame in project._table_registry().items():
        contract = contracts.get(name, {})
        if contract.get("role", "archival") not in {"current", "archival"}:
            raise ValidationError(f"unknown project table role for {name}")
        if contract.get("role") != "current":
            result[name] = detached_frame(frame)
            continue
        keep = pd.Series(True, index=frame.index)
        checks = {
            **{
                column: set(state.entities.ids(kind))
                for column, kind in contract.get("entity_refs", {}).items()
            },
            **{
                column: set(state.evidence.table.evidence_id)
                for column in contract.get("evidence_refs", [])
            },
            **{
                column: set(state.relations.table.relation_id)
                for column in contract.get("relation_refs", [])
            },
        }
        for column, allowed in checks.items():
            if column not in frame:
                raise ValidationError(f"{name}: missing contracted column {column}")
            keep &= frame[column].isna() | frame[column].isin(allowed)
        result[name] = detached_frame(frame.loc[keep])
    return result


def validate_project_tables(project):
    selected = filter_project_tables(project, project.relational)
    for name, frame in project._table_registry().items():
        if len(frame) != len(selected[name]):
            raise ValidationError(f"project table {name!r} has dangling contracted references")
    evidence = project.evidence.table
    if "project_source_table" in evidence:
        references = set(evidence.project_source_table.dropna())
        if references - set(project._table_registry()):
            raise ValidationError("evidence refers to an absent project source table")


def namespace_project_tables(project, rename):
    """Rename only declared live foreign keys; raw local IDs are archival evidence."""
    contracts = table_contracts(project)
    frames, descriptions = {}, {}
    for name, frame in project._table_registry().items():
        out = detached_frame(frame)
        contract = copy.deepcopy(contracts.get(name, {"role": "archival"}))
        if contract.get("role") == "current":
            for column in [
                *contract.get("entity_refs", {}),
                *contract.get("evidence_refs", []),
                *contract.get("relation_refs", []),
            ]:
                if column not in out:
                    raise ValidationError(f"{name}: missing contracted column {column}")
                out[column] = out[column].map(
                    lambda value: rename(value) if pd.notna(value) else value
                )
        frames[rename(name)] = out
        descriptions[rename(name)] = contract
    return frames, descriptions
