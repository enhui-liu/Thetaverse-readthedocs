"""Explicit OR-within-step, AND-across-step functional coverage tables."""

import hashlib

import pandas as pd

from ..core.exceptions import ValidationError
from ..core.spec import detached_frame, identifier, table


def module_step_coverage(annotations, definitions, *, screened_entities, database_version):
    """Summarize KO step coverage in a caller-supplied, versioned module definition.

    annotations requires entity_id/ko. definitions requires module_id/step_id/ko.
    Each step is an OR of its listed KOs; all steps are required. This is not a
    parser for KEGG expressions, enzyme-complex subunits, optional steps or
    pathway abundance/activity. Supply only definitions valid for this grammar.
    Absence is evaluated only for explicitly screened entities.
    """
    identifier(database_version, "database_version")
    calls = table(annotations, ["entity_id", "ko"], "KO calls")
    definition = table(definitions, ["module_id", "step_id", "ko"], "module steps")
    if (
        definition.empty
        or not definition.ko.str.fullmatch(r"K\d{5}").all()
        or not calls.ko.str.fullmatch(r"K\d{5}").all()
    ):
        raise ValidationError(
            "module coverage requires explicit K00000 accessions and nonempty definitions"
        )
    entities = [identifier(x, "screened entity") for x in screened_entities]
    if not entities or len(set(entities)) != len(entities) or set(calls.entity_id) - set(entities):
        raise ValidationError("provide unique screened entities containing every annotation entity")
    present = {key: set(part.ko) for key, part in calls.groupby("entity_id")}
    rows = []
    for module, part in definition.drop_duplicates().groupby("module_id", sort=True):
        steps = {step: set(group.ko) for step, group in part.groupby("step_id", sort=True)}
        for entity in entities:
            hits = present.get(entity, set())
            observed = [step for step, alternatives in steps.items() if hits & alternatives]
            rows.append(
                {
                    "entity_id": entity,
                    "module_id": module,
                    "observed_steps": len(observed),
                    "total_steps": len(steps),
                    "step_coverage": len(observed) / len(steps),
                    "observed_step_ids": tuple(observed),
                    "missing_step_ids": tuple(step for step in steps if step not in observed),
                    "database_version": database_version,
                }
            )
    result = pd.DataFrame(rows)
    result.attrs = {
        "native_annotations": detached_frame(annotations),
        "definitions": detached_frame(definitions),
        "definition_sha256": hashlib.sha256(
            pd.util.hash_pandas_object(definition, index=False).values.tobytes()
        ).hexdigest(),
        "grammar": "OR within step; AND across steps",
        "interpretation": "annotation coverage only; not enzyme activity",
    }
    return result
