"""Explicit semantic declarations for legacy projects; never infer biology."""

from __future__ import annotations

from ..core import EntityStore
from ..core.exceptions import ValidationError
from ..core.spec import THETASPEC_VERSION, set_measurement


def migrate_project_schema(project, *, measurement_declarations=None):
    """Return a detached current-draft project with caller-declared legacy units.

    Loading known draft.1 saves already performs the registered lossless tag
    migration. Legacy assays without semantics remain undeclared unless named
    here. No database concept mapping, coordinate guessing or unit conversion
    occurs. Unknown/future schemas are rejected by the ordinary loaders.
    """
    import pandas as pd

    declarations = dict(measurement_declarations or {})
    if set(declarations) - set(project.assays):
        raise ValidationError("measurement declaration names an absent assay")
    result = project.copy()
    entities = result.entities.table
    changes = []
    for name, declaration in declarations.items():
        assay = result.assays[name]
        previous = assay.uns.get("thetaspec_measurement")
        set_measurement(assay, **declaration)
        if previous != assay.uns.get("thetaspec_measurement"):
            changes.append(name)
        for value in assay.obs_names:
            if (assay.entity_type, str(value)) not in set(
                zip(entities.entity_type, entities.entity_id)
            ):
                entities = pd.concat(
                    [
                        entities,
                        pd.DataFrame(
                            [
                                {
                                    "entity_type": assay.entity_type,
                                    "entity_id": str(value),
                                    "declaration_source": "explicit_user_schema_migration",
                                }
                            ]
                        ),
                    ],
                    ignore_index=True,
                )
    result.relational.entities = EntityStore(entities)
    if changes:
        node = "measurement-declarations"
        counter = 0
        while node in result.provenance_graph.nodes:
            counter += 1
            node = f"measurement-declarations-{counter}"
        result.provenance_graph.add(
            node,
            "schema_migration",
            target_schema=THETASPEC_VERSION,
            assays=changes,
            basis="explicit_caller_declarations",
        )
        result.provenance.record(
            "io.migrate_project_schema", assays=changes, target_schema=THETASPEC_VERSION
        )
    result.validate_semantics(strict=False)
    return result
