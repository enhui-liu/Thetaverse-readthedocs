"""Local reference orchestration and compatible execution primitives.

Execution support is distinct from validated scientific reference workflows.
"""

from ..workflows import RECIPES, Step, Workflow, WorkflowResult, build_workflow
from ._manifest import validate_paired_manifest
from ._pipeline import build_reference_workflow, reference_subworkflow
from ._reference import REFERENCE_PROFILES, get_reference_profile, reference_readiness

__all__ = [
    "RECIPES",
    "REFERENCE_PROFILES",
    "Step",
    "Workflow",
    "WorkflowResult",
    "build_workflow",
    "build_reference_workflow",
    "get_reference_profile",
    "reference_readiness",
    "reference_subworkflow",
    "validate_paired_manifest",
]
