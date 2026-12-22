"""Optional, inspectable external workflows with content-verified resume.

Tools and reference databases are installed separately. Planning a workflow
does not run programs or create directories. The scientific analysis API
continues to live in the task namespaces.
"""

from ._engine import Step, Workflow, WorkflowResult
from ._recipes import RECIPES, build_workflow

__all__ = ["Step", "Workflow", "WorkflowResult", "RECIPES", "build_workflow"]
