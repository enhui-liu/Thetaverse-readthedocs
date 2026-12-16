"""Machine-readable capability evidence and an agent-facing planning interface.

Catalog entries describe implementation, not installation or biological
validation. Use ``external.verification_matrix`` for real-environment evidence.
"""

from __future__ import annotations

import copy
import importlib
import inspect
from collections.abc import Mapping
from typing import Any

from ._catalog import AUDIT_DATE, CAPABILITIES, SOURCES
from ._contracts import (
    capability_contracts,
    check_capability_contract,
    get_capability_contract,
)
from ._framework import MATURITY_LEVELS, framework_inventory

__all__ = [
    "AUDIT_DATE",
    "SOURCES",
    "MATURITY_LEVELS",
    "framework_inventory",
    "capability_matrix",
    "capability_contracts",
    "check_capability_contract",
    "get_capability_contract",
    "agent_catalog",
    "plan_tool",
]


def capability_matrix() -> list[dict[str, Any]]:
    """Return independently mutable rows of the audited capability comparison."""
    return copy.deepcopy(CAPABILITIES)


def _resolve(path: str) -> Any:
    module_name, name = path.rsplit(".", 1)
    return getattr(importlib.import_module(module_name), name)


def agent_catalog() -> dict[str, Any]:
    """Describe public analysis operations and external command builders.

    Signatures and docstrings come from the running installation. The result
    is JSON-serializable and is suitable for a tool-discovery harness. Merely
    listing it never runs external programs. It is not an autonomous agent.
    """
    from ..external import PYECO_BRIDGES, RUNNERS

    operations = []
    for path in sorted({p for row in CAPABILITIES for p in row["apis"]}):
        function = _resolve(path)
        operations.append(
            {
                "name": path,
                "signature": str(inspect.signature(function)),
                "description": (inspect.getdoc(function) or "").split("\n")[0],
            }
        )
    runners = []
    for name, cls in sorted(RUNNERS.items()):
        runners.append(
            {
                "name": name,
                "executable": cls.exe_name,
                "database": cls.database,
                "builders": {
                    method: str(inspect.signature(getattr(cls, method)))
                    for method in dir(cls)
                    if method.startswith("build_") and method != "build_args"
                },
                "functional_verification": "requires_real_smoke_test",
            }
        )
    return {
        "schema": "thetaverse.agent-catalog/v1",
        "audit_date": AUDIT_DATE,
        "operations": operations,
        "runners": runners,
        "bridges": {name: cls.package for name, cls in sorted(PYECO_BRIDGES.items())},
        "contracts": capability_contracts(),
    }


def plan_tool(
    name: str,
    arguments: Mapping[str, Any],
    *,
    builder: str = "build_command",
) -> dict[str, Any]:
    """Validate a tool-builder call and return its argv without executing it.

    Only registered tools and ``build_*`` methods are callable through this
    planning endpoint; execution is an explicit ``external``/``workflows`` call.
    """
    from ..external import get_runner

    if not builder.startswith("build_") or builder == "build_args":
        raise ValueError("only tool-specific build_* methods can be planned")
    runner = get_runner(name, dry_run=True)
    method = getattr(runner, builder, None)
    if not callable(method):
        raise ValueError(f"{name} does not provide builder {builder!r}")
    inspect.signature(method).bind(**arguments)
    argv = method(**arguments)
    return {
        "tool": name,
        "builder": builder,
        "argv": argv,
        "dry_run": True,
        "executed": False,
        "verified": False,
    }
