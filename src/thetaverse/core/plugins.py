"""Load third-party reader extensions via setuptools entry points.

The entry-point group (declared in consumer packages' ``pyproject.toml``)::

    [project.entry-points."thetaverse.readers"]
    mytool = "mypkg.readers:register"

Each entry point's callable is invoked with no arguments; it should call
:func:`thetaverse.io.register_reader`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

from .logging import get_logger

__all__ = [
    "READER_GROUP",
    "RUNNER_GROUP",
    "PLUGIN_GROUPS",
    "PLUGIN_DISCOVERY_REPORT_SCHEMA",
    "PluginLoadFailure",
    "PluginLoadReport",
    "load_entry_points_report",
    "load_all_plugins_report",
    "load_entry_points",
    "load_all_plugins",
]

_logger = get_logger("plugins")

READER_GROUP = "thetaverse.readers"

RUNNER_GROUP = "thetaverse.runners"

PLUGIN_GROUPS = (READER_GROUP, RUNNER_GROUP)
PLUGIN_DISCOVERY_REPORT_SCHEMA = "thetaverse.plugin-discovery-report/v1"

_LOADED: set[str] = set()
_REPORTS: dict[str, PluginLoadReport] = {}


@dataclass(frozen=True)
class PluginLoadFailure:
    """One entry-point failure captured during plugin discovery.

    Plugin imports remain non-fatal so ``import thetaverse`` is safe, while
    this record makes a broken provider visible to audits and CI.
    """

    group: str
    name: str
    stage: Literal["discover", "load", "register"]
    error_type: str
    message: str
    distribution: str | None = None

    def to_dict(self) -> dict[str, str | None]:
        """Return a deterministic JSON-friendly failure record."""
        return {
            "group": self.group,
            "name": self.name,
            "stage": self.stage,
            "error_type": self.error_type,
            "message": self.message,
            "distribution": self.distribution,
        }


@dataclass(frozen=True)
class PluginLoadReport:
    """Structured evidence for one entry-point group load attempt."""

    group: str
    discovered: tuple[str, ...]
    loaded: tuple[str, ...]
    failures: tuple[PluginLoadFailure, ...] = ()

    @property
    def passed(self) -> bool:
        """Whether discovery completed without a provider failure."""
        return not self.failures

    def to_dict(self) -> dict[str, Any]:
        """Return a stable JSON representation suitable for environment audits."""
        return {
            "group": self.group,
            "discovered": list(self.discovered),
            "loaded": list(self.loaded),
            "failures": [failure.to_dict() for failure in self.failures],
            "passed": self.passed,
        }

    def format_text(self) -> str:
        """Render a compact human-readable discovery report."""
        lines = [
            f"{self.group}: {'PASS' if self.passed else 'FAIL'}",
            f"  discovered: {len(self.discovered)}",
            f"  loaded: {len(self.loaded)}",
        ]
        for failure in self.failures:
            source = f" ({failure.distribution})" if failure.distribution else ""
            lines.append(
                f"  FAIL {failure.name}{source} [{failure.stage}]: "
                f"{failure.error_type}: {failure.message}"
            )
        return "\n".join(lines)


def _distribution_name(entry_point: Any) -> str | None:
    """Return an entry-point distribution name when metadata exposes it."""
    distribution = getattr(entry_point, "dist", None)
    name = getattr(distribution, "name", None)
    return str(name) if name else None


def _failure(
    group: str,
    entry_point: Any,
    stage: Literal["discover", "load", "register"],
    exc: BaseException,
) -> PluginLoadFailure:
    return PluginLoadFailure(
        group=group,
        name=str(getattr(entry_point, "name", "<entry-points>")),
        stage=stage,
        error_type=type(exc).__name__,
        message=str(exc),
        distribution=_distribution_name(entry_point),
    )


def load_entry_points_report(group: str, *, force: bool = False) -> PluginLoadReport:
    """Discover and invoke one entry-point group with structured evidence.

    The operation is idempotent by default. A failed provider never prevents
    other providers from loading, but every failure is retained in the report
    returned by this function. Use ``force=True`` for an explicit fresh
    discovery attempt (mainly useful in tests and plugin development).
    """
    group = str(group).strip()
    if not group:
        raise ValueError("plugin entry-point group must be non-empty")
    if group in _LOADED and not force:
        return _REPORTS.get(
            group,
            PluginLoadReport(group=group, discovered=(), loaded=(), failures=()),
        )
    try:
        from importlib.metadata import entry_points
    except ImportError:  # pragma: no cover
        report = PluginLoadReport(group=group, discovered=(), loaded=(), failures=())
        _REPORTS[group] = report
        _LOADED.add(group)
        return report

    try:
        eps = entry_points()
        selected = list(eps.select(group=group))
    except Exception as exc:  # pragma: no cover
        failure = _failure(group, None, "discover", exc)
        report = PluginLoadReport(
            group=group,
            discovered=(),
            loaded=(),
            failures=(failure,),
        )
        _REPORTS[group] = report
        _LOADED.add(group)
        _logger.warning("Could not enumerate entry points for %s: %s", group, exp_str(exc))
        return report

    selected.sort(key=lambda item: str(getattr(item, "name", "")))
    discovered = tuple(str(getattr(item, "name", "<unnamed>")) for item in selected)
    loaded: list[str] = []
    failures: list[PluginLoadFailure] = []
    for ep in selected:
        name = str(getattr(ep, "name", "<unnamed>"))
        try:
            target: Any = ep.load()
        except Exception as exc:
            failures.append(_failure(group, ep, "load", exc))
            _logger.warning(
                "Failed to resolve plugin %s from group %s: %s",
                name,
                group,
                exp_str(exc),
            )
            continue
        if not callable(target):
            error = TypeError("entry point target is not callable")
            failures.append(_failure(group, ep, "register", error))
            _logger.warning(
                "Failed to register plugin %s from group %s: %s",
                name,
                group,
                exp_str(error),
            )
            continue
        try:
            target()
        except Exception as exc:
            failures.append(_failure(group, ep, "register", exc))
            _logger.warning(
                "Failed to register plugin %s from group %s: %s",
                name,
                group,
                exp_str(exc),
            )
            continue
        loaded.append(name)

    report = PluginLoadReport(
        group=group,
        discovered=discovered,
        loaded=tuple(loaded),
        failures=tuple(failures),
    )
    _REPORTS[group] = report
    _LOADED.add(group)
    if loaded:
        _logger.debug("Loaded %s plugins from %s: %s", len(loaded), group, loaded)
    return report


def load_entry_points(group: str, *, force: bool = False) -> list[str]:
    """Load and invoke every entry point in ``group``.

    Returns the names that were invoked. Errors in a single plugin are logged
    and skipped so a broken third-party package cannot take down imports.
    """
    if group in _LOADED and not force:
        return []
    return list(load_entry_points_report(group, force=force).loaded)


def exp_str(exc: BaseException) -> str:
    return f"{type(exc).__name__}: {exc}"


def load_all_plugins(*, force: bool = False) -> dict[str, list[str]]:
    """Load every reader entry point."""
    return {group: load_entry_points(group, force=force) for group in PLUGIN_GROUPS}


def load_all_plugins_report(*, force: bool = False) -> dict[str, PluginLoadReport]:
    """Load every supported plugin group and return per-group evidence."""
    return {group: load_entry_points_report(group, force=force) for group in PLUGIN_GROUPS}
