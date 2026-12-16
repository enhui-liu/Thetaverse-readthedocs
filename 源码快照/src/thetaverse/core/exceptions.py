"""Exception hierarchy for ThetaVerse.

Every error raised deliberately by ThetaVerse derives from
:class:`ThetaVerseError`, so that callers can distinguish a toolkit-level
problem from an unexpected bug in a dependency.
"""

from __future__ import annotations

__all__ = [
    "ThetaVerseError",
    "ValidationError",
    "MissingDependencyError",
    "ExternalToolError",
    "ExecutableNotFoundError",
    "DatabaseNotFoundError",
    "ParserError",
    "PipelineError",
    "ConformanceError",
    "ScientificValidationError",
    "PluginScaffoldError",
    "GalleryError",
    "CompatibilityError",
    "CatalogueError",
    "BenchmarkError",
    "ThetaVerseDeprecationWarning",
]


class ThetaVerseError(Exception):
    """Base class for all errors raised by ThetaVerse."""


class ValidationError(ThetaVerseError, ValueError):
    """A data object or argument failed validation.

    Subclasses :class:`ValueError` so that existing ``except ValueError``
    handlers keep working.
    """


class MissingDependencyError(ThetaVerseError, ImportError):
    """An optional Python dependency is required but not installed."""

    def __init__(self, package: str, extra: str | None = None, purpose: str | None = None):
        self.package = package
        self.extra = extra
        self.purpose = purpose
        if extra:
            hint = (
                f"from a ThetaVerse checkout: python -m pip install -e '.[{extra}]'; "
                f"after publication: pip install 'thetaverse[{extra}]'"
            )
        else:
            hint = (
                f"from a ThetaVerse checkout: python -m pip install -e .; "
                f"after publication: pip install {package}"
            )
        why = f" is required {purpose}" if purpose else " is required"
        super().__init__(f"{package!r}{why} but is not installed. Install it with: {hint}")


class ExternalToolError(ThetaVerseError, RuntimeError):
    """An external executable ran but exited with a non-zero status."""

    def __init__(
        self,
        tool: str,
        returncode: int,
        argv: list[str] | None = None,
        stderr: str | None = None,
    ):
        self.tool = tool
        self.returncode = returncode
        self.argv = list(argv or [])
        self.stderr = stderr
        parts = [f"{tool} exited with status {returncode}"]
        if self.argv:
            parts.append("command: " + " ".join(self.argv))
        if stderr:
            tail = stderr.strip().splitlines()[-20:]
            if tail:
                body = "\n".join(tail)
                parts.append(f"stderr (last {len(tail)} lines):\n{body}")
        super().__init__("\n".join(parts))


class ExecutableNotFoundError(ThetaVerseError, FileNotFoundError):
    """A required external executable could not be located on ``PATH``."""

    def __init__(self, tool: str, candidates: list[str] | None = None, env_var: str | None = None):
        self.tool = tool
        self.candidates = list(candidates or [])
        self.env_var = env_var
        parts = [f"Executable for {tool!r} was not found on PATH."]
        if self.candidates:
            parts.append("Looked for: " + ", ".join(self.candidates) + ".")
        if env_var:
            parts.append(f"Set ${env_var} to point at it, or pass an explicit path.")
        super().__init__(" ".join(parts))


class DatabaseNotFoundError(ThetaVerseError, FileNotFoundError):
    """A required reference database directory could not be located."""

    def __init__(self, name: str, env_var: str | None = None, searched: list[str] | None = None):
        self.name = name
        self.env_var = env_var
        self.searched = list(searched or [])
        parts = [f"Reference database {name!r} was not found."]
        if env_var:
            parts.append(f"Set ${env_var} to its directory.")
        if self.searched:
            parts.append("Searched: " + ", ".join(self.searched) + ".")
        super().__init__(" ".join(parts))


class ParserError(ThetaVerseError):
    """A tool output file could not be parsed into the expected shape."""

    def __init__(self, path: str, reason: str):
        self.path = path
        self.reason = reason
        super().__init__(f"Failed to parse {path}: {reason}")


class PipelineError(ThetaVerseError, RuntimeError):
    """A composable ThetaVerse pipeline cannot execute its contract."""


class ConformanceError(ThetaVerseError, RuntimeError):
    """A plugin or action failed the ThetaVerse ecosystem conformance gate."""


class ScientificValidationError(ThetaVerseError, RuntimeError):
    """A numerical reference check failed or required evidence was unavailable."""


class PluginScaffoldError(ThetaVerseError, RuntimeError):
    """An external plugin project could not be rendered safely."""


class GalleryError(ThetaVerseError, RuntimeError):
    """A visualizer gallery could not be rendered as complete evidence."""


class CompatibilityError(ThetaVerseError, RuntimeError):
    """A release candidate contains an unscheduled public compatibility break."""


class CatalogueError(ThetaVerseError, RuntimeError):
    """A plugin catalogue record failed identity, review or signature checks."""


class BenchmarkError(ThetaVerseError, RuntimeError):
    """A biological benchmark asset or acceptance criterion failed validation."""


class ThetaVerseDeprecationWarning(FutureWarning):
    """A public ThetaVerse target is scheduled for removal."""
