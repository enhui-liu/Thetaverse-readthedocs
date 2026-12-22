"""Provenance records.

Every operation that changes a ThetaData or runs an external tool appends a
:class:`ProvenanceRecord` to the object it touched. The result is a replayable,
serialisable log of how a dataset reached its current state.
"""

from __future__ import annotations

import datetime as _dt
import platform
from dataclasses import dataclass, field
from typing import Any

from .._version import __version__

__all__ = ["ProvenanceRecord", "ProvenanceLog", "combine_provenance", "utc_now"]


def utc_now() -> str:
    """Return the current UTC time as an ISO-8601 string with second precision."""
    return _dt.datetime.now(_dt.UTC).replace(microsecond=0).isoformat()


def _jsonable(value: Any) -> Any:
    """Coerce a parameter value into something JSON-serialisable."""
    import os

    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, os.PathLike):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (set, frozenset)):
        # Set iteration order depends on hash randomisation. Provenance and
        # pipeline plans must remain byte-stable across Python processes, so
        # sort their JSON-normalised members by a canonical representation.
        import json

        members = [_jsonable(v) for v in value]
        return sorted(
            members,
            key=lambda item: json.dumps(
                item,
                sort_keys=True,
                separators=(",", ":"),
                ensure_ascii=False,
                default=repr,
            ),
        )
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    # Arrays before scalars: a multi-element array has .item(), but calling it
    # raises, and the repr fallback below would both lose round-trippability
    # and silently elide a long array down to "array([1, 2, ..., 999])".
    tolist = getattr(value, "tolist", None)
    if callable(tolist) and getattr(value, "ndim", 0) >= 1:
        try:
            return _jsonable(tolist())
        except Exception:  # pragma: no cover - defensive
            pass
    # numpy scalars and anything else: fall back to repr rather than failing,
    # since provenance must never be the reason an analysis crashes.
    item = getattr(value, "item", None)
    if callable(item):
        try:
            return _jsonable(item())
        except Exception:  # pragma: no cover - defensive
            pass
    return repr(value)


@dataclass
class ProvenanceRecord:
    """One recorded operation.

    Attributes
    ----------
    operation
        Dotted name of what ran, e.g. ``"pp.filter_features"`` or
        ``"tl.alpha_diversity"``.
    parameters
        The arguments the operation was called with, JSON-coerced.
    timestamp
        ISO-8601 UTC timestamp of when the record was created.
    inputs, outputs
        File paths consumed and produced, for external tool runs.
    tool_version
        Version string reported by an external tool, when applicable.
    notes
        Free-form annotation, e.g. a shape change or a count of dropped rows.
    """

    operation: str
    parameters: dict[str, Any] = field(default_factory=dict)
    timestamp: str = field(default_factory=utc_now)
    inputs: list[str] = field(default_factory=list)
    outputs: list[str] = field(default_factory=list)
    tool_version: str | None = None
    thetaverse_version: str = __version__
    python_version: str = field(default_factory=platform.python_version)
    notes: str | None = None

    @classmethod
    def create(cls, operation: str, /, **parameters: Any) -> ProvenanceRecord:
        """Build a record, JSON-coercing ``parameters``.

        Reserved keys (``inputs``, ``outputs``, ``tool_version``, ``notes``)
        are lifted out of ``parameters`` into their own fields.
        """
        reserved = {}
        for key in ("inputs", "outputs", "tool_version", "notes"):
            if key in parameters:
                reserved[key] = parameters.pop(key)
        record = cls(
            operation=operation, parameters={k: _jsonable(v) for k, v in parameters.items()}
        )
        if "inputs" in reserved:
            record.inputs = [str(p) for p in reserved["inputs"] or []]
        if "outputs" in reserved:
            record.outputs = [str(p) for p in reserved["outputs"] or []]
        if "tool_version" in reserved:
            record.tool_version = reserved["tool_version"]
        if "notes" in reserved:
            record.notes = reserved["notes"]
        return record

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serialisable mapping."""
        return {
            "operation": self.operation,
            "parameters": self.parameters,
            "timestamp": self.timestamp,
            "inputs": list(self.inputs),
            "outputs": list(self.outputs),
            "tool_version": self.tool_version,
            "thetaverse_version": self.thetaverse_version,
            "python_version": self.python_version,
            "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> ProvenanceRecord:
        """Rebuild a record from :meth:`to_dict` output."""
        known = set(cls.__dataclass_fields__)
        return cls(**{k: v for k, v in data.items() if k in known})

    def __str__(self) -> str:
        suffix = f" ({self.notes})" if self.notes else ""
        return f"[{self.timestamp}] {self.operation}{suffix}"


class ProvenanceLog:
    """An append-only, ordered sequence of :class:`ProvenanceRecord`."""

    __slots__ = ("_records",)

    def __init__(self, records: list[ProvenanceRecord] | None = None):
        self._records: list[ProvenanceRecord] = list(records or [])

    def append(self, record: ProvenanceRecord) -> ProvenanceRecord:
        """Append ``record`` and return it.

        Always appends. Use :meth:`record` for analysis steps that should
        honour :attr:`thetaverse.settings.track_provenance`.
        """
        self._records.append(record)
        return record

    def record(self, operation: str, /, **parameters: Any) -> ProvenanceRecord | None:
        """Build and append a record in one call.

        When :attr:`thetaverse.settings.track_provenance` is false the record
        is built but **not** stored, and ``None`` is returned. Merging logs via
        :meth:`append` / :meth:`extend` is unaffected so loaded history is kept.
        """
        if not _tracking_enabled():
            return None
        return self.append(ProvenanceRecord.create(operation, **parameters))

    def extend(self, records: ProvenanceLog | list[ProvenanceRecord]) -> None:
        """Append every record from another log or list."""
        self._records.extend(records)

    def copy(self) -> ProvenanceLog:
        """Return an independent log holding the same records."""
        return ProvenanceLog(list(self._records))

    def operations(self) -> list[str]:
        """Return the operation names in order."""
        return [r.operation for r in self._records]

    def to_list(self) -> list[dict[str, Any]]:
        """Return a JSON-serialisable list of records."""
        return [r.to_dict() for r in self._records]

    @classmethod
    def from_list(cls, data: list[dict[str, Any]]) -> ProvenanceLog:
        """Rebuild a log from :meth:`to_list` output."""
        return cls([ProvenanceRecord.from_dict(d) for d in data])

    def __iter__(self):
        return iter(self._records)

    def __len__(self) -> int:
        return len(self._records)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return ProvenanceLog(self._records[index])
        return self._records[index]

    def __bool__(self) -> bool:
        return bool(self._records)

    def __repr__(self) -> str:
        return (
            f"ProvenanceLog({len(self._records)} record(s): {', '.join(self.operations()) or '-'})"
        )


def combine_provenance(*logs: ProvenanceLog) -> ProvenanceLog:
    """Preserve every parent history in input order without guessing event identity.

    Records are deep-copied so editing a result's parameters cannot change its
    parents. Identical serialized records may be independent events, so they
    are not deduplicated. This is an event history, not executable DAG replay.
    """
    import copy

    result = ProvenanceLog()
    for log in logs:
        for record in log:
            result.append(copy.deepcopy(record))
    return result


def _tracking_enabled() -> bool:
    """Return whether new analysis provenance should be stored."""
    try:
        from .config import settings

        return bool(settings.track_provenance)
    except Exception:  # pragma: no cover - settings always importable in-tree
        return True
