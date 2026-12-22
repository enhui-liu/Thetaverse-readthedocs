"""Fail-closed preregistration and three-way MAG pilot evidence harness.

The harness validates a ``thetaverse.mag-pilot/v1`` specification, executes the
three preregistered paths only after P1a-G0/P1a-G1 pass and ``--allow-execute`` is
given, compares only preregistered outputs, and records raw logs and output
hashes. ``validate`` never starts a subprocess. An inventory-complete validation
is inventory evidence only; a passing run is wrapper-fidelity evidence only.
E4 remains open.

Specification outline (declared path fields are relative to the specification
file; argv runs with the per-path output directory as its working directory)::

    {
      "schema": "thetaverse.mag-pilot/v1",
      "run_id": "mag-pilot-001",
      "contract_id": "mag.validate_inputs",
      "data_state": "real_workflow_pilot",
      "execution_mode": "container",
      "profile": "short_read_single",
      "sample_accession": "SRR000001",
      "data_license": "CC0-1.0",
      "inputs": [
        {"path": "R1.fastq.gz", "sha256": "<64 hex>", "role": "R1"},
        {"path": "R2.fastq.gz", "sha256": "<64 hex>", "role": "R2"}
      ],
      "pairing": {
        "layout": "paired_end",
        "sample_accession": "SRR000001",
        "r1_role": "R1",
        "r2_role": "R2",
        "method": "full_fastq_records"
      },
      "container": {"runtime": "docker", "image": "registry/image@sha256:<64 hex>",
                    "image_digest": "sha256:<64 hex>"},
      "tools": [{"name": "fastp", "path": "bin/fastp", "sha256": "<64 hex>",
                 "version": "fastp 0.23.4"}],
      "databases": [{"name": "gtdbtk", "path": "db/gtdbtk",
                     "sha256": "<64 hex>", "version": "r220",
                     "structure_check": {
                       "kind": "required_files",
                       "files": [{"path": "marker", "min_bytes": 1}],
                       "required_directories": ["taxonomy"]
                     }}],
      "required_contract_ids": ["mag.validate_inputs", "mag.qc",
                                "mag.relations", "mag.bundle"],
      "quality_table": {"path": "quality.csv", "format": "csv",
                        "marker_evidence_complete": true},
      "parameters": {"threads": 8, "seed": 17},
      "paths": {
        "direct_cli": {
          "argv": ["bin/tool", "--out", "result.json"],
          "outputs": [{"name": "summary", "path": "result.json",
                       "comparison": "json_tolerance"}]
        },
        "thetaverse_adapter": {
          "argv": ["bin/tool", "--out", "result.json"],
          "outputs": [{"name": "summary", "path": "result.json",
                       "comparison": "json_tolerance"}]
        },
        "independent_baseline": {
          "implementation": {"name": "external-reference", "version": "<pinned version>",
                             "source": "<preregistered source>"},
          "argv": ["bin/tool", "--out", "result.json"],
          "outputs": [{"name": "summary", "path": "result.json",
                       "comparison": "json_tolerance"}]
        }
      },
      "normalization": {"text": ["normalize_newlines"]},
      "tolerances": {"absolute": 0.001, "relative": 0.0},
      "acceptance": {
        "output_comparison": "all_declared_outputs",
        "negative_controls": "all_nonzero",
        "tolerances_locked": true
      },
      "negative_controls": [
        {"name": "missing-input", "argv": ["bin/tool", "--bad-input"],
         "expected_nonzero": true, "expected_reason": "missing_input"},
        {"name": "invalid-pairing", "argv": ["bin/tool", "--bad-pair"],
         "expected_nonzero": true, "expected_reason": "invalid_pairing"},
        {"name": "tamper-resume", "kind": "harness",
         "expected_reason": "artifact checksum mismatch"},
        {"name": "corrupt-bundle", "kind": "harness",
         "expected_reason": "ProjectBundleIntegrityFailed"}
      ],
      "project_bundle": {
        "path": "thetaverse_adapter/project.thetaverse",
        "self_contained": true,
        "manifest_sha256": "<optional 64 hex>"
      }
    }

All three path kinds are required: ``direct_cli``, ``thetaverse_adapter`` and
``independent_baseline``. ``execution_mode`` is ``host`` or ``container``. Host
execution is restricted to explicitly marked synthetic contract tests; real
pilots must execute through a supported container runtime. ``contract_id`` and
``contract_ids`` are optional declared-only metadata. When
``required_contract_ids`` is supplied it must include at least
``mag.validate_inputs``, ``mag.qc``, ``mag.relations`` and ``mag.bundle``. G1
enforces only ``mag.validate_inputs`` against resolved input paths, observed
hashes, roles, license and the full pairing report. The other three are
postconditions: ``mag.qc`` is enforced against the declared adapter-output
``quality_table`` at G4, while ``mag.relations`` and ``mag.bundle`` are enforced
at G5. Validation records those postconditions as pending. The report never
treats declaration as execution evidence. Output declarations may be strings
for exact-hash comparison or objects as above. Unit and schema declarations are
preserved and must match across all paths. Table comparisons additionally
require ``columns``, ``key`` and ``numeric_columns``. Database directory SHA256
is a deterministic hash of relative entry names, entry types and file-content
hashes; file databases use the ordinary file SHA256. Database
``structure_check`` declarations must name required regular files and may name
required directories; plain strings and nonempty-only checks are rejected.
``project_bundle`` is optional at preregistration time, but no pilot can pass
P1a-G5 without a declared self-contained bundle. Its path is relative to the
pilot output directory. P1a-G5 reloads the original and a temporary moved copy
with ``thetaverse.io.read_project_bundle``, verifies artifact integrity, and
compares entities, relations and evidence across both reloads. Container mode
requires a digest-pinned image reference and records runtime-version and image
inspect probes before launching any positive path. A terminal sidecar binds the
report identity, gate/execution records and artifact hashes for safe resume.
The harness does not prove stage-graph equivalence between the three paths.
"""

from __future__ import annotations

import argparse
import contextlib
import copy
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from datetime import UTC, datetime
from itertools import zip_longest
from pathlib import Path, PurePosixPath
from typing import Any

from thetaverse import capabilities
from thetaverse.capabilities import capability_contracts

from ._safe_write import write_json_output, write_text_output
from .mag_preflight import DATABASE_SPECS, TOOL_SPECS

try:
    import psutil
except ImportError:  # pragma: no cover - depends on the host environment
    psutil = None

SCHEMA = "thetaverse.mag-pilot/v1"
REPORT_SCHEMA = "thetaverse.mag-pilot-report/v1"
TERMINAL_SCHEMA = "thetaverse.mag-pilot-terminal/v1"
TERMINAL_SIDECAR = "mag_pilot_terminal.json"
PATH_KINDS = ("direct_cli", "thetaverse_adapter", "independent_baseline")
REQUIRED_TOOLS = tuple(TOOL_SPECS)
REQUIRED_DATABASES = tuple(DATABASE_SPECS)
CANONICAL_CONTRACT_IDS = tuple(row["id"] for row in capability_contracts())
ENFORCED_CONTRACT_IDS = ("mag.validate_inputs", "mag.qc", "mag.relations", "mag.bundle")
POSTCONDITION_GATES = {
    "mag.qc": "P1a-G4",
    "mag.relations": "P1a-G5",
    "mag.bundle": "P1a-G5",
}
REQUIRED_CONTROL_NAMES = ("missing-input", "invalid-pairing", "tamper-resume", "corrupt-bundle")
EXECUTION_MODES = {"host", "container"}
CONTAINER_RUNTIMES = {"docker", "podman", "singularity", "apptainer"}
SHA256_RE = re.compile(r"[0-9a-fA-F]{64}")
CONTAINER_DIGEST_RE = re.compile(r"sha256:[0-9a-fA-F]{64}")
RUN_ID_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
COMPARISON_MODES = {"exact_hash", "json_tolerance", "table_tolerance", "text_normalization"}
TEXT_NORMALIZATIONS = {
    "none",
    "normalize_newlines",
    "strip_trailing_whitespace",
    "strip_outer_whitespace",
    "replace_run_directory",
    "replace_spec_directory",
}
PLACEHOLDER_TEXT = {
    "",
    "unknown",
    "none",
    "n/a",
    "na",
    "null",
    "missing",
    "not_recorded",
    "not_recorded_yet",
    "not_provided",
    "not_specified",
    "todo",
    "tbd",
    "replace_me",
    "placeholder",
    "changeme",
}
GATE_NAMES = tuple(f"P1a-G{number}" for number in range(8))
LIMITS = [
    "Inventory complete means only that preregistration and local inventory gates passed; it is not execution authorization.",
    "A passing run compares preregistered outputs; it does not establish tool accuracy or biological validity.",
    "Real pilots execute only through the declared container runtime; host execution is synthetic-only and never a container fallback.",
    "Container execution records runtime-version and digest-pinned image inspect probes; validation itself never starts a subprocess.",
    "FASTQ pairing checks every record's mate ID, sequence and quality length; it is not a sequencing-quality audit.",
    "The harness compares preregistered commands and outputs; it does not prove stage-graph equivalence between direct, adapter and baseline paths.",
    "Peak RSS is sampled with psutil when available and is otherwise explicitly unavailable.",
    "E4 remains open; no report from this harness closes E4 or establishes L3/L4 evidence.",
]


class PilotError(RuntimeError):
    """A fail-closed harness refusal."""


def _utc_now() -> str:
    return datetime.now(UTC).isoformat()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _sha256_bytes(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def _sha256_database(path: Path) -> tuple[str, str]:
    """Return ``(sha256, algorithm)`` for a preregistered database path."""

    if path.is_file():
        return _sha256_file(path), "file_sha256"
    digest = hashlib.sha256(b"thetaverse.mag-pilot/database-tree/v1\0")
    entries = sorted(path.rglob("*"), key=lambda item: item.relative_to(path).as_posix())
    for entry in entries:
        if entry.is_symlink():
            raise ValueError(f"database tree contains a symlink: {entry}")
        relative = entry.relative_to(path).as_posix().encode("utf-8")
        digest.update(len(relative).to_bytes(8, "big"))
        digest.update(relative)
        if entry.is_dir():
            digest.update(b"D")
        elif entry.is_file():
            digest.update(b"F")
            digest.update(bytes.fromhex(_sha256_file(entry)))
        else:
            raise ValueError(f"database tree contains a non-regular entry: {entry}")
    return digest.hexdigest(), "directory_tree_sha256_v1"


def _is_sha256(value: Any) -> bool:
    return isinstance(value, str) and SHA256_RE.fullmatch(value) is not None


def _is_placeholder(value: Any) -> bool:
    if not isinstance(value, str):
        return True
    folded = value.strip().casefold()
    return folded in PLACEHOLDER_TEXT or any(
        marker in folded for marker in ("replace_me", "placeholder", "changeme", "todo", "tbd")
    )


def _resolve_path(raw: str, base: Path) -> Path:
    candidate = Path(raw).expanduser()
    if not candidate.is_absolute():
        candidate = base / candidate
    return candidate.resolve(strict=False)


def _safe_relative_output(raw: Any) -> str | None:
    if not isinstance(raw, str) or not raw or "\x00" in raw:
        return None
    portable = raw.replace("\\", "/")
    path = PurePosixPath(portable)
    if path.is_absolute() or any(part in {"", ".", ".."} for part in path.parts):
        return None
    if re.match(r"^[A-Za-z]:", portable):
        return None
    if path.parts and path.parts[0] == "_logs":
        return None
    return path.as_posix()


def _add_blocker(
    blockers: list[dict[str, str]], gate: str, code: str, subject: str, message: str
) -> None:
    blockers.append({"gate": gate, "code": code, "subject": subject, "message": message})


def _capability_errors(contract_id: str, state: dict[str, Any]) -> list[str]:
    checker = getattr(capabilities, "check_capability_contract", None)
    if not callable(checker):
        return ["thetaverse.capabilities.check_capability_contract is unavailable"]
    try:
        errors = checker(contract_id, state)
        if not isinstance(errors, list) or any(not isinstance(item, str) for item in errors):
            return ["check_capability_contract must return list[str]"]
        return errors
    except Exception as exc:
        return [f"{type(exc).__name__}: {exc}"]


def _normalized_reason(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.casefold()).strip("_")


def _reason_matches(expected: str, observed: str) -> bool:
    expected_normalized = _normalized_reason(expected)
    observed_normalized = _normalized_reason(observed)
    return bool(expected_normalized) and expected_normalized in observed_normalized


def _string_list(value: Any, label: str, blockers: list[dict[str, str]], gate: str) -> list[str]:
    if not isinstance(value, list) or any(not isinstance(item, str) for item in value):
        _add_blocker(blockers, gate, "invalid_list", label, f"{label} must be a list[str].")
        return []
    return value


def _nonempty_string(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _finite_nonnegative(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
        and value >= 0
    )


def _positive_timeout(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
        and value > 0
    )


def _normalize_tolerances(value: Any, blockers: list[dict[str, str]]) -> dict[str, Any]:
    if not isinstance(value, dict):
        _add_blocker(
            blockers, "P1a-G0", "invalid_tolerances", "tolerances", "tolerances must be an object."
        )
        return {"absolute": 0.0, "relative": 0.0}

    def one(source: dict[str, Any], label: str) -> dict[str, float]:
        result: dict[str, float] = {}
        for key in ("absolute", "relative"):
            item = source.get(key)
            if not _finite_nonnegative(item):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_tolerance",
                    f"{label}.{key}",
                    f"{label}.{key} must be a finite non-negative number.",
                )
                item = 0.0
            result[key] = float(item)
        return result

    if "json" in value or "table" in value:
        result: dict[str, Any] = {}
        for key in ("json", "table"):
            source = value.get(key)
            if not isinstance(source, dict):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_tolerances",
                    f"tolerances.{key}",
                    f"tolerances.{key} must contain absolute and relative tolerances.",
                )
                source = {}
            result[key] = one(source, f"tolerances.{key}")
        return result
    return one(value, "tolerances")


def _tolerance_for(tolerances: dict[str, Any], mode: str) -> dict[str, float]:
    key = "json" if mode == "json_tolerance" else "table"
    if key in tolerances:
        return tolerances[key]
    return {"absolute": float(tolerances["absolute"]), "relative": float(tolerances["relative"])}


def _normalize_text_operations(value: Any, label: str, blockers: list[dict[str, str]]) -> list[str]:
    operations = _string_list(value, label, blockers, "P1a-G0")
    unknown = sorted(set(operations) - TEXT_NORMALIZATIONS)
    if unknown:
        _add_blocker(
            blockers,
            "P1a-G0",
            "unknown_normalization",
            label,
            f"Unknown text normalization operations: {', '.join(unknown)}.",
        )
    if "none" in operations and len(operations) > 1:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_normalization",
            label,
            "normalization 'none' cannot be combined with other operations.",
        )
    return operations


def _normalize_text(
    text: str, operations: list[str], *, run_dir: Path | None = None, spec_dir: Path | None = None
) -> str:
    normalized = text
    for operation in operations:
        if operation == "normalize_newlines":
            normalized = normalized.replace("\r\n", "\n").replace("\r", "\n")
        elif operation == "strip_trailing_whitespace":
            normalized = "\n".join(line.rstrip(" \t") for line in normalized.split("\n"))
        elif operation == "strip_outer_whitespace":
            normalized = normalized.strip()
        elif operation == "replace_run_directory" and run_dir is not None:
            normalized = normalized.replace(str(run_dir), "<RUN_DIR>")
            normalized = normalized.replace(str(run_dir.resolve()), "<RUN_DIR>")
        elif operation == "replace_spec_directory" and spec_dir is not None:
            normalized = normalized.replace(str(spec_dir), "<SPEC_DIR>")
            normalized = normalized.replace(str(spec_dir.resolve()), "<SPEC_DIR>")
    return normalized


def _fastq_opener(path: Path):
    name = path.name.casefold()
    if name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    if name.endswith((".fastq", ".fq")):
        return path.open("rt", encoding="utf-8")
    raise ValueError(f"unsupported FASTQ suffix: {path.name}")


def _iter_fastq_records(path: Path):
    with _fastq_opener(path) as handle:
        record_number = 0
        while True:
            header = handle.readline()
            if header == "":
                break
            record_number += 1
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(
                    f"FASTQ record {record_number} has invalid @/+ headers: {path.name}"
                )
            sequence = sequence.rstrip("\r\n")
            quality = quality.rstrip("\r\n")
            if not sequence or not quality:
                raise ValueError(
                    f"FASTQ record {record_number} has an empty sequence or quality: {path.name}"
                )
            if len(sequence) != len(quality):
                raise ValueError(
                    f"FASTQ record {record_number} has invalid sequence/quality lengths: "
                    f"{path.name}"
                )
            fields = header[1:].rstrip("\r\n").split()
            if not fields:
                raise ValueError(f"FASTQ record {record_number} has an empty read ID: {path.name}")
            yield record_number, fields


def _fastq_mate_id(fields: list[str], expected_mate: int) -> str:
    token = fields[0]
    if token.endswith(("/1", "/2")):
        mate = int(token[-1])
        read_id = token[:-2]
    elif len(fields) > 1 and re.match(r"^[12]:", fields[1]):
        mate = int(fields[1][0])
        read_id = token
    elif token.endswith(("1", "2")):
        mate = int(token[-1])
        read_id = token[:-1]
    else:
        raise ValueError(f"FASTQ read ID has no /1, /2 or trailing mate suffix: {token!r}")
    if mate != expected_mate:
        raise ValueError(
            f"FASTQ read ID {token!r} does not carry the expected mate suffix {expected_mate}"
        )
    if not read_id:
        raise ValueError(f"FASTQ read ID is empty after removing the mate suffix: {token!r}")
    return read_id


def _validate_fastq_pair(r1: Path, r2: Path) -> dict[str, Any]:
    count = 0
    first_ids: dict[str, str] = {}
    last_ids: dict[str, str] = {}
    with (
        contextlib.closing(_iter_fastq_records(r1)) as records1,
        contextlib.closing(_iter_fastq_records(r2)) as records2,
    ):
        for left, right in zip_longest(records1, records2):
            if left is None or right is None:
                raise ValueError(
                    f"FASTQ record counts differ: R1 has {count} complete pairs before EOF"
                )
            count += 1
            r1_number, r1_fields = left
            r2_number, r2_fields = right
            if r1_number != r2_number:
                raise ValueError("FASTQ record numbers differ between R1 and R2")
            r1_id = _fastq_mate_id(r1_fields, 1)
            r2_id = _fastq_mate_id(r2_fields, 2)
            if r1_id != r2_id:
                raise ValueError(f"FASTQ pair {count} IDs differ: {r1_id!r} != {r2_id!r}")
            if count == 1:
                first_ids = {"R1": r1_id, "R2": r2_id}
            last_ids = {"R1": r1_id, "R2": r2_id}
    if count == 0:
        raise ValueError("FASTQ files contain no records")
    return {
        "record_count": count,
        "first_read_ids": first_ids,
        "last_read_ids": last_ids,
        "full_pairing_checked": True,
    }


def _normalize_structure_declaration(value: Any) -> dict[str, Any] | None:
    if not isinstance(value, dict) or value.get("kind", "required_files") != "required_files":
        return None
    raw_files = value.get("files")
    if not isinstance(raw_files, list) or not raw_files:
        return None
    required_files: list[dict[str, Any]] = []
    seen_files: set[str] = set()
    for item in raw_files:
        if isinstance(item, str):
            relative = item
            min_bytes = 0
        elif isinstance(item, dict):
            relative = item.get("path")
            if "nonempty" in item and not isinstance(item["nonempty"], bool):
                return None
            min_bytes = item.get("min_bytes", 1 if item.get("nonempty") is True else 0)
            if isinstance(min_bytes, bool) or not isinstance(min_bytes, int) or min_bytes < 0:
                return None
        else:
            return None
        safe = _safe_relative_output(relative)
        if safe is None or safe in seen_files:
            return None
        seen_files.add(safe)
        required_files.append({"path": safe, "min_bytes": min_bytes})
    raw_directories = value.get("required_directories", [])
    if not isinstance(raw_directories, list):
        return None
    required_directories: list[str] = []
    for item in raw_directories:
        safe = _safe_relative_output(item)
        if safe is None or safe in required_directories:
            return None
        required_directories.append(safe)
    return {
        "kind": "required_files",
        "required_files": required_files,
        "required_directories": required_directories,
    }


def _valid_structure_declaration(value: Any) -> bool:
    return _normalize_structure_declaration(value) is not None


def _check_database_structure(path: Path, declaration: Any) -> dict[str, Any]:
    """Execute deterministic required-file/directory checks without a subprocess."""

    normalized = _normalize_structure_declaration(declaration)
    if normalized is None:
        raise ValueError(
            "structure_check must declare required_files and optional required_directories"
        )
    result: dict[str, Any] = {
        "status": "passed",
        "method": "filesystem_structure_v1",
        "kind": "required_files",
        "entry_count": 0,
        "required_files": normalized["required_files"],
        "required_directories": normalized["required_directories"],
        "checked_entries": [],
        "errors": [],
        "checked_at": _utc_now(),
    }
    if path.is_symlink():
        result["errors"].append("database path is a symlink")
    elif not path.is_dir():
        result["errors"].append("structured database root must be a directory")
    else:
        try:
            entries = sorted(path.rglob("*"), key=lambda item: item.relative_to(path).as_posix())
        except OSError as exc:
            entries = []
            result["errors"].append(f"could not inventory database tree: {exc}")
        result["entry_count"] = len(entries)
        for entry in entries:
            if entry.is_symlink() or not (entry.is_file() or entry.is_dir()):
                result["errors"].append(f"database tree contains an unsafe entry: {entry}")
        for required in normalized["required_files"]:
            relative = required["path"]
            target = path / relative
            checked: dict[str, Any] = {
                "path": relative,
                "kind": "required_file",
                "present": False,
                "regular_file": False,
                "bytes": None,
                "nonempty": None,
                "min_bytes": required["min_bytes"],
                "status": "failed",
            }
            if target.is_symlink() or not target.is_file():
                result["errors"].append(
                    f"required database file is missing or not regular: {relative}"
                )
            else:
                try:
                    size = target.stat().st_size
                    checked.update(
                        {
                            "present": True,
                            "regular_file": True,
                            "bytes": size,
                            "nonempty": size > 0,
                            "status": "passed",
                        }
                    )
                    if size < required["min_bytes"]:
                        checked["status"] = "failed"
                        result["errors"].append(
                            f"required database file is smaller than {required['min_bytes']} bytes: "
                            f"{relative}"
                        )
                except OSError as exc:
                    result["errors"].append(
                        f"required database file is unreadable: {relative}: {exc}"
                    )
            result["checked_entries"].append(checked)
        for relative in normalized["required_directories"]:
            target = path / relative
            checked = {
                "path": relative,
                "kind": "required_directory",
                "present": target.is_dir() and not target.is_symlink(),
                "directory": target.is_dir() and not target.is_symlink(),
                "status": "passed" if target.is_dir() and not target.is_symlink() else "failed",
            }
            if not checked["present"]:
                result["errors"].append(f"required database directory is missing: {relative}")
            result["checked_entries"].append(checked)
    if result["errors"]:
        result["status"] = "failed"
    return result


def _resolve_executable(raw: str, tools: list[dict[str, Any]], base: Path) -> Path | None:
    candidate = _resolve_path(raw, base)
    for tool in tools:
        if candidate == tool["resolved_path"]:
            return tool["resolved_path"]
    if not Path(raw).is_absolute() and len(Path(raw).parts) == 1:
        for tool in tools:
            if tool["name"] == raw:
                return tool["resolved_path"]
    return None


def _valid_schema_declaration(value: Any) -> bool:
    if isinstance(value, bool):
        return True
    if isinstance(value, str):
        return not _is_placeholder(value)
    if isinstance(value, (dict, list)):
        try:
            json.dumps(value, allow_nan=False)
        except (TypeError, ValueError):
            return False
        return bool(value)
    return False


def _parse_quality_table(
    value: Any, required: bool, blockers: list[dict[str, str]]
) -> dict[str, Any] | None:
    if value is None:
        if required:
            _add_blocker(
                blockers,
                "P1a-G0",
                "missing_quality_table",
                "quality_table",
                "mag.qc requires a declared adapter-output quality_table postcondition.",
            )
        return None
    if not isinstance(value, dict):
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_quality_table",
            "quality_table",
            "quality_table must be an object.",
        )
        return None
    relative = _safe_relative_output(value.get("path"))
    if relative is None:
        _add_blocker(
            blockers,
            "P1a-G0",
            "unsafe_quality_table_path",
            "quality_table.path",
            "quality_table.path must be relative to the adapter output and traversal-free.",
        )
        return None
    table_format = value.get("format")
    if not isinstance(table_format, str) or table_format not in {"csv", "tsv"}:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_quality_table",
            "quality_table.format",
            "quality_table.format must be 'csv' or 'tsv'.",
        )
        return None
    if value.get("marker_evidence_complete") is not True:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_quality_table",
            "quality_table.marker_evidence_complete",
            "quality_table.marker_evidence_complete must explicitly be true.",
        )
        return None
    return {
        "path": relative,
        "format": table_format,
        "marker_evidence_complete": True,
    }


def _parse_baseline_implementation(
    value: Any, blockers: list[dict[str, str]]
) -> dict[str, Any] | None:
    if not isinstance(value, dict):
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_baseline_implementation",
            "paths.independent_baseline.implementation",
            "The independent baseline must declare implementation name, version and source.",
        )
        return None
    result: dict[str, Any] = {}
    for key in ("name", "version", "source"):
        item = value.get(key)
        if not _nonempty_string(item) or _is_placeholder(item):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_baseline_implementation",
                f"paths.independent_baseline.implementation.{key}",
                f"Baseline implementation {key} must be a non-placeholder string.",
            )
            return None
        result[key] = item.strip()
    digest = value.get("sha256")
    if digest is not None:
        if not _is_sha256(digest):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_baseline_implementation",
                "paths.independent_baseline.implementation.sha256",
                "Baseline implementation sha256 must be a 64-character hexadecimal SHA256.",
            )
            return None
        result["sha256"] = digest.casefold()
    return result


def _parse_outputs(
    value: Any,
    label: str,
    blockers: list[dict[str, str]],
    global_normalization: list[str],
) -> list[dict[str, Any]]:
    if not isinstance(value, list) or not value:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_outputs",
            label,
            f"{label}.outputs must be a non-empty list.",
        )
        return []
    outputs: list[dict[str, Any]] = []
    for index, raw in enumerate(value):
        subject = f"{label}.outputs[{index}]"
        if isinstance(raw, str):
            declaration: dict[str, Any] = {"path": raw}
        elif isinstance(raw, dict):
            declaration = dict(raw)
        else:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_output",
                subject,
                "Each output must be a path string or an object.",
            )
            continue
        relative = _safe_relative_output(declaration.get("path"))
        if relative is None:
            _add_blocker(
                blockers,
                "P1a-G0",
                "unsafe_output_path",
                subject,
                "Output paths must be relative, traversal-free and outside _logs.",
            )
            continue
        name = declaration.get("name", relative)
        if not _nonempty_string(name):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_output_name",
                subject,
                "Output name must be a non-empty string.",
            )
            continue
        mode = declaration.get("comparison", "exact_hash")
        if not isinstance(mode, str) or mode not in COMPARISON_MODES:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_comparison",
                subject,
                f"Unknown output comparison mode: {mode!r}.",
            )
            continue
        expected = declaration.get("expected_sha256")
        if expected is not None and not _is_sha256(expected):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_checksum",
                subject,
                "expected_sha256 must be a 64-character hexadecimal SHA256.",
            )
            continue
        output: dict[str, Any] = {
            "name": name,
            "path": relative,
            "comparison": mode,
            "expected_sha256": expected.casefold() if isinstance(expected, str) else None,
        }
        if "unit" in declaration:
            unit = declaration["unit"]
            if not _nonempty_string(unit) or _is_placeholder(unit):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_output_unit",
                    subject,
                    "Output unit must be a non-placeholder string.",
                )
                continue
            output["unit"] = unit.strip()
        if "schema" in declaration:
            if not _valid_schema_declaration(declaration["schema"]):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_output_schema",
                    subject,
                    "Output schema must be a non-placeholder string, object, list or boolean.",
                )
                continue
            output["schema"] = declaration["schema"]
        if "normalization" in declaration:
            output["normalization"] = _normalize_text_operations(
                declaration["normalization"], f"{subject}.normalization", blockers
            )
        elif mode == "text_normalization":
            output["normalization"] = list(global_normalization)
        if "tolerances" in declaration:
            output["tolerances"] = _normalize_tolerances(declaration["tolerances"], blockers)
        if "delimiter" in declaration and (
            not isinstance(declaration["delimiter"], str)
            or declaration["delimiter"] not in {"\t", ","}
        ):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_delimiter",
                subject,
                "Table delimiter must be '\\t' or ','.",
            )
            continue
        if mode == "table_tolerance":
            columns = _string_list(
                declaration.get("columns"), f"{subject}.columns", blockers, "P1a-G0"
            )
            key = _string_list(declaration.get("key"), f"{subject}.key", blockers, "P1a-G0")
            numeric = _string_list(
                declaration.get("numeric_columns"), f"{subject}.numeric_columns", blockers, "P1a-G0"
            )
            if not columns or len(columns) != len(set(columns)):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_table_schema",
                    subject,
                    "Table columns must be non-empty and unique.",
                )
            if not key or len(key) != len(set(key)) or not set(key) <= set(columns):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_table_key",
                    subject,
                    "Table key must be a non-empty unique subset of columns.",
                )
            if len(numeric) != len(set(numeric)) or not set(numeric) <= set(columns):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_numeric_columns",
                    subject,
                    "numeric_columns must be unique and subset of columns.",
                )
            delimiter = declaration.get("delimiter", "\t")
            if not isinstance(delimiter, str) or delimiter not in {"\t", ","}:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_delimiter",
                    subject,
                    "Table delimiter must be '\\t' or ','.",
                )
                delimiter = "\t"
            output.update(
                {"columns": columns, "key": key, "numeric_columns": numeric, "delimiter": delimiter}
            )
        outputs.append(output)
    names = [output["name"] for output in outputs]
    paths = [output["path"] for output in outputs]
    if len(names) != len(set(names)):
        _add_blocker(
            blockers, "P1a-G0", "duplicate_output_name", label, "Output names must be unique."
        )
    if len(paths) != len(set(paths)):
        _add_blocker(
            blockers, "P1a-G0", "duplicate_output_path", label, "Output paths must be unique."
        )
    return outputs


def _comparison_signature(declaration: dict[str, Any]) -> dict[str, Any]:
    keys = (
        "comparison",
        "unit",
        "schema",
        "columns",
        "key",
        "numeric_columns",
        "delimiter",
        "tolerances",
        "normalization",
    )
    return {key: declaration[key] for key in keys if key in declaration}


def _parse_argv(
    value: Any, label: str, blockers: list[dict[str, str]]
) -> tuple[list[str], Path | None]:
    argv = _string_list(value, f"{label}.argv", blockers, "P1a-G0")
    if not argv:
        _add_blocker(blockers, "P1a-G0", "empty_argv", label, f"{label}.argv must not be empty.")
        return [], None
    if any(not item or "\x00" in item for item in argv):
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_argv",
            label,
            f"{label}.argv must contain non-empty strings without NUL characters.",
        )
    return argv, None


def validate_spec(
    spec: Any, spec_path: str | Path, *, spec_bytes: bytes | None = None
) -> dict[str, Any]:
    """Validate a specification without executing any command."""

    spec_file = Path(spec_path).expanduser().resolve(strict=False)
    base = spec_file.parent
    blockers: list[dict[str, str]] = []
    if spec_bytes is None:
        try:
            encoded = json.dumps(spec, sort_keys=True, separators=(",", ":"), allow_nan=False)
        except (TypeError, ValueError) as exc:
            encoded = f"unserializable:{exc}".encode()
        spec_bytes = encoded.encode()
    spec_hash = _sha256_bytes(spec_bytes)
    context: dict[str, Any] = {
        "run_id": None,
        "contract_id": None,
        "contract_ids": [],
        "required_contract_ids": [],
        "capability_enforcement": {},
        "data_state": None,
        "execution_mode": None,
        "execution_environment": None,
        "profile": None,
        "sample_accession": None,
        "data_license": None,
        "parameters": {},
        "inputs": [],
        "tools": [],
        "databases": [],
        "container": {
            "runtime": None,
            "resolved_runtime": None,
            "image": None,
            "image_digest": None,
            "enforced": False,
            "probe": None,
        },
        "pairing": {},
        "quality_table": None,
        "paths": {},
        "negative_controls": [],
        "project_bundle": None,
        "normalization": {"text": []},
        "tolerances": {"absolute": 0.0, "relative": 0.0},
        "acceptance": {},
    }
    if not isinstance(spec, dict):
        _add_blocker(
            blockers, "P1a-G0", "invalid_spec", "spec", "The specification must be a JSON object."
        )
        return {"spec_hash": spec_hash, "context": context, "blockers": blockers, "ready": False}

    required = (
        "schema",
        "run_id",
        "data_state",
        "execution_mode",
        "profile",
        "sample_accession",
        "data_license",
        "inputs",
        "pairing",
        "tools",
        "databases",
        "parameters",
        "paths",
        "normalization",
        "tolerances",
        "acceptance",
        "negative_controls",
    )
    for field in required:
        if field not in spec:
            _add_blocker(
                blockers, "P1a-G0", "missing_field", field, f"Missing required field: {field}."
            )

    if spec.get("schema") != SCHEMA:
        _add_blocker(
            blockers, "P1a-G0", "invalid_schema", "schema", f"schema must equal {SCHEMA!r}."
        )
    run_id = spec.get("run_id")
    if not isinstance(run_id, str) or RUN_ID_RE.fullmatch(run_id) is None:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_run_id",
            "run_id",
            "run_id must contain 1-128 letters, digits, dots, underscores or hyphens.",
        )
    else:
        context["run_id"] = run_id
    contract_id = spec.get("contract_id")
    if contract_id is not None:
        if not isinstance(contract_id, str) or contract_id not in CANONICAL_CONTRACT_IDS:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_contract_id",
                "contract_id",
                f"contract_id must be one of: {', '.join(CANONICAL_CONTRACT_IDS)}.",
            )
        else:
            context["contract_id"] = contract_id
    declared_contracts: list[str] = []
    if context["contract_id"] is not None:
        declared_contracts.append(context["contract_id"])
    contract_ids = spec.get("contract_ids")
    if contract_ids is not None:
        if not isinstance(contract_ids, list) or any(
            not isinstance(item, str) or item not in CANONICAL_CONTRACT_IDS for item in contract_ids
        ):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_contract_ids",
                "contract_ids",
                f"contract_ids must be a list of canonical IDs: {', '.join(CANONICAL_CONTRACT_IDS)}.",
            )
        else:
            declared_contracts.extend(contract_ids)
    if len(declared_contracts) != len(set(declared_contracts)):
        _add_blocker(
            blockers,
            "P1a-G0",
            "duplicate_contract_ids",
            "contract_ids",
            "contract_ids must not contain duplicates.",
        )
    context["contract_ids"] = list(dict.fromkeys(declared_contracts))
    required_contracts: list[str] = []
    raw_required_contracts = spec.get("required_contract_ids")
    if raw_required_contracts is not None:
        if not isinstance(raw_required_contracts, list) or any(
            not isinstance(item, str) or item not in CANONICAL_CONTRACT_IDS
            for item in raw_required_contracts
        ):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_required_contract_ids",
                "required_contract_ids",
                "required_contract_ids must be a list of canonical capability contract IDs.",
            )
        else:
            required_contracts = list(dict.fromkeys(raw_required_contracts))
            missing_contracts = sorted(set(ENFORCED_CONTRACT_IDS) - set(required_contracts))
            if missing_contracts:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "required_contracts_missing",
                    "required_contract_ids",
                    "Missing enforced contracts: " + ", ".join(missing_contracts) + ".",
                )
            unsupported = sorted(set(required_contracts) - set(ENFORCED_CONTRACT_IDS))
            if unsupported:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "unsupported_required_contract",
                    "required_contract_ids",
                    "Only G1/G4/G5 postcondition contracts may be required: "
                    + ", ".join(unsupported)
                    + ".",
                )
    context["required_contract_ids"] = required_contracts
    data_state = spec.get("data_state")
    if not isinstance(data_state, str) or data_state not in {
        "real_workflow_pilot",
        "synthetic_contract_test",
    }:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_data_state",
            "data_state",
            "data_state must be 'real_workflow_pilot' or 'synthetic_contract_test'.",
        )
    else:
        context["data_state"] = data_state
    execution_mode = spec.get("execution_mode")
    if not isinstance(execution_mode, str) or execution_mode not in EXECUTION_MODES:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_execution_mode",
            "execution_mode",
            "execution_mode must be 'host' or 'container'.",
        )
    else:
        context["execution_mode"] = execution_mode
        context["execution_environment"] = (
            "host_subprocess" if execution_mode == "host" else "container_runtime"
        )
    if context["data_state"] == "real_workflow_pilot" and context["execution_mode"] == "host":
        _add_blocker(
            blockers,
            "P1a-G1",
            "container_enforcement_required",
            "execution_mode",
            "real_workflow_pilot requires container execution; host is synthetic-only.",
        )
    if spec.get("profile") != "short_read_single":
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_profile",
            "profile",
            "profile must equal 'short_read_single'.",
        )
    else:
        context["profile"] = spec["profile"]
    accession = spec.get("sample_accession")
    if _is_placeholder(accession):
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_accession",
            "sample_accession",
            "A non-placeholder sample accession is required.",
        )
    else:
        context["sample_accession"] = accession.strip()
    license_value = spec.get("data_license")
    if _is_placeholder(license_value):
        _add_blocker(
            blockers,
            "P1a-G0",
            "missing_license",
            "data_license",
            "A real data license is required.",
        )
    else:
        context["data_license"] = license_value.strip()
    parameters = spec.get("parameters")
    if not isinstance(parameters, dict) or not parameters:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_parameters",
            "parameters",
            "parameters must be a non-empty object.",
        )
    else:
        context["parameters"] = parameters

    normalization = spec.get("normalization")
    if not isinstance(normalization, dict) or "text" not in normalization:
        _add_blocker(
            blockers,
            "P1a-G0",
            "invalid_normalization",
            "normalization",
            "normalization must be an object containing a text operation list.",
        )
    else:
        context["normalization"] = {
            "text": _normalize_text_operations(
                normalization["text"], "normalization.text", blockers
            )
        }
    context["tolerances"] = _normalize_tolerances(spec.get("tolerances"), blockers)

    acceptance = spec.get("acceptance")
    acceptance_defaults = {
        "output_comparison": "all_declared_outputs",
        "negative_controls": "all_nonzero",
        "tolerances_locked": True,
    }
    if not isinstance(acceptance, dict):
        _add_blocker(
            blockers, "P1a-G0", "invalid_acceptance", "acceptance", "acceptance must be an object."
        )
    else:
        for key, expected in acceptance_defaults.items():
            if acceptance.get(key) != expected:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_acceptance",
                    f"acceptance.{key}",
                    f"acceptance.{key} must equal {expected!r}.",
                )
        if acceptance.get("allow_partial", False) is not False:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_acceptance",
                "acceptance.allow_partial",
                "Partial acceptance is not supported.",
            )
        context["acceptance"] = acceptance

    raw_inputs = spec.get("inputs")
    input_records: list[dict[str, Any]] = []
    if not isinstance(raw_inputs, list):
        _add_blocker(blockers, "P1a-G0", "invalid_inputs", "inputs", "inputs must be a list.")
        raw_inputs = []
    for index, raw in enumerate(raw_inputs):
        label = f"inputs[{index}]"
        if not isinstance(raw, dict):
            _add_blocker(
                blockers, "P1a-G0", "invalid_input", label, "Each input must be an object."
            )
            continue
        path_value = raw.get("path")
        role = raw.get("role")
        declared_hash = raw.get("sha256")
        if not _nonempty_string(path_value):
            _add_blocker(blockers, "P1a-G0", "invalid_input_path", label, "Input path is required.")
            continue
        if not _nonempty_string(role):
            _add_blocker(blockers, "P1a-G0", "invalid_input_role", label, "Input role is required.")
            continue
        if not _is_sha256(declared_hash):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_checksum",
                label,
                "Input SHA256 is missing or malformed.",
            )
            continue
        resolved = _resolve_path(path_value, base)
        record = {
            "path": str(resolved),
            "resolved_path": resolved,
            "sha256": declared_hash.casefold(),
            "role": role.strip(),
            "present": False,
            "bytes": None,
            "actual_sha256": None,
        }
        if not resolved.is_file():
            _add_blocker(
                blockers,
                "P1a-G1",
                "missing_input",
                label,
                f"Input file does not exist: {resolved}.",
            )
        else:
            record["present"] = True
            record["bytes"] = resolved.stat().st_size
            if record["bytes"] == 0:
                _add_blocker(
                    blockers, "P1a-G1", "empty_input", label, f"Input file is empty: {resolved}."
                )
            try:
                record["actual_sha256"] = _sha256_file(resolved)
            except OSError as exc:
                _add_blocker(blockers, "P1a-G1", "input_read_failed", label, str(exc))
            if record["actual_sha256"] is not None and record["actual_sha256"] != record["sha256"]:
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "input_checksum_mismatch",
                    label,
                    f"Input checksum does not match the preregistration: {resolved}.",
                )
        input_records.append(record)
    context["inputs"] = input_records
    if len(input_records) != 2:
        _add_blocker(
            blockers,
            "P1a-G1",
            "invalid_pairing_input_count",
            "inputs",
            "paired_end requires exactly two inputs.",
        )
    input_roles = [record["role"].upper() for record in input_records]
    if sorted(input_roles) != ["R1", "R2"]:
        _add_blocker(
            blockers,
            "P1a-G1",
            "invalid_pairing_roles",
            "inputs",
            "paired_end requires exactly one R1 input and one R2 input.",
        )
    input_paths = [record["path"] for record in input_records]
    if len(input_paths) != len(set(input_paths)):
        _add_blocker(
            blockers, "P1a-G0", "duplicate_input_path", "inputs", "Input paths must be unique."
        )
    actual_hashes = [record["actual_sha256"] for record in input_records if record["actual_sha256"]]
    if len(actual_hashes) != len(set(actual_hashes)):
        _add_blocker(
            blockers,
            "P1a-G1",
            "duplicate_input_contents",
            "inputs",
            "Input files must have distinct content hashes.",
        )

    pairing = spec.get("pairing")
    pairing_context: dict[str, Any] = {"full_pairing_checked": False}
    if not isinstance(pairing, dict):
        _add_blocker(blockers, "P1a-G0", "invalid_pairing", "pairing", "pairing must be an object.")
    else:
        pairing_context.update(pairing)
        pairing_context["full_pairing_checked"] = False
        if pairing.get("layout") != "paired_end":
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_pairing",
                "pairing.layout",
                "Only paired_end layout is supported.",
            )
        if pairing.get("sample_accession") != context["sample_accession"]:
            _add_blocker(
                blockers,
                "P1a-G0",
                "pairing_accession_mismatch",
                "pairing.sample_accession",
                "Pairing sample_accession must match the top-level accession.",
            )
        pairing_method = pairing.get("method")
        if not isinstance(pairing_method, str) or pairing_method not in {
            "fastq_header_ids",
            "full_fastq_records",
        }:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_pairing",
                "pairing.method",
                "pairing.method must be 'fastq_header_ids' or 'full_fastq_records'.",
            )
        r1_role = pairing.get("r1_role", "R1")
        r2_role = pairing.get("r2_role", "R2")
        if r1_role != "R1" or r2_role != "R2":
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_pairing",
                "pairing.roles",
                "paired_end requires r1_role='R1' and r2_role='R2'.",
            )
        r1 = next((record for record in input_records if record["role"].upper() == "R1"), None)
        r2 = next((record for record in input_records if record["role"].upper() == "R2"), None)
        if r1 is None or r2 is None:
            _add_blocker(
                blockers,
                "P1a-G1",
                "pairing_roles_missing",
                "pairing",
                f"Inputs with roles {r1_role!r} and {r2_role!r} are required.",
            )
        elif r1["present"] and r2["present"]:
            try:
                pairing_context.update(
                    _validate_fastq_pair(r1["resolved_path"], r2["resolved_path"])
                )
            except (OSError, UnicodeError, ValueError, EOFError, gzip.BadGzipFile) as exc:
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "pairing_validation_failed",
                    "pairing",
                    f"Could not validate every FASTQ pair: {exc}",
                )
    context["pairing"] = pairing_context

    container = spec.get("container")
    if context["execution_mode"] == "container":
        if not isinstance(container, dict):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_container",
                "container",
                "container must be an object for container execution.",
            )
        else:
            runtime = container.get("runtime")
            digest = container.get("image_digest")
            image = container.get("image")
            if _is_placeholder(runtime):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "missing_container_runtime",
                    "container.runtime",
                    "A runtime is required.",
                )
            elif runtime.strip() not in CONTAINER_RUNTIMES:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "unsupported_container_runtime",
                    "container.runtime",
                    "runtime must be docker, podman, singularity or apptainer.",
                )
            else:
                context["container"]["runtime"] = runtime.strip()
                context["container"]["enforced"] = True
            if not isinstance(digest, str) or CONTAINER_DIGEST_RE.fullmatch(digest) is None:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_container_digest",
                    "container.image_digest",
                    "container.image_digest must be sha256 followed by 64 hexadecimal characters.",
                )
            elif len(set(digest.removeprefix("sha256:").casefold())) == 1:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "placeholder_container_digest",
                    "container.image_digest",
                    "A repeated-character container digest is a placeholder.",
                )
            else:
                context["container"]["image_digest"] = digest.casefold()
            if image is None:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "missing_container_image",
                    "container.image",
                    "A digest-pinned container image reference is required.",
                )
            elif _is_placeholder(image):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_container_image",
                    "container.image",
                    "container.image must be a non-placeholder image reference when supplied.",
                )
            else:
                context["container"]["image"] = image.strip()
                declared_digest = context["container"]["image_digest"]
                if declared_digest is not None and not context["container"][
                    "image"
                ].casefold().endswith("@" + declared_digest):
                    _add_blocker(
                        blockers,
                        "P1a-G0",
                        "container_image_digest_mismatch",
                        "container.image",
                        "container.image must include the exact declared @sha256 digest.",
                    )
            resolved_runtime = (
                shutil.which(context["container"]["runtime"])
                if context["container"]["runtime"] is not None
                else None
            )
            context["container"]["resolved_runtime"] = resolved_runtime
            if context["container"]["runtime"] is not None and resolved_runtime is None:
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "container_runtime_unavailable",
                    "container.runtime",
                    f"Container runtime is unavailable: {context['container']['runtime']}.",
                )
    elif isinstance(container, dict):
        context["container"].update(
            {
                "runtime": container.get("runtime"),
                "image": container.get("image"),
                "image_digest": container.get("image_digest"),
                "enforced": False,
            }
        )

    raw_tools = spec.get("tools")
    tool_records: list[dict[str, Any]] = []
    if not isinstance(raw_tools, list):
        _add_blocker(blockers, "P1a-G0", "invalid_tools", "tools", "tools must be a list.")
        raw_tools = []
    for index, raw in enumerate(raw_tools):
        label = f"tools[{index}]"
        if not isinstance(raw, dict):
            _add_blocker(blockers, "P1a-G0", "invalid_tool", label, "Each tool must be an object.")
            continue
        name = raw.get("name")
        path_value = raw.get("path")
        declared_hash = raw.get("sha256")
        version = raw.get("version")
        if not _nonempty_string(name) or not _nonempty_string(path_value):
            _add_blocker(
                blockers, "P1a-G0", "invalid_tool", label, "Tool name and path are required."
            )
            continue
        if not _is_sha256(declared_hash):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_checksum",
                label,
                "Tool SHA256 is missing or malformed.",
            )
            continue
        if _is_placeholder(version):
            _add_blocker(
                blockers, "P1a-G0", "missing_tool_version", label, "Tool version is required."
            )
            continue
        resolved = _resolve_path(path_value, base)
        record = {
            "name": name.strip(),
            "path": str(resolved),
            "resolved_path": resolved,
            "sha256": declared_hash.casefold(),
            "version": version.strip(),
            "present": False,
            "bytes": None,
            "actual_sha256": None,
        }
        if not resolved.is_file():
            _add_blocker(
                blockers, "P1a-G1", "missing_tool", label, f"Tool file does not exist: {resolved}."
            )
        else:
            record["present"] = True
            record["bytes"] = resolved.stat().st_size
            if record["bytes"] == 0:
                _add_blocker(
                    blockers, "P1a-G1", "empty_tool", label, f"Tool file is empty: {resolved}."
                )
            if (
                os.name != "nt"
                and record["name"] in REQUIRED_TOOLS
                and not os.access(resolved, os.X_OK)
            ):
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "tool_not_executable",
                    label,
                    f"Tool is not executable: {resolved}.",
                )
            try:
                record["actual_sha256"] = _sha256_file(resolved)
            except OSError as exc:
                _add_blocker(blockers, "P1a-G1", "tool_read_failed", label, str(exc))
            if record["actual_sha256"] is not None and record["actual_sha256"] != record["sha256"]:
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "tool_checksum_mismatch",
                    label,
                    f"Tool checksum does not match the preregistration: {resolved}.",
                )
        tool_records.append(record)
    context["tools"] = tool_records
    tool_names = [record["name"] for record in tool_records]
    if len(tool_names) != len(set(tool_names)):
        _add_blocker(
            blockers, "P1a-G0", "duplicate_tool_name", "tools", "Tool names must be unique."
        )
    missing_tools = sorted(set(REQUIRED_TOOLS) - set(tool_names))
    if missing_tools:
        _add_blocker(
            blockers,
            "P1a-G1",
            "required_tools_missing",
            "tools",
            f"Missing required tools: {', '.join(missing_tools)}.",
        )

    raw_databases = spec.get("databases")
    database_records: list[dict[str, Any]] = []
    if not isinstance(raw_databases, list):
        _add_blocker(
            blockers, "P1a-G0", "invalid_databases", "databases", "databases must be a list."
        )
        raw_databases = []
    for index, raw in enumerate(raw_databases):
        label = f"databases[{index}]"
        if not isinstance(raw, dict):
            _add_blocker(
                blockers, "P1a-G0", "invalid_database", label, "Each database must be an object."
            )
            continue
        name = raw.get("name")
        path_value = raw.get("path")
        declared_hash = raw.get("sha256")
        version = raw.get("version")
        structure_check = raw.get("structure_check")
        if not _nonempty_string(name) or not _nonempty_string(path_value):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_database",
                label,
                "Database name and path are required.",
            )
            continue
        if not _is_sha256(declared_hash):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_checksum",
                label,
                "Database SHA256 is missing or malformed.",
            )
            continue
        if _is_placeholder(version):
            _add_blocker(
                blockers,
                "P1a-G0",
                "missing_database_version",
                label,
                "Database version is required.",
            )
        if not _valid_structure_declaration(structure_check):
            _add_blocker(
                blockers,
                "P1a-G0",
                "missing_database_structure_check",
                label,
                "Database structure_check must declare required files and optional directories.",
            )
        resolved = _resolve_path(path_value, base)
        record = {
            "name": name.strip(),
            "path": str(resolved),
            "resolved_path": resolved,
            "sha256": declared_hash.casefold(),
            "version": version.strip() if isinstance(version, str) else None,
            "structure_check": {
                "declared": structure_check,
                "status": "not_run",
                "method": None,
            },
            "present": False,
            "bytes": None,
            "actual_sha256": None,
            "hash_algorithm": None,
        }
        if not resolved.exists():
            _add_blocker(
                blockers,
                "P1a-G1",
                "missing_database",
                label,
                f"Database path does not exist: {resolved}.",
            )
        elif not resolved.is_file() and not resolved.is_dir():
            _add_blocker(
                blockers,
                "P1a-G1",
                "invalid_database_path",
                label,
                f"Database path must be a file or directory: {resolved}.",
            )
        else:
            record["present"] = True
            if resolved.is_dir():
                record["bytes"] = sum(
                    item.stat().st_size for item in resolved.rglob("*") if item.is_file()
                )
                if not any(resolved.iterdir()):
                    _add_blocker(
                        blockers,
                        "P1a-G1",
                        "empty_database",
                        label,
                        f"Database directory is empty: {resolved}.",
                    )
            else:
                record["bytes"] = resolved.stat().st_size
                if record["bytes"] == 0:
                    _add_blocker(
                        blockers,
                        "P1a-G1",
                        "empty_database",
                        label,
                        f"Database file is empty: {resolved}.",
                    )
            try:
                record["actual_sha256"], record["hash_algorithm"] = _sha256_database(resolved)
            except (OSError, ValueError) as exc:
                _add_blocker(blockers, "P1a-G1", "database_hash_failed", label, str(exc))
            if record["actual_sha256"] is not None and record["actual_sha256"] != record["sha256"]:
                _add_blocker(
                    blockers,
                    "P1a-G1",
                    "database_checksum_mismatch",
                    label,
                    f"Database checksum does not match the preregistration: {resolved}.",
                )
            if _valid_structure_declaration(structure_check):
                try:
                    check = _check_database_structure(resolved, structure_check)
                    record["structure_check"].update(check)
                    if check["status"] != "passed":
                        _add_blocker(
                            blockers,
                            "P1a-G1",
                            "database_structure_check_failed",
                            label,
                            "Database structure check failed: " + "; ".join(check["errors"]),
                        )
                except (OSError, ValueError) as exc:
                    record["structure_check"].update(
                        {
                            "status": "failed",
                            "method": "filesystem_structure_v1",
                            "checked_at": _utc_now(),
                            "checked_entries": [],
                            "error": str(exc),
                        }
                    )
                    _add_blocker(
                        blockers,
                        "P1a-G1",
                        "database_structure_check_failed",
                        label,
                        f"Database structure check failed: {exc}",
                    )
        if record["structure_check"]["status"] == "not_run":
            _add_blocker(
                blockers,
                "P1a-G1",
                "database_structure_check_not_run",
                label,
                "Database structure check was not executed.",
            )
        database_records.append(record)
    context["databases"] = database_records
    database_names = [record["name"] for record in database_records]
    if len(database_names) != len(set(database_names)):
        _add_blocker(
            blockers,
            "P1a-G0",
            "duplicate_database_name",
            "databases",
            "Database names must be unique.",
        )
    missing_databases = sorted(set(REQUIRED_DATABASES) - set(database_names))
    if missing_databases:
        _add_blocker(
            blockers,
            "P1a-G1",
            "required_databases_missing",
            "databases",
            f"Missing required databases: {', '.join(missing_databases)}.",
        )

    raw_paths = spec.get("paths")
    if not isinstance(raw_paths, dict):
        _add_blocker(blockers, "P1a-G0", "invalid_paths", "paths", "paths must be an object.")
        raw_paths = {}
    for kind in PATH_KINDS:
        label = f"paths.{kind}"
        raw_path = raw_paths.get(kind)
        if not isinstance(raw_path, dict):
            _add_blocker(
                blockers, "P1a-G0", "missing_path", label, f"Required path is missing: {kind}."
            )
            continue
        argv, _ = _parse_argv(raw_path.get("argv"), label, blockers)
        effective_argv: list[str] = []
        if argv:
            executable = _resolve_executable(argv[0], tool_records, base)
            if executable is None:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "undeclared_executable",
                    f"{label}.argv[0]",
                    "argv[0] must resolve to a tool declared with a matching SHA256.",
                )
            else:
                effective_argv = [str(executable), *argv[1:]]
        timeout = raw_path.get("timeout_seconds", 3600.0)
        if not _positive_timeout(timeout):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_timeout",
                f"{label}.timeout_seconds",
                "timeout_seconds must be a finite positive number.",
            )
            timeout = 3600.0
        path_context: dict[str, Any] = {
            "argv": effective_argv,
            "declared_argv": argv,
            "timeout_seconds": float(timeout),
            "outputs": _parse_outputs(
                raw_path.get("outputs"), label, blockers, context["normalization"]["text"]
            ),
        }
        if kind == "independent_baseline":
            path_context["implementation"] = _parse_baseline_implementation(
                raw_path.get("implementation"), blockers
            )
            path_context["stage_graph_equivalence"] = "not_proven_by_harness"
        context["paths"][kind] = path_context
    if all(kind in context["paths"] for kind in PATH_KINDS):
        baseline = context["paths"]["independent_baseline"]
        if not baseline["argv"]:
            _add_blocker(
                blockers,
                "P1a-G1",
                "missing_baseline",
                "paths.independent_baseline",
                "An independent baseline is required.",
            )
        elif any(_is_placeholder(item) for item in baseline["argv"]):
            _add_blocker(
                blockers,
                "P1a-G1",
                "placeholder_baseline",
                "paths.independent_baseline.argv",
                "Independent baseline argv must not contain placeholders.",
            )
        elif any(
            baseline["argv"] == context["paths"][kind]["argv"]
            for kind in ("direct_cli", "thetaverse_adapter")
        ):
            _add_blocker(
                blockers,
                "P1a-G1",
                "baseline_not_independent",
                "paths.independent_baseline.argv",
                "Independent baseline argv must differ from direct and adapter argv.",
            )
        output_sets = {
            kind: {
                output["name"]: _comparison_signature(output)
                for output in context["paths"][kind]["outputs"]
            }
            for kind in PATH_KINDS
        }
        expected_names = set(output_sets["direct_cli"])
        for kind in PATH_KINDS[1:]:
            if set(output_sets[kind]) != expected_names:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "output_set_mismatch",
                    f"paths.{kind}.outputs",
                    "All three paths must declare the same logical output names.",
                )
            elif output_sets[kind] != output_sets["direct_cli"]:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "comparison_declaration_mismatch",
                    f"paths.{kind}.outputs",
                    "Comparison, unit, schema and table declarations must match across all paths.",
                )

    raw_controls = spec.get("negative_controls")
    if not isinstance(raw_controls, list) or not raw_controls:
        _add_blocker(
            blockers,
            "P1a-G0",
            "missing_negative_controls",
            "negative_controls",
            "At least one negative control is required.",
        )
        raw_controls = []
    control_records: list[dict[str, Any]] = []
    for index, raw in enumerate(raw_controls):
        label = f"negative_controls[{index}]"
        if not isinstance(raw, dict):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_negative_control",
                label,
                "Each control must be an object.",
            )
            continue
        name = raw.get("name")
        if not _nonempty_string(name):
            _add_blocker(
                blockers, "P1a-G0", "invalid_negative_control", label, "Control name is required."
            )
            continue
        name = name.strip()
        kind = raw.get("kind", raw.get("type", "command"))
        if not isinstance(kind, str) or kind not in {"command", "harness"}:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_negative_control",
                label,
                "Negative control kind must be 'command' or 'harness'.",
            )
            continue
        expected_reason = raw.get("expected_reason")
        if not _nonempty_string(expected_reason) or _is_placeholder(expected_reason):
            _add_blocker(
                blockers,
                "P1a-G0",
                "missing_expected_reason",
                label,
                "Negative controls must declare a non-placeholder expected_reason.",
            )
            continue
        if name in {"tamper-resume", "corrupt-bundle"}:
            if kind != "harness":
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_negative_control",
                    label,
                    f"{name} must be a harness control.",
                )
                continue
            control_records.append(
                {
                    "name": name,
                    "kind": "harness",
                    "expected_reason": expected_reason.strip(),
                }
            )
            continue
        if kind != "command":
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_negative_control",
                label,
                f"{name} must be a command control.",
            )
            continue
        if raw.get("expected_nonzero") is not True:
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_negative_control",
                label,
                "Negative controls must declare expected_nonzero=true.",
            )
        argv, _ = _parse_argv(raw.get("argv"), label, blockers)
        effective_argv: list[str] = []
        if argv:
            executable = _resolve_executable(argv[0], tool_records, base)
            if executable is None:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "undeclared_executable",
                    f"{label}.argv[0]",
                    "argv[0] must resolve to a declared tool with a matching SHA256.",
                )
            else:
                effective_argv = [str(executable), *argv[1:]]
        timeout = raw.get("timeout_seconds", 300.0)
        if not _positive_timeout(timeout):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_timeout",
                f"{label}.timeout_seconds",
                "timeout_seconds must be a finite positive number.",
            )
            timeout = 300.0
        control_records.append(
            {
                "name": name,
                "kind": "command",
                "argv": effective_argv,
                "declared_argv": argv,
                "expected_nonzero": True,
                "expected_reason": expected_reason.strip(),
                "timeout_seconds": float(timeout),
            }
        )
    context["negative_controls"] = control_records
    control_names = [record["name"] for record in control_records]
    if len(control_names) != len(set(control_names)):
        _add_blocker(
            blockers,
            "P1a-G0",
            "duplicate_negative_control",
            "negative_controls",
            "Control names must be unique.",
        )
    missing_controls = sorted(set(REQUIRED_CONTROL_NAMES) - set(control_names))
    if missing_controls:
        _add_blocker(
            blockers,
            "P1a-G0",
            "required_negative_controls_missing",
            "negative_controls",
            "Missing required negative controls: " + ", ".join(missing_controls) + ".",
        )

    if "project_bundle" in spec:
        bundle = spec["project_bundle"]
        if not isinstance(bundle, dict):
            _add_blocker(
                blockers,
                "P1a-G0",
                "invalid_project_bundle",
                "project_bundle",
                "project_bundle must be an object when supplied.",
            )
        else:
            relative = _safe_relative_output(bundle.get("path"))
            if relative is None:
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "unsafe_project_bundle_path",
                    "project_bundle.path",
                    "project_bundle.path must be a safe path relative to the output directory.",
                )
            if not isinstance(bundle.get("self_contained"), bool):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_project_bundle",
                    "project_bundle.self_contained",
                    "project_bundle.self_contained must be an explicit boolean.",
                )
            manifest_hash = bundle.get("manifest_sha256")
            if manifest_hash is not None and not _is_sha256(manifest_hash):
                _add_blocker(
                    blockers,
                    "P1a-G0",
                    "invalid_checksum",
                    "project_bundle.manifest_sha256",
                    "project_bundle.manifest_sha256 must be a 64-character hexadecimal SHA256.",
                )
            if relative is not None and isinstance(bundle.get("self_contained"), bool):
                context["project_bundle"] = {
                    "path": relative,
                    "self_contained": bundle["self_contained"],
                    "manifest_sha256": manifest_hash.casefold()
                    if isinstance(manifest_hash, str)
                    else None,
                }

    context["quality_table"] = _parse_quality_table(
        spec.get("quality_table"), "mag.qc" in required_contracts, blockers
    )

    identity = {
        "spec_sha256": spec_hash,
        "data_state": context["data_state"],
        "execution_mode": context["execution_mode"],
        "execution_environment": context["execution_environment"],
        "required_contract_ids": context["required_contract_ids"],
        "inputs": [
            {"role": record["role"], "path": record["path"], "sha256": record["actual_sha256"]}
            for record in input_records
        ],
        "tools": [
            {"name": record["name"], "path": record["path"], "sha256": record["actual_sha256"]}
            for record in tool_records
        ],
        "databases": [
            {
                "name": record["name"],
                "path": record["path"],
                "sha256": record["actual_sha256"],
                "hash_algorithm": record["hash_algorithm"],
            }
            for record in database_records
        ],
        "container": {key: value for key, value in context["container"].items() if key != "probe"},
    }
    pairing_error_codes = {
        "invalid_pairing",
        "invalid_pairing_input_count",
        "invalid_pairing_roles",
        "pairing_accession_mismatch",
        "pairing_roles_missing",
        "pairing_validation_failed",
    }
    pairing_valid = pairing_context["full_pairing_checked"] and not any(
        blocker["code"] in pairing_error_codes for blocker in blockers
    )
    input_hashes_valid = (
        len(input_records) == 2
        and all(
            record["present"]
            and record["actual_sha256"] is not None
            and record["actual_sha256"] == record["sha256"]
            for record in input_records
        )
        and len({record["actual_sha256"] for record in input_records}) == 2
    )
    contract_state = {
        **context,
        "spec_sha256": spec_hash,
        "identity": identity,
        "inputs": [
            {
                "path": record["path"],
                "resolved_path": record["resolved_path"],
                "sha256": record["actual_sha256"],
                "size_bytes": record["bytes"],
                "role": record["role"],
            }
            for record in input_records
        ],
        "data_license": context["data_license"],
        "pairing_valid": pairing_valid,
        "pairing_report": {**pairing_context, "pairing_valid": pairing_valid},
        "input_hashes_valid": input_hashes_valid,
    }
    for contract_id_value in context["required_contract_ids"]:
        if contract_id_value != "mag.validate_inputs":
            if contract_id_value not in POSTCONDITION_GATES:
                context["capability_enforcement"][contract_id_value] = {
                    "enforcement_status": "failed",
                    "gate": "P1a-G0",
                    "errors": ["required contract has no harness enforcement stage"],
                }
                continue
            context["capability_enforcement"][contract_id_value] = {
                "enforcement_status": "pending_postcondition",
                "gate": POSTCONDITION_GATES[contract_id_value],
                "errors": [],
            }
            continue
        errors = _capability_errors(contract_id_value, contract_state)
        context["capability_enforcement"][contract_id_value] = {
            "enforcement_status": "passed" if not errors else "failed",
            "gate": "P1a-G1",
            "errors": errors,
        }
        if errors:
            _add_blocker(
                blockers,
                "P1a-G1",
                "capability_contract_failed",
                contract_id_value,
                "; ".join(errors),
            )
    g0_pass = not any(blocker["gate"] == "P1a-G0" for blocker in blockers)
    g1_pass = g0_pass and not any(blocker["gate"] == "P1a-G1" for blocker in blockers)
    return {
        "spec_hash": spec_hash,
        "context": context,
        "identity": identity,
        "blockers": blockers,
        "ready": g1_pass,
    }


def _gate(status: str, details: Any = None) -> dict[str, Any]:
    return {"status": status, "details": details}


def _refresh_capability_summary(report: dict[str, Any]) -> None:
    statuses = report["capability_contract"]["required_contracts"]
    if any(item["enforcement_status"] == "failed" for item in statuses.values()):
        status = "failed"
    elif any(item["enforcement_status"] == "pending_postcondition" for item in statuses.values()):
        status = "pending_postconditions"
    elif statuses:
        status = "passed"
    else:
        status = "declared_only"
    if (
        not report["capability_contract"]["required_contract_ids"]
        and not report["capability_contract"]["contract_ids"]
    ):
        status = "not_declared"
    report["capability_contract"]["enforcement_status"] = status
    report["capability_contract"]["postconditions_pending"] = [
        contract_id
        for contract_id, item in statuses.items()
        if item["enforcement_status"] == "pending_postcondition"
    ]
    for declaration in report["capability_contract"]["declared_contracts"]:
        contract_id = declaration["contract_id"]
        if contract_id in statuses:
            declaration["enforcement_status"] = statuses[contract_id]["enforcement_status"]


def _base_report(
    validation: dict[str, Any], spec_path: Path, *, synthetic_contract_test: bool
) -> dict[str, Any]:
    context = validation["context"]
    blockers = validation["blockers"]
    ready = validation["ready"]
    gates = {
        "P1a-G0": _gate(
            "pass" if not any(item["gate"] == "P1a-G0" for item in blockers) else "fail",
            "preregistration schema and declarations",
        ),
        "P1a-G1": _gate(
            "pass" if ready else "fail",
            "input, pairing, tool, database, container, contract and baseline inventory",
        ),
        "P1a-G2": _gate("not_run", "explicit execution authorization"),
        "P1a-G3": _gate("not_run", "three positive paths exit zero"),
        "P1a-G4": _gate("not_run", "declared outputs registered, checksums verified and compared"),
        "P1a-G5": _gate("not_run", "project bundle reload and artifact integrity"),
        "P1a-G6": _gate("not_run", "negative controls exit non-zero"),
        "P1a-G7": _gate("pass", "evidence boundary recorded; e4_closed=false"),
    }
    contract_enforcement = {
        row["id"]: row.get("enforcement_status", "declared_only") for row in capability_contracts()
    }
    required_statuses = context["capability_enforcement"]
    if any(item["enforcement_status"] == "failed" for item in required_statuses.values()):
        enforcement_status = "failed"
    elif any(
        item["enforcement_status"] == "pending_postcondition" for item in required_statuses.values()
    ):
        enforcement_status = "pending_postconditions"
    elif required_statuses:
        enforcement_status = "passed"
    else:
        enforcement_status = "declared_only"
    return {
        "schema": REPORT_SCHEMA,
        "pilot_schema": SCHEMA,
        "run_id": context["run_id"],
        "capability_contract": {
            "contract_id": context["contract_id"],
            "contract_ids": context["contract_ids"],
            "required_contract_ids": context["required_contract_ids"],
            "declared_contracts": [
                {
                    "contract_id": contract_id_value,
                    "enforcement_status": required_statuses.get(
                        contract_id_value,
                        {
                            "enforcement_status": contract_enforcement.get(
                                contract_id_value, "declared_only"
                            )
                        },
                    )["enforcement_status"],
                }
                for contract_id_value in context["contract_ids"]
            ],
            "required_contracts": context["capability_enforcement"],
            "enforcement_status": (
                "not_declared"
                if not context["required_contract_ids"] and not context["contract_ids"]
                else enforcement_status
            ),
            "status": (
                "declared"
                if context["contract_ids"] or context["required_contract_ids"]
                else "not_declared"
            ),
            "canonical_ids": list(CANONICAL_CONTRACT_IDS),
            "execution_evidence": "not_assessed",
            "gate_passed": (
                None
                if not context["required_contract_ids"]
                else required_statuses.get("mag.validate_inputs", {}).get("enforcement_status")
                == "passed"
            ),
            "postconditions_pending": [
                contract_id
                for contract_id, item in required_statuses.items()
                if item["enforcement_status"] == "pending_postcondition"
            ],
            "note": (
                "Declared-only contract IDs are metadata; G1 enforces mag.validate_inputs and "
                "G4/G5 enforce the declared postconditions."
            ),
        },
        "status": "inventory_complete" if ready else "blocked",
        "created_at": _utc_now(),
        "finished_at": None,
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
            "python": platform.python_version(),
            "executable": sys.executable,
        },
        "spec": {"path": str(spec_path), "sha256": validation["spec_hash"]},
        "data_state": context["data_state"],
        "execution_mode": context["execution_mode"],
        "profile": context["profile"],
        "sample_accession": context["sample_accession"],
        "data_license": context["data_license"],
        "parameters": context["parameters"],
        "inputs": [_public_record(record) for record in context["inputs"]],
        "pairing": context["pairing"],
        "quality_table": context["quality_table"],
        "quality_table_check": {
            "status": "pending" if "mag.qc" in context["required_contract_ids"] else "not_required",
            "passed": None,
            "canonical_contract_id": "mag.qc",
        },
        "container": context["container"],
        "tools": [_public_record(record) for record in context["tools"]],
        "databases": [_public_record(record) for record in context["databases"]],
        "paths": context["paths"],
        "normalization": context["normalization"],
        "tolerances": context["tolerances"],
        "acceptance": context["acceptance"],
        "negative_controls": context["negative_controls"],
        "project_bundle": context["project_bundle"],
        "project_bundle_check": {
            "status": "declared" if context["project_bundle"] is not None else "not_declared",
            "canonical_contract_id": "mag.bundle",
            "passed": None,
            "details": "P1a-G5 requires a declared self-contained bundle; declaration alone is not integrity evidence.",
        },
        "gates": gates,
        "identity": validation["identity"],
        "pass_scope": "inventory_gates_only" if ready else None,
        "evidence_level": "inventory_only" if ready else "none",
        "execution_authorized": False,
        "scientific_evidence": False,
        "synthetic_contract_test": synthetic_contract_test,
        "effective_data_state": "synthetic_contract_test"
        if synthetic_contract_test
        else context["data_state"],
        "e4_closed": False,
        "biological_validation": False,
        "execution_environment": context["execution_environment"],
        "blockers": blockers,
        "execution": {"paths": {}, "negative_controls": {}},
        "protected_integrity_checks": [],
        "raw_logs": [],
        "output_inventory": {},
        "output_registration": {
            "disk_usage_bytes": None,
            "disk_usage_status": "unavailable",
            "peak_rss_bytes": None,
            "peak_rss_status": "unavailable",
        },
        "comparison": [],
        "failure_class": None,
        "failure_classes": [],
        "limits": LIMITS,
    }


def _public_record(record: dict[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in record.items() if key != "resolved_path"}


def _artifact(path: Path) -> dict[str, Any]:
    return {
        "path": str(path),
        "present": path.is_file(),
        "bytes": path.stat().st_size if path.is_file() else None,
        "sha256": _sha256_file(path) if path.is_file() else None,
    }


def _render_blockers_tsv(blockers: list[dict[str, str]]) -> str:
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(("gate", "code", "subject", "message"))
    writer.writerows(
        (item["gate"], item["code"], item["subject"], item["message"]) for item in blockers
    )
    return stream.getvalue()


def _protected_paths(validation: dict[str, Any], spec_path: Path) -> tuple[Path, ...]:
    context = validation["context"]
    paths = [spec_path]
    paths.extend(record["resolved_path"] for record in context["inputs"])
    paths.extend(record["resolved_path"] for record in context["tools"])
    paths.extend(record["resolved_path"] for record in context["databases"])
    return tuple(dict.fromkeys(paths))


def _protected_integrity_check(
    validation: dict[str, Any], spec_path: Path, *, stage: str
) -> dict[str, Any]:
    identity = validation["identity"]
    records: list[dict[str, Any]] = []

    def observe(kind: str, name: str, path: Path, expected: str | None, algorithm: str) -> None:
        record: dict[str, Any] = {
            "kind": kind,
            "name": name,
            "path": str(path),
            "expected_sha256": expected,
            "hash_algorithm": algorithm,
            "actual_sha256": None,
            "status": "failed",
        }
        try:
            if algorithm == "directory_tree_sha256_v1":
                if not path.is_dir() or path.is_symlink():
                    raise ValueError("protected database directory is missing or unsafe")
                actual, observed_algorithm = _sha256_database(path)
            else:
                if not path.is_file() or path.is_symlink():
                    raise ValueError("protected file is missing or unsafe")
                actual, observed_algorithm = _sha256_file(path), "file_sha256"
            record["actual_sha256"] = actual
            record["hash_algorithm"] = observed_algorithm
            if expected is None or actual != expected:
                record["error"] = "protected content checksum changed"
            else:
                record["status"] = "passed"
        except (OSError, ValueError) as exc:
            record["error"] = str(exc)
        records.append(record)

    observe("specification", "spec", spec_path, identity.get("spec_sha256"), "file_sha256")
    for kind, key in (("input", "inputs"), ("tool", "tools")):
        for expected in identity.get(key, []):
            observe(
                kind,
                str(expected.get("name") or expected.get("role") or key),
                Path(expected["path"]),
                expected.get("sha256"),
                "file_sha256",
            )
    for expected in identity.get("databases", []):
        observe(
            "database",
            str(expected.get("name") or "database"),
            Path(expected["path"]),
            expected.get("sha256"),
            expected.get("hash_algorithm") or "file_sha256",
        )
    errors = [
        f"{record['kind']} {record['name']}: {record.get('error', 'checksum mismatch')}"
        for record in records
        if record["status"] != "passed"
    ]
    return {
        "stage": stage,
        "checked_at": _utc_now(),
        "status": "passed" if not errors else "failed",
        "records": records,
        "errors": errors,
    }


def _check_output_root(output_dir: Path, protected: tuple[Path, ...]) -> None:
    if output_dir.is_symlink():
        raise PilotError(f"refusing symlink output directory: {output_dir}")
    resolved = output_dir.resolve(strict=False)
    for path in protected:
        if path.is_dir() and resolved.is_relative_to(path.resolve(strict=False)):
            raise PilotError(f"output directory must not be inside a protected database: {path}")


def _ensure_new_output_dir(output_dir: Path) -> None:
    if output_dir.exists():
        if not output_dir.is_dir():
            raise PilotError(f"output path is not a directory: {output_dir}")
        if any(output_dir.iterdir()):
            raise FileExistsError(f"refusing to reuse non-empty output directory: {output_dir}")


def _write_validation_artifacts(
    output_dir: Path,
    report: dict[str, Any],
    validation: dict[str, Any],
    spec_path: Path,
    spec_bytes: bytes | None,
) -> None:
    protected = _protected_paths(validation, spec_path)
    _check_output_root(output_dir, protected)
    if spec_bytes is not None:
        try:
            spec_text = spec_bytes.decode("utf-8-sig")
        except UnicodeDecodeError:
            spec_text = None
        if spec_text is not None:
            write_text_output(output_dir / "preregistration.json", spec_text, input_paths=protected)
    write_text_output(
        output_dir / "blockers.tsv",
        _render_blockers_tsv(report["blockers"]),
        input_paths=protected,
    )
    report["output_dir"] = str(output_dir.resolve(strict=False))
    if report["status"] in {"blocked", "failed", "passed"} and not report.get("finished_at"):
        report["finished_at"] = _utc_now()
    _write_terminal_sidecar(output_dir, report, validation)
    write_json_output(output_dir / "mag_pilot_report.json", report, input_paths=protected)


def _load_spec(spec_path: Path) -> tuple[bytes | None, Any, str | None]:
    try:
        content = spec_path.read_bytes()
    except OSError as exc:
        return None, None, f"Could not read specification: {exc}"
    try:
        spec = json.loads(content.decode("utf-8-sig"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        return content, None, f"Could not parse specification JSON: {exc}"
    return content, spec, None


def validate_pilot(spec_path: str | Path, output_dir: str | Path) -> int:
    """Validate only, write a ready/blocked report, and return 0 or 2."""

    spec_file = Path(spec_path).expanduser().resolve(strict=False)
    destination = Path(output_dir).expanduser()
    _ensure_new_output_dir(destination)
    content, spec, load_error = _load_spec(spec_file)
    if load_error is not None:
        validation = {
            "spec_hash": _sha256_bytes(content) if content is not None else None,
            "context": {
                "run_id": None,
                "contract_id": None,
                "contract_ids": [],
                "required_contract_ids": [],
                "capability_enforcement": {},
                "data_state": None,
                "execution_mode": None,
                "execution_environment": None,
                "profile": None,
                "sample_accession": None,
                "data_license": None,
                "parameters": {},
                "inputs": [],
                "tools": [],
                "databases": [],
                "container": {
                    "runtime": None,
                    "resolved_runtime": None,
                    "image": None,
                    "image_digest": None,
                    "enforced": False,
                    "probe": None,
                },
                "pairing": {},
                "quality_table": None,
                "paths": {},
                "negative_controls": [],
                "normalization": {"text": []},
                "tolerances": {"absolute": 0.0, "relative": 0.0},
                "acceptance": {},
            },
            "identity": {"spec_sha256": _sha256_bytes(content) if content is not None else None},
            "blockers": [
                {
                    "gate": "P1a-G0",
                    "code": "spec_load_failed",
                    "subject": "spec",
                    "message": load_error,
                }
            ],
            "ready": False,
        }
    else:
        validation = validate_spec(spec, spec_file, spec_bytes=content)
    synthetic = validation["context"]["data_state"] == "synthetic_contract_test"
    report = _base_report(validation, spec_file, synthetic_contract_test=synthetic)
    _write_validation_artifacts(destination, report, validation, spec_file, content)
    print(f"MAG pilot status: {report['status']}")
    print(f"Report: {destination / 'mag_pilot_report.json'}")
    return 0 if report["status"] == "inventory_complete" else 2


def _record_failure(report: dict[str, Any], failure_class: str, message: str) -> None:
    if failure_class not in report["failure_classes"]:
        report["failure_classes"].append(failure_class)
    if report["failure_class"] is None:
        report["failure_class"] = failure_class
    report.setdefault("failure_details", []).append({"class": failure_class, "message": message})


def _read_process_rss(process: subprocess.Popen[str]) -> int | None:
    if psutil is None:
        return None
    try:
        root = psutil.Process(process.pid)
        total = root.memory_info().rss
        for child in root.children(recursive=True):
            try:
                total += child.memory_info().rss
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                continue
        return total
    except (psutil.NoSuchProcess, psutil.AccessDenied):
        return None


def _sample_peak_rss(
    process: subprocess.Popen[str], stop: threading.Event, peak: list[int | None]
) -> None:
    if psutil is None:
        return
    while not stop.wait(0.05):
        observed = _read_process_rss(process)
        if observed is not None:
            peak[0] = max(peak[0] or 0, observed)


def _terminate_process(process: subprocess.Popen[str]) -> None:
    if psutil is not None:
        try:
            root = psutil.Process(process.pid)
            children = root.children(recursive=True)
            for child in reversed(children):
                with contextlib.suppress(psutil.NoSuchProcess, psutil.AccessDenied):
                    child.kill()
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    if process.poll() is None:
        process.kill()


def _execution_argv(argv: list[str], cwd: Path, validation: dict[str, Any]) -> list[str]:
    context = validation["context"]
    if context["execution_mode"] == "host":
        return list(argv)
    if context["execution_mode"] != "container":
        raise PilotError("refusing to execute without a valid execution_mode")
    container = context["container"]
    runtime = container.get("resolved_runtime")
    image = container.get("image")
    digest = container.get("image_digest")
    if (
        not isinstance(runtime, str)
        or not runtime
        or not isinstance(image, str)
        or not isinstance(digest, str)
        or CONTAINER_DIGEST_RE.fullmatch(digest) is None
        or not image.casefold().endswith("@" + digest.casefold())
    ):
        raise PilotError(
            "refusing host fallback or mutable image: declared runtime/digest is unavailable"
        )
    container_cwd = str(cwd.resolve(strict=False))
    protected_mounts: list[Path] = []
    for record in context["inputs"] + context["tools"] + context["databases"]:
        resolved = record.get("resolved_path")
        if isinstance(resolved, Path):
            protected_mounts.append(resolved.resolve(strict=False))
    if container["runtime"] in {"docker", "podman"}:
        command = [runtime, "run", "--rm"]
        command.extend(
            [
                "--mount",
                f"type=bind,source={container_cwd},target={container_cwd}",
            ]
        )
        for source in dict.fromkeys(protected_mounts):
            command.extend(
                [
                    "--mount",
                    f"type=bind,source={source},target={source},readonly",
                ]
            )
        command.extend(["--workdir", container_cwd, image, *argv])
        return command
    if container["runtime"] in {"singularity", "apptainer"}:
        command = [runtime, "exec", "--bind", f"{container_cwd}:{container_cwd}:rw"]
        for source in dict.fromkeys(protected_mounts):
            command.extend(["--bind", f"{source}:{source}:ro"])
        command.extend(["--pwd", container_cwd, image, *argv])
        return command
    raise PilotError(f"unsupported container runtime: {container['runtime']!r}")


def _probe_container(container: dict[str, Any]) -> dict[str, Any]:
    """Probe the declared runtime version and exact digest-pinned image."""

    runtime = container.get("resolved_runtime")
    image = container.get("image")
    digest = container.get("image_digest")
    if (
        not isinstance(runtime, str)
        or not runtime
        or not isinstance(image, str)
        or not isinstance(digest, str)
        or CONTAINER_DIGEST_RE.fullmatch(digest) is None
        or not image.casefold().endswith("@" + digest.casefold())
    ):
        raise PilotError("refusing host fallback or mutable image during container probe")
    runtime_name = container.get("runtime")
    if not isinstance(runtime_name, str) or runtime_name not in CONTAINER_RUNTIMES:
        raise PilotError("unsupported container runtime during probe")
    version_argv = [runtime, "--version"]
    image_argv = (
        [runtime, "image", "inspect", image]
        if runtime_name in {"docker", "podman"}
        else [runtime, "inspect", image]
    )
    result: dict[str, Any] = {
        "status": "failed",
        "checked_at": _utc_now(),
        "runtime": runtime_name,
        "resolved_runtime": runtime,
        "image": image,
        "image_digest": digest,
        "fallback_policy": "Try <runtime> version only when <runtime> --version exits nonzero.",
        "runtime_version_probe": {
            "argv": version_argv,
            "returncode": None,
            "stdout": "",
            "stderr": "",
            "version": None,
            "fallback": None,
        },
        "image_probe": {
            "argv": image_argv,
            "returncode": None,
            "stdout": "",
            "stderr": "",
        },
    }
    try:
        version = subprocess.run(
            version_argv,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        result["runtime_version_probe"]["error"] = f"{type(exc).__name__}: {exc}"
        return result
    version_record = result["runtime_version_probe"]
    version_record.update(
        {
            "returncode": version.returncode,
            "stdout": version.stdout[-4000:],
            "stderr": version.stderr[-4000:],
        }
    )
    combined = (version.stdout + "\n" + version.stderr).strip()
    version_record["version"] = combined.splitlines()[0][:500] if combined else None
    if version.returncode != 0:
        fallback_argv = [runtime, "version"]
        version_record["fallback"] = {"argv": fallback_argv, "reason": "--version unsupported"}
        try:
            fallback = subprocess.run(
                fallback_argv,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=30,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            version_record["fallback"].update(
                {"returncode": None, "error": f"{type(exc).__name__}: {exc}"}
            )
            return result
        version_record["fallback"].update(
            {
                "returncode": fallback.returncode,
                "stdout": fallback.stdout[-4000:],
                "stderr": fallback.stderr[-4000:],
            }
        )
        fallback_text = (fallback.stdout + "\n" + fallback.stderr).strip()
        version_record["version"] = fallback_text.splitlines()[0][:500] if fallback_text else None
        if fallback.returncode != 0:
            version_record["fallback"]["error"] = "runtime version probe failed"
            return result
    if not version_record["version"]:
        version_record["error"] = "runtime version probe produced no version identity"
        return result
    try:
        inspected = subprocess.run(
            image_argv,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=60,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        result["image_probe"]["error"] = f"{type(exc).__name__}: {exc}"
        return result
    result["image_probe"].update(
        {
            "returncode": inspected.returncode,
            "stdout": inspected.stdout[-8000:],
            "stderr": inspected.stderr[-8000:],
        }
    )
    if inspected.returncode != 0:
        result["image_probe"]["error"] = "digest-pinned image inspect failed"
        return result
    result["status"] = "verified"
    return result


def _execute_command(
    argv: list[str],
    cwd: Path,
    *,
    timeout_seconds: float,
    protected: tuple[Path, ...],
    execution_mode: str,
    execution_environment: str,
    container: dict[str, Any] | None = None,
    declared_argv: list[str] | None = None,
) -> dict[str, Any]:
    started_at = _utc_now()
    started = time.monotonic()
    log_dir = cwd / "_logs"
    command_record = {
        "argv": argv,
        "declared_argv": declared_argv if declared_argv is not None else argv,
        "cwd": str(cwd),
        "shell": False,
        "execution_mode": execution_mode,
        "execution_environment": execution_environment,
        "container": container,
        "timeout_seconds": timeout_seconds,
        "started_at": started_at,
    }
    write_json_output(log_dir / "command.json", command_record, input_paths=protected)
    stdout = ""
    stderr = ""
    returncode: int | None = None
    executed = False
    error: dict[str, str] | None = None
    peak: list[int | None] = [None]
    stop = threading.Event()
    sampler: threading.Thread | None = None
    process: subprocess.Popen[str] | None = None
    try:
        process = subprocess.Popen(
            argv,
            cwd=cwd,
            shell=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        executed = True
        immediate_rss = _read_process_rss(process)
        if immediate_rss is not None:
            peak[0] = immediate_rss
        if psutil is not None:
            sampler = threading.Thread(
                target=_sample_peak_rss, args=(process, stop, peak), daemon=True
            )
            sampler.start()
        try:
            stdout, stderr = process.communicate(timeout=timeout_seconds)
        except subprocess.TimeoutExpired:
            _terminate_process(process)
            stdout, stderr = process.communicate()
            error = {"type": "Timeout", "message": f"Command exceeded {timeout_seconds} seconds."}
        returncode = process.returncode
        if error is None and returncode != 0:
            error = {"type": "NonZeroExit", "message": f"Command exited {returncode}."}
    except OSError as exc:
        error = {"type": "SpawnError", "message": f"{type(exc).__name__}: {exc}"}
        stderr = error["message"] + "\n"
    finally:
        stop.set()
        if sampler is not None:
            sampler.join(timeout=1.0)
    duration = time.monotonic() - started
    stdout_path = write_text_output(log_dir / "stdout.log", stdout or "", input_paths=protected)
    stderr_path = write_text_output(log_dir / "stderr.log", stderr or "", input_paths=protected)
    record = {
        "argv": argv,
        "declared_argv": command_record["declared_argv"],
        "cwd": str(cwd),
        "shell": False,
        "execution_mode": execution_mode,
        "execution_environment": execution_environment,
        "container": container,
        "timeout_seconds": timeout_seconds,
        "started_at": started_at,
        "finished_at": _utc_now(),
        "duration_s": round(duration, 6),
        "returncode": returncode,
        "executed": executed,
        "resource_measurement": "sampled" if peak[0] is not None else "unavailable",
        "peak_rss_bytes": peak[0],
        "resource_measurement_note": (
            "peak RSS sampled for the process and its children"
            if peak[0] is not None
            else (
                "psutil is unavailable; peak RSS was not measured"
                if psutil is None
                else "psutil could not sample the process; peak RSS is unavailable"
            )
        ),
        "logs": {
            "command": _artifact(log_dir / "command.json"),
            "stdout": _artifact(stdout_path),
            "stderr": _artifact(stderr_path),
        },
        "error": error,
    }
    return record


def _ensure_within(path: Path, root: Path) -> None:
    resolved = path.resolve(strict=False)
    if not resolved.is_relative_to(root.resolve(strict=False)):
        raise PilotError(f"output escapes its run directory: {path}")
    current = path
    while current != root:
        if current.is_symlink():
            raise PilotError(f"refusing symlink output: {current}")
        current = current.parent


def _inventory_outputs(
    kind: str,
    path_record: dict[str, Any],
    run_dir: Path,
    report: dict[str, Any],
) -> dict[str, Any]:
    inventory: dict[str, Any] = {}
    for declaration in path_record["outputs"]:
        name = declaration["name"]
        target = run_dir / declaration["path"]
        record: dict[str, Any] = {
            "name": name,
            "declared_path": declaration["path"],
            "path": str(target),
            "present": False,
            "bytes": None,
            "sha256": None,
            "expected_sha256": declaration["expected_sha256"],
            "checksum_matches": None,
            "safe": False,
        }
        try:
            _ensure_within(target, run_dir)
            record["safe"] = True
            if not target.is_file():
                _record_failure(
                    report, "OutputMissing", f"{kind}/{name}: declared output is missing: {target}"
                )
            else:
                record["present"] = True
                record["bytes"] = target.stat().st_size
                record["sha256"] = _sha256_file(target)
                if declaration["expected_sha256"] is not None:
                    record["checksum_matches"] = record["sha256"] == declaration["expected_sha256"]
                    if not record["checksum_matches"]:
                        _record_failure(
                            report,
                            "ChecksumMismatch",
                            f"{kind}/{name}: output checksum does not match the preregistration.",
                        )
        except (OSError, PilotError) as exc:
            record["error"] = str(exc)
            _record_failure(report, "OutputMalformed", f"{kind}/{name}: {exc}")
        inventory[name] = record
    return inventory


def _parse_json(content: bytes) -> Any:
    def reject_constant(value: str) -> None:
        raise ValueError(f"non-finite JSON number: {value}")

    def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(
        content.decode("utf-8-sig"),
        object_pairs_hook=unique_object,
        parse_constant=reject_constant,
    )


def _json_value_errors(
    left: Any, right: Any, tolerances: dict[str, float], location: str = "$"
) -> list[str]:
    errors: list[str] = []
    if isinstance(left, bool) or isinstance(right, bool):
        if type(left) is not type(right) or left != right:
            errors.append(f"{location}: boolean values differ")
        return errors
    if isinstance(left, int) or isinstance(right, int):
        if type(left) is not int or type(right) is not int or left != right:
            errors.append(
                f"{location}: integer values differ or change type: {left!r} != {right!r}"
            )
        return errors
    if isinstance(left, float) and isinstance(right, float):
        if not math.isclose(
            left,
            right,
            rel_tol=tolerances["relative"],
            abs_tol=tolerances["absolute"],
        ):
            errors.append(f"{location}: numeric values differ: {left!r} != {right!r}")
        return errors
    if type(left) is not type(right):
        return [f"{location}: types differ: {type(left).__name__} != {type(right).__name__}"]
    if isinstance(left, dict):
        if set(left) != set(right):
            errors.append(f"{location}: JSON keys differ")
        for key in sorted(set(left) & set(right)):
            errors.extend(
                _json_value_errors(left[key], right[key], tolerances, f"{location}.{key}")
            )
        return errors
    if isinstance(left, list):
        if len(left) != len(right):
            errors.append(f"{location}: JSON list lengths differ")
        for index, (left_item, right_item) in enumerate(zip(left, right)):
            errors.extend(
                _json_value_errors(left_item, right_item, tolerances, f"{location}[{index}]")
            )
        return errors
    if left != right:
        errors.append(f"{location}: values differ: {left!r} != {right!r}")
    return errors


def compare_json_values(left: Any, right: Any, tolerances: dict[str, float]) -> list[str]:
    """Compare JSON values structurally with preregistered numeric tolerances."""

    return _json_value_errors(left, right, tolerances)


def _read_table(
    content: bytes, declaration: dict[str, Any]
) -> tuple[list[str], list[tuple[tuple[str, ...], list[str]]]]:
    text = content.decode("utf-8-sig")
    rows = list(csv.reader(io.StringIO(text), delimiter=declaration["delimiter"]))
    if not rows:
        raise ValueError("table is empty")
    header = rows[0]
    if header != declaration["columns"]:
        raise ValueError(f"table schema differs from preregistration: {header!r}")
    key_indexes = [header.index(column) for column in declaration["key"]]
    records: list[tuple[tuple[str, ...], list[str]]] = []
    seen: set[tuple[str, ...]] = set()
    for line_number, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(
                f"table row {line_number} has {len(row)} fields; expected {len(header)}"
            )
        key = tuple(row[index] for index in key_indexes)
        if any(not item for item in key):
            raise ValueError(f"table row {line_number} has an empty row key")
        if key in seen:
            raise ValueError(f"table row {line_number} duplicates row key {key!r}")
        seen.add(key)
        records.append((key, row))
    return header, records


def _table_number(value: str) -> int | float:
    if re.fullmatch(r"[+-]?\d+", value):
        return int(value)
    return float(value)


def compare_table_contents(
    contents: list[bytes], declaration: dict[str, Any], tolerances: dict[str, float]
) -> list[str]:
    """Compare TSV/CSV schema, ordered row keys and preregistered numeric columns."""

    parsed = [_read_table(content, declaration) for content in contents]
    reference_header, reference_rows = parsed[0]
    errors: list[str] = []
    reference_keys = [key for key, _ in reference_rows]
    for index, (header, rows) in enumerate(parsed[1:], start=1):
        if header != reference_header:
            errors.append(f"table {index}: header differs from table 0")
        keys = [key for key, _ in rows]
        if keys != reference_keys:
            errors.append(f"table {index}: ordered row keys differ from table 0")
        if keys != reference_keys:
            continue
        for row_index, ((_, left), (_, right)) in enumerate(zip(reference_rows, rows), start=2):
            for column_index, column in enumerate(reference_header):
                left_value = left[column_index]
                right_value = right[column_index]
                if column in declaration["numeric_columns"]:
                    try:
                        left_number = _table_number(left_value)
                        right_number = _table_number(right_value)
                    except ValueError as exc:
                        errors.append(f"table {index} row {row_index} column {column}: {exc}")
                        continue
                    if isinstance(left_number, int) or isinstance(right_number, int):
                        if (
                            not isinstance(left_number, int)
                            or not isinstance(right_number, int)
                            or left_number != right_number
                        ):
                            errors.append(
                                f"table {index} row {row_index} column {column}: "
                                f"integer values differ or change type: {left_value!r} != {right_value!r}"
                            )
                    elif not math.isfinite(left_number) or not math.isfinite(right_number):
                        errors.append(
                            f"table {index} row {row_index} column {column}: non-finite number"
                        )
                    elif not math.isclose(
                        left_number,
                        right_number,
                        rel_tol=tolerances["relative"],
                        abs_tol=tolerances["absolute"],
                    ):
                        errors.append(
                            f"table {index} row {row_index} column {column}: "
                            f"{left_value!r} != {right_value!r}"
                        )
                elif left_value != right_value:
                    errors.append(
                        f"table {index} row {row_index} column {column}: "
                        f"{left_value!r} != {right_value!r}"
                    )
    return errors


def _comparison_tolerances(
    declaration: dict[str, Any], global_tolerances: dict[str, Any]
) -> dict[str, float]:
    if "tolerances" in declaration:
        return _tolerance_for(declaration["tolerances"], declaration["comparison"])
    return _tolerance_for(global_tolerances, declaration["comparison"])


def _compare_group(
    name: str,
    declarations: dict[str, dict[str, Any]],
    inventory: dict[str, dict[str, Any]],
    run_dirs: dict[str, Path],
    spec_dir: Path,
    global_tolerances: dict[str, Any],
) -> dict[str, Any]:
    mode = declarations["direct_cli"]["comparison"]
    result: dict[str, Any] = {
        "name": name,
        "comparison": mode,
        "passed": False,
        "paths": {},
        "errors": [],
        "failure_class": None,
    }
    reference_signature = _comparison_signature(declarations["direct_cli"])
    if any(
        _comparison_signature(declarations[kind]) != reference_signature for kind in PATH_KINDS[1:]
    ):
        result["errors"].append("comparison/unit/schema declarations differ across paths")
        result["failure_class"] = "ComparisonDeclarationMismatch"
        return result
    contents: list[bytes] = []
    for kind in PATH_KINDS:
        declaration = declarations[kind]
        output = inventory.get(kind, {}).get(name)
        result["paths"][kind] = {
            "declared_path": declaration["path"],
            "path": output["path"] if output else None,
            "sha256": output["sha256"] if output else None,
            "present": bool(output and output["present"]),
            "checksum_matches": output["checksum_matches"] if output else None,
            "comparison": declaration["comparison"],
            "unit": declaration.get("unit"),
            "schema": declaration.get("schema"),
        }
        if output is None or not output["present"] or not output["sha256"]:
            result["errors"].append(f"{kind}: declared output is missing")
            result["failure_class"] = result["failure_class"] or "OutputMissing"
            continue
        if output["checksum_matches"] is False:
            result["errors"].append(f"{kind}: preregistered output checksum mismatch")
            result["failure_class"] = result["failure_class"] or "ChecksumMismatch"
        target = Path(output["path"])
        try:
            _ensure_within(target, run_dirs[kind])
            content = target.read_bytes()
            if _sha256_bytes(content) != output["sha256"]:
                raise ValueError("output changed after inventory")
            contents.append(content)
        except (OSError, ValueError, PilotError) as exc:
            result["errors"].append(f"{kind}: {exc}")
            result["failure_class"] = result["failure_class"] or "OutputMalformed"
    if len(contents) != len(PATH_KINDS):
        result["passed"] = False
        return result
    if mode == "exact_hash":
        hashes = [_sha256_bytes(content) for content in contents]
        if len(set(hashes)) != 1:
            result["errors"].append(f"exact output hashes differ: {hashes}")
            result["failure_class"] = result["failure_class"] or "OutputMismatch"
        result["passed"] = not result["errors"]
        return result
    tolerances = _comparison_tolerances(declarations["direct_cli"], global_tolerances)
    try:
        if mode == "json_tolerance":
            values = [_parse_json(content) for content in contents]
            errors = compare_json_values(values[0], values[1], tolerances)
            errors.extend(compare_json_values(values[0], values[2], tolerances))
        elif mode == "table_tolerance":
            errors = compare_table_contents(contents, declarations["direct_cli"], tolerances)
        else:
            operations = declarations["direct_cli"].get(
                "normalization", global_tolerances.get("text", [])
            )
            normalized = [
                _normalize_text(
                    content.decode("utf-8-sig"),
                    operations,
                    run_dir=run_dirs[kind],
                    spec_dir=spec_dir,
                )
                for kind, content in zip(PATH_KINDS, contents)
            ]
            errors = []
            for index, value in enumerate(normalized[1:], start=1):
                if value != normalized[0]:
                    errors.append(f"text output {index} differs after declared normalization")
            if errors and not operations:
                result["failure_class"] = result["failure_class"] or "UndeclaredNormalization"
            elif errors:
                result["failure_class"] = result["failure_class"] or "OutputMismatch"
            result["errors"].extend(errors)
            result["passed"] = not result["errors"]
            return result
    except (UnicodeError, ValueError, csv.Error) as exc:
        errors = [f"malformed {mode} output: {exc}"]
        result["failure_class"] = "OutputMalformed"
    result["errors"].extend(errors)
    result["passed"] = not result["errors"]
    if result["errors"] and result["failure_class"] is None:
        result["failure_class"] = "OutputMismatch"
    return result


def compare_declared_outputs(
    report: dict[str, Any], run_dirs: dict[str, Path], spec_dir: Path
) -> list[dict[str, Any]]:
    """Compare only output groups declared by the preregistration."""

    declarations = {
        kind: {output["name"]: output for output in report["paths"][kind]["outputs"]}
        for kind in PATH_KINDS
    }
    names = sorted(declarations["direct_cli"])
    return [
        _compare_group(
            name,
            {kind: declarations[kind][name] for kind in PATH_KINDS},
            report["output_inventory"],
            run_dirs,
            spec_dir,
            report["tolerances"],
        )
        for name in names
    ]


def _check_quality_table(report: dict[str, Any], run_dirs: dict[str, Path]) -> None:
    declaration = report.get("quality_table")
    if "mag.qc" not in report["capability_contract"]["required_contract_ids"]:
        report["quality_table_check"] = {
            "status": "not_required",
            "passed": None,
            "canonical_contract_id": "mag.qc",
        }
        return
    if declaration is None:
        errors = ["quality_table_missing"]
        report["quality_table_check"] = {
            "status": "failed",
            "passed": False,
            "canonical_contract_id": "mag.qc",
            "errors": errors,
        }
    else:
        target = run_dirs["thetaverse_adapter"] / declaration["path"]
        record: dict[str, Any] = {
            "status": "failed",
            "passed": False,
            "canonical_contract_id": "mag.qc",
            "path": str(target),
            "format": declaration["format"],
            "sha256": None,
            "row_count": None,
            "errors": [],
        }
        try:
            _ensure_within(target, run_dirs["thetaverse_adapter"])
            if not target.is_file():
                raise ValueError("declared quality_table is missing")
            content = target.read_bytes()
            record["sha256"] = _sha256_bytes(content)
            delimiter = "," if declaration["format"] == "csv" else "\t"
            reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig")), delimiter=delimiter)
            if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
                raise ValueError("quality_table schema has missing or duplicate columns")
            rows = list(reader)
            record["row_count"] = len(rows)
            errors = _capability_errors(
                "mag.qc",
                {
                    "quality_table": rows,
                    "marker_evidence_complete": declaration["marker_evidence_complete"],
                },
            )
            record["errors"] = errors
            if not errors:
                record["status"] = "passed"
                record["passed"] = True
        except (OSError, UnicodeError, ValueError, csv.Error) as exc:
            record["errors"] = [f"{type(exc).__name__}: {exc}"]
        report["quality_table_check"] = record
    contract_status = report["capability_contract"]["required_contracts"]["mag.qc"]
    contract_status.update(
        {
            "enforcement_status": "passed" if report["quality_table_check"]["passed"] else "failed",
            "gate": "P1a-G4",
            "errors": report["quality_table_check"]["errors"],
        }
    )
    if not report["quality_table_check"]["passed"]:
        _add_blocker(
            report["blockers"],
            "P1a-G4",
            "capability_contract_failed",
            "mag.qc",
            "; ".join(report["quality_table_check"]["errors"]),
        )
        _record_failure(report, "CapabilityContractFailed", "mag.qc postcondition failed")
    _refresh_capability_summary(report)


def _run_negative_controls(
    report: dict[str, Any],
    output_dir: Path,
    protected: tuple[Path, ...],
    validation: dict[str, Any],
) -> None:
    for control in report["negative_controls"]:
        if control["kind"] != "command":
            continue
        name = control["name"]
        if _safe_relative_output(name) != name:
            _record_failure(
                report, "NegativeControlFailed", f"Unsafe negative control name: {name!r}"
            )
            continue
        cwd = output_dir / "_negative_controls" / name
        argv = _execution_argv(control["argv"], cwd, validation)
        record = _execute_command(
            argv,
            cwd,
            timeout_seconds=control["timeout_seconds"],
            protected=protected,
            execution_mode=report["execution_mode"],
            execution_environment=report["execution_environment"],
            container=report["container"] if report["execution_mode"] == "container" else None,
            declared_argv=control["argv"],
        )
        record["expected_nonzero"] = True
        record["expected_reason"] = control["expected_reason"]
        observed_reason = ""
        for stream in ("stdout", "stderr"):
            artifact = record["logs"][stream]
            if artifact["present"] and artifact["path"]:
                try:
                    observed_reason += "\n" + Path(artifact["path"]).read_text(encoding="utf-8")
                except OSError as exc:
                    observed_reason += "\n" + str(exc)
        record["observed_reason"] = observed_reason.strip()
        record["passed"] = bool(
            record["executed"]
            and record["returncode"] is not None
            and record["returncode"] != 0
            and record["error"] is not None
            and record["error"]["type"] == "NonZeroExit"
            and _reason_matches(control["expected_reason"], observed_reason)
        )
        if not record["passed"]:
            _record_failure(
                report,
                "NegativeControlFailed",
                f"Negative control {name!r} did not fail for expected reason "
                f"{control['expected_reason']!r}.",
            )
        report["execution"]["negative_controls"][name] = record


def _run_corrupt_bundle_control(report: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    control = next(item for item in report["negative_controls"] if item["name"] == "corrupt-bundle")
    record: dict[str, Any] = {
        "kind": "harness",
        "expected_reason": control["expected_reason"],
        "passed": False,
        "observed_reason": "",
    }
    try:
        declaration = report["project_bundle"]
        if declaration is None:
            raise ValueError("project_bundle is not declared")
        source = output_dir / declaration["path"]
        with tempfile.TemporaryDirectory(prefix="mag-pilot-corrupt-bundle-") as temporary:
            temporary_root = Path(temporary)
            corrupted = temporary_root / "project.thetaverse"
            shutil.copytree(source, corrupted)
            manifest = json.loads((corrupted / "manifest.json").read_text(encoding="utf-8"))
            payloads = manifest.get("artifact_payloads")
            if not isinstance(payloads, dict) or not payloads:
                raise ValueError("bundle has no artifact payload to corrupt")
            payload = corrupted / next(iter(payloads.values()))
            payload.write_bytes(payload.read_bytes() + b"\nmag-pilot-corrupt-bundle-control\n")
            trial = copy.deepcopy(report)
            trial["project_bundle"] = {**declaration, "path": "project.thetaverse"}
            _check_project_bundle(trial, temporary_root)
            observed = (
                "; ".join(trial.get("failure_classes", []))
                + "; "
                + str(trial.get("project_bundle_check", {}).get("details", ""))
            )
            record["temporary_path"] = str(corrupted)
            record["corrupted_artifact"] = str(payload)
            record["observed_reason"] = observed.strip("; ")
            record["passed"] = (
                trial["gates"]["P1a-G5"]["status"] == "fail"
                and "ProjectBundleIntegrityFailed" in trial.get("failure_classes", [])
                and _reason_matches(control["expected_reason"], observed)
            )
    except Exception as exc:
        record["observed_reason"] = f"{type(exc).__name__}: {exc}"
    if not record["passed"]:
        _record_failure(
            report,
            "NegativeControlFailed",
            "corrupt-bundle harness control did not reject for the expected reason.",
        )
    return record


def _run_tamper_resume_control(
    report: dict[str, Any],
    output_dir: Path,
    validation: dict[str, Any],
    *,
    synthetic_contract_test: bool,
) -> dict[str, Any]:
    control = next(item for item in report["negative_controls"] if item["name"] == "tamper-resume")
    record: dict[str, Any] = {
        "kind": "harness",
        "expected_reason": control["expected_reason"],
        "passed": False,
        "observed_reason": "",
        "restored": False,
    }
    candidate: Path | None = None
    for path_record in report["execution"]["paths"].values():
        for output in path_record.get("outputs", {}).values():
            if output.get("present") and output.get("sha256") and output.get("path"):
                candidate = Path(output["path"])
                break
        if candidate is not None:
            break
    if candidate is None:
        record["observed_reason"] = "no executed output artifact is available to tamper"
        _record_failure(report, "NegativeControlFailed", record["observed_reason"])
        return record
    try:
        original = candidate.read_bytes()
        record["artifact"] = str(candidate)
        record["original_sha256"] = _sha256_bytes(original)
        candidate.write_bytes(original + b"\nmag-pilot-tamper-resume-control\n")
        record["tampered_sha256"] = _sha256_file(candidate)
        try:
            resumed = _try_resume(
                output_dir, validation, synthetic_contract_test=synthetic_contract_test
            )
        except PilotError as exc:
            record["observed_reason"] = str(exc)
            record["passed"] = _reason_matches(control["expected_reason"], str(exc))
        else:
            record["observed_reason"] = f"tampered resume unexpectedly returned {resumed}"
    except Exception as exc:
        record["observed_reason"] = f"{type(exc).__name__}: {exc}"
    finally:
        if "original" in locals():
            try:
                candidate.write_bytes(original)
                record["restored"] = _sha256_file(candidate) == record["original_sha256"]
            except OSError as exc:
                record["restore_error"] = str(exc)
    if not record["passed"] or not record["restored"]:
        _record_failure(
            report,
            "NegativeControlFailed",
            "tamper-resume harness control did not reject and restore for the expected reason.",
        )
    return record


def _aggregate_raw_logs(report: dict[str, Any]) -> None:
    logs: list[dict[str, Any]] = []
    for kind, record in report["execution"]["paths"].items():
        for stream, artifact in record["logs"].items():
            logs.append({"path_kind": kind, "stream": stream, **artifact})
    for name, record in report["execution"]["negative_controls"].items():
        for stream, artifact in record.get("logs", {}).items():
            logs.append({"negative_control": name, "stream": stream, **artifact})
    report["raw_logs"] = logs


def _bundle_artifact_inventory(project: Any, root: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for name in sorted(project.artifacts):
        artifact = project.artifacts[name]
        artifact.verify_integrity(require_record=True)
        observed = artifact.compute_integrity()
        try:
            relative = artifact.path.resolve(strict=False).relative_to(root.resolve(strict=False))
            relative_path: str | None = relative.as_posix()
        except ValueError:
            relative_path = None
        records.append(
            {
                "name": name,
                "path": str(artifact.path),
                "relative_path": relative_path,
                "bytes": observed["size_bytes"],
                "sha256": observed["sha256"],
                "expected_sha256": artifact.metadata.get("sha256"),
                "integrity_scope": observed["integrity_scope"],
                "integrity_framing": observed["integrity_framing"],
                "integrity": "verified",
            }
        )
    return records


def _load_project_bundle(declaration: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    target = output_dir / declaration["path"]
    _ensure_within(target, output_dir)
    if not target.is_dir():
        raise PilotError(f"project bundle directory does not exist: {target}")
    manifest_path = target / "manifest.json"
    manifest_hash = _sha256_file(manifest_path)
    expected_hash = declaration.get("manifest_sha256")
    if expected_hash is not None and manifest_hash != expected_hash:
        raise PilotError("project bundle manifest checksum mismatch")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise PilotError("project bundle manifest must be an object")
    bundle_mode = manifest.get("bundle_mode")
    if declaration["self_contained"] and bundle_mode != "self-contained":
        raise PilotError(
            f"spec requires a self-contained bundle, but manifest bundle_mode is {bundle_mode!r}"
        )
    source_root = Path(__file__).resolve().parents[2] / "src"
    if source_root.is_dir() and str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    from thetaverse.io import read_project_bundle

    loaded = read_project_bundle(target, expected_manifest_sha256=expected_hash)
    source_artifacts = _bundle_artifact_inventory(loaded, target)
    with tempfile.TemporaryDirectory(prefix="mag-pilot-moved-bundle-") as temporary:
        moved_path = Path(temporary) / "moved.thetaverse"
        shutil.copytree(target, moved_path)
        moved = read_project_bundle(moved_path, expected_manifest_sha256=expected_hash)
        moved_artifacts = _bundle_artifact_inventory(moved, moved_path)
        for artifact in moved.artifacts.values():
            if not artifact.path.resolve(strict=False).is_relative_to(
                moved_path.resolve(strict=False)
            ):
                raise PilotError("moved bundle retained an artifact path outside the moved copy")
        if set(loaded.artifacts) != set(moved.artifacts):
            raise PilotError("moved bundle artifact inventory differs from source")
        import pandas as pd

        table_counts: dict[str, int] = {}
        for name in ("entities", "relations", "evidence"):
            before = getattr(loaded, name).table
            after = getattr(moved, name).table
            pd.testing.assert_frame_equal(before, after, check_dtype=True, check_names=True)
            table_counts[name] = len(after)
        temporary_path = str(moved_path.resolve(strict=False))
    return {
        "path": str(target.resolve(strict=False)),
        "source_path": str(target.resolve(strict=False)),
        "temporary_path": temporary_path,
        "temporary_copy_retained": False,
        "manifest_sha256": manifest_hash,
        "bundle_mode": bundle_mode,
        "self_contained": declaration["self_contained"],
        "artifact_count": len(loaded.artifacts),
        "artifact_integrity": "verified",
        "source_artifact_integrity": source_artifacts,
        "moved_artifact_integrity": moved_artifacts,
        "moved_reload": True,
        "moved_table_comparison": "identical",
        "moved_table_counts": table_counts,
        "reload": "thetaverse.io.read_project_bundle",
    }


def _check_project_bundle(report: dict[str, Any], output_dir: Path) -> None:
    declaration = report["project_bundle"]
    if declaration is None:
        if "mag.bundle" in report["capability_contract"]["required_contracts"]:
            report["capability_contract"]["required_contracts"]["mag.bundle"].update(
                {
                    "enforcement_status": "failed",
                    "gate": "P1a-G5",
                    "errors": ["project_bundle_missing"],
                }
            )
            _refresh_capability_summary(report)
        report["project_bundle_check"] = {
            "status": "blocked",
            "passed": False,
            "details": "Pilot did not declare project_bundle; P1a-G5 cannot pass by default.",
        }
        report["gates"]["P1a-G5"] = _gate("blocked", "project_bundle was not declared")
        _record_failure(
            report,
            "ProjectBundleNotDeclared",
            "Pilot did not declare a project_bundle path with explicit self_contained policy.",
        )
        return
    if declaration.get("self_contained") is not True:
        if "mag.bundle" in report["capability_contract"]["required_contracts"]:
            report["capability_contract"]["required_contracts"]["mag.bundle"].update(
                {
                    "enforcement_status": "failed",
                    "gate": "P1a-G5",
                    "errors": ["bundle_not_self_contained"],
                }
            )
            _refresh_capability_summary(report)
        report["project_bundle_check"] = {
            "status": "blocked",
            "passed": False,
            "details": "P1a-G5 requires an explicitly self-contained bundle.",
        }
        report["gates"]["P1a-G5"] = _gate("blocked", "project_bundle is not self-contained")
        _record_failure(
            report,
            "ProjectBundleNotSelfContained",
            "P1a-G5 requires project_bundle.self_contained=true.",
        )
        return
    try:
        check = _load_project_bundle(declaration, output_dir)
    except Exception as exc:
        if "mag.bundle" in report["capability_contract"]["required_contracts"]:
            report["capability_contract"]["required_contracts"]["mag.bundle"].update(
                {
                    "enforcement_status": "failed",
                    "gate": "P1a-G5",
                    "errors": [f"{type(exc).__name__}: {exc}"],
                }
            )
            _refresh_capability_summary(report)
        report["project_bundle_check"] = {
            "status": "failed",
            "passed": False,
            "details": f"{type(exc).__name__}: {exc}",
        }
        report["gates"]["P1a-G5"] = _gate("fail", report["project_bundle_check"]["details"])
        _record_failure(report, "ProjectBundleIntegrityFailed", str(exc))
    else:
        contract_errors: dict[str, list[str]] = {}
        if {"mag.relations", "mag.bundle"} & set(
            report["capability_contract"]["required_contract_ids"]
        ):
            try:
                from thetaverse.io import read_project_bundle

                loaded = read_project_bundle(output_dir / declaration["path"])
                if "mag.relations" in report["capability_contract"]["required_contract_ids"]:
                    contract_errors["mag.relations"] = _capability_errors(
                        "mag.relations", {"project": loaded}
                    )
                if "mag.bundle" in report["capability_contract"]["required_contract_ids"]:
                    contract_errors["mag.bundle"] = _capability_errors(
                        "mag.bundle",
                        {
                            "bundle_path": output_dir / declaration["path"],
                            "self_contained": True,
                        },
                    )
            except Exception as exc:
                contract_errors["mag.bundle"] = [f"{type(exc).__name__}: {exc}"]
        for contract_id in ("mag.relations", "mag.bundle"):
            if contract_id not in report["capability_contract"]["required_contracts"]:
                continue
            errors = contract_errors.get(contract_id, [])
            report["capability_contract"]["required_contracts"][contract_id].update(
                {
                    "enforcement_status": "passed" if not errors else "failed",
                    "gate": "P1a-G5",
                    "errors": errors,
                }
            )
        _refresh_capability_summary(report)
        if any(contract_errors.values()):
            report["project_bundle_check"] = {
                "status": "failed",
                "passed": False,
                "details": "; ".join(
                    f"{contract_id}: {'; '.join(errors)}"
                    for contract_id, errors in contract_errors.items()
                    if errors
                ),
            }
            report["gates"]["P1a-G5"] = _gate("fail", report["project_bundle_check"]["details"])
            _record_failure(
                report, "CapabilityContractFailed", "G5 capability postcondition failed"
            )
            return
        report["project_bundle_check"] = {"status": "passed", "passed": True, **check}
        report["gates"]["P1a-G5"] = _gate("pass", "bundle reloaded and artifact integrity verified")


def _register_output_resources(report: dict[str, Any], output_dir: Path) -> None:
    try:
        disk_usage = sum(path.stat().st_size for path in output_dir.rglob("*") if path.is_file())
        disk_status = "measured"
        disk_note = "recursive output-directory file bytes before final report serialization"
    except OSError as exc:
        disk_usage = None
        disk_status = "unavailable"
        disk_note = f"output-directory disk usage unavailable: {exc}"
    peaks = [record.get("peak_rss_bytes") for record in report["execution"]["paths"].values()] + [
        record.get("peak_rss_bytes") for record in report["execution"]["negative_controls"].values()
    ]
    observed_peaks = [value for value in peaks if isinstance(value, int) and value >= 0]
    report["output_registration"] = {
        "disk_usage_bytes": disk_usage,
        "disk_usage_status": disk_status,
        "disk_usage_note": disk_note,
        "peak_rss_bytes": max(observed_peaks) if observed_peaks else None,
        "peak_rss_status": "sampled" if observed_peaks else "unavailable",
        "peak_rss_note": (
            "maximum psutil RSS sample across executed commands"
            if observed_peaks
            else "no psutil RSS sample was available"
        ),
    }


def _finalize_report(report: dict[str, Any]) -> str:
    path_records = report["execution"]["paths"]
    controls = report["execution"]["negative_controls"]
    g3_pass = (
        len(path_records) == len(PATH_KINDS)
        and all(
            record["executed"] and record["returncode"] == 0 and record["error"] is None
            for record in path_records.values()
        )
        and bool(report["protected_integrity_checks"])
        and all(check["status"] == "passed" for check in report["protected_integrity_checks"])
    )
    qc_required = "mag.qc" in report["capability_contract"]["required_contract_ids"]
    qc_pass = not qc_required or report["quality_table_check"].get("passed") is True
    g4_pass = (
        qc_pass
        and len(report["output_inventory"]) == len(PATH_KINDS)
        and all(
            output["present"] and output["safe"] and output["checksum_matches"] is not False
            for outputs in report["output_inventory"].values()
            for output in outputs.values()
        )
        and bool(report["comparison"])
        and all(item["passed"] for item in report["comparison"])
    )
    g6_pass = (
        len(controls) == len(report["negative_controls"])
        and bool(controls)
        and all(record["passed"] for record in controls.values())
    )
    report["gates"]["P1a-G3"] = _gate("pass" if g3_pass else "fail")
    report["gates"]["P1a-G4"] = _gate("pass" if g4_pass else "fail")
    report["gates"]["P1a-G6"] = _gate("pass" if g6_pass else "fail")
    passed = all(report["gates"][name]["status"] == "pass" for name in GATE_NAMES)
    report["status"] = "passed" if passed else "failed"
    if passed:
        report["pass_scope"] = (
            "synthetic_three_path_software_contract_only"
            if report["synthetic_contract_test"]
            else "three_path_output_equivalence_on_preregistered_real_inputs"
        )
        report["evidence_level"] = (
            "synthetic_contract_test"
            if report["synthetic_contract_test"]
            else "real_workflow_pilot_output_equivalence"
        )
    else:
        report["pass_scope"] = None
        report["evidence_level"] = "none"
    report["finished_at"] = _utc_now()
    return report["status"]


def _canonical_json_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _report_payload_sha256(report: dict[str, Any]) -> str:
    payload = {key: value for key, value in report.items() if key != "terminal_sidecar"}
    return _sha256_bytes(_canonical_json_bytes(payload))


def _terminal_artifact_inventory(output_dir: Path) -> list[dict[str, Any]]:
    root = output_dir.resolve(strict=False)
    excluded = {root / "mag_pilot_report.json", root / TERMINAL_SIDECAR}
    artifacts: list[dict[str, Any]] = []
    for path in sorted(root.rglob("*")):
        if path in excluded or not path.is_file():
            continue
        artifacts.append(
            {
                "path": path.relative_to(root).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": _sha256_file(path),
            }
        )
    return artifacts


def _write_terminal_sidecar(
    output_dir: Path, report: dict[str, Any], validation: dict[str, Any]
) -> None:
    sidecar = {
        "schema": TERMINAL_SCHEMA,
        "run_id": report["run_id"],
        "status": report["status"],
        "identity": validation["identity"],
        "report_schema": REPORT_SCHEMA,
        "report_path": "mag_pilot_report.json",
        "report_sha256": _report_payload_sha256(report),
        "report_hash_scope": "canonical_report_json_excluding_terminal_sidecar",
        "gates": {name: report["gates"][name]["status"] for name in GATE_NAMES},
        "artifacts": _terminal_artifact_inventory(output_dir),
        "created_at": _utc_now(),
    }
    sidecar_path = output_dir / TERMINAL_SIDECAR
    write_json_output(sidecar_path, sidecar, force=True)
    report["terminal_sidecar"] = {
        "schema": TERMINAL_SCHEMA,
        "path": TERMINAL_SIDECAR,
        "sha256": _sha256_file(sidecar_path),
    }


def _write_final_report(
    output_dir: Path, report: dict[str, Any], validation: dict[str, Any], spec_path: Path
) -> None:
    protected = _protected_paths(validation, spec_path)
    write_text_output(
        output_dir / "blockers.tsv",
        _render_blockers_tsv(report["blockers"]),
        input_paths=protected,
        force=True,
    )
    _write_terminal_sidecar(output_dir, report, validation)
    write_json_output(
        output_dir / "mag_pilot_report.json", report, input_paths=protected, force=True
    )


def _resume_structure_errors(
    report: dict[str, Any],
    validation: dict[str, Any],
    output_dir: Path,
    *,
    synthetic_contract_test: bool,
) -> list[str]:
    errors: list[str] = []
    required_fields = (
        "schema",
        "pilot_schema",
        "run_id",
        "status",
        "identity",
        "spec",
        "gates",
        "execution",
        "paths",
        "negative_controls",
        "output_inventory",
        "comparison",
        "capability_contract",
        "quality_table_check",
        "project_bundle_check",
        "protected_integrity_checks",
        "raw_logs",
        "blockers",
        "failure_classes",
        "finished_at",
        "output_dir",
        "synthetic_contract_test",
        "execution_mode",
        "execution_environment",
        "data_state",
        "terminal_sidecar",
    )
    for field in required_fields:
        if field not in report:
            errors.append(f"missing report field: {field}")
    if errors:
        return errors
    if report["schema"] != REPORT_SCHEMA or report["pilot_schema"] != SCHEMA:
        errors.append("report schema mismatch")
    if not isinstance(report["run_id"], str) or not report["run_id"]:
        errors.append("run_id must be a non-empty string")
    if report["status"] not in {"blocked", "failed", "passed"}:
        errors.append("status is not terminal")
    if not isinstance(report["finished_at"], str) or not report["finished_at"]:
        errors.append("finished_at must be a non-empty string")
    if report["output_dir"] != str(output_dir.resolve(strict=False)):
        errors.append("output_dir does not match resume directory")
    if report["synthetic_contract_test"] is not synthetic_contract_test:
        errors.append("synthetic/real evidence mode changed")
    for field in ("data_state", "execution_mode", "execution_environment"):
        if report[field] != validation["context"].get(field):
            errors.append(f"{field} changed")
    if not isinstance(report["spec"], dict) or not _is_sha256(report["spec"].get("sha256")):
        errors.append("spec identity is malformed")
    if not isinstance(report["terminal_sidecar"], dict):
        errors.append("terminal_sidecar metadata is malformed")
    gates = report["gates"]
    if not isinstance(gates, dict) or set(gates) != set(GATE_NAMES):
        errors.append("gates must contain exactly P1a-G0 through P1a-G7")
    else:
        for name, gate in gates.items():
            if (
                not isinstance(gate, dict)
                or not isinstance(gate.get("status"), str)
                or gate["status"] not in {"pass", "fail", "blocked", "not_run"}
            ):
                errors.append(f"gate record is malformed: {name}")
    if not isinstance(report["failure_classes"], list) or any(
        not isinstance(item, str) for item in report["failure_classes"]
    ):
        errors.append("failure_classes must be list[str]")
    if not isinstance(report["blockers"], list) or any(
        not isinstance(item, dict) for item in report["blockers"]
    ):
        errors.append("blockers must be a list of objects")
    if not isinstance(report["raw_logs"], list):
        errors.append("raw_logs must be a list")
    if not isinstance(report["protected_integrity_checks"], list) or any(
        not isinstance(item, dict)
        or not isinstance(item.get("status"), str)
        or item["status"] not in {"passed", "failed"}
        for item in report["protected_integrity_checks"]
    ):
        errors.append("protected_integrity_checks are malformed")
    capability = report["capability_contract"]
    if not isinstance(capability, dict) or not isinstance(
        capability.get("required_contracts"), dict
    ):
        errors.append("capability_contract is malformed")
    if not isinstance(report["quality_table_check"], dict) or not isinstance(
        report["project_bundle_check"], dict
    ):
        errors.append("postcondition records are malformed")
    if not isinstance(report["paths"], dict):
        errors.append("paths must be an object")
        report_paths: dict[str, Any] = {}
    else:
        report_paths = report["paths"]
    if not isinstance(report["output_inventory"], dict):
        errors.append("output_inventory must be an object")
        output_inventory: dict[str, Any] = {}
    else:
        output_inventory = report["output_inventory"]
    execution = report["execution"]
    if (
        not isinstance(execution, dict)
        or not isinstance(execution.get("paths"), dict)
        or not isinstance(execution.get("negative_controls"), dict)
    ):
        return [*errors, "execution records are malformed"]
    path_records = execution["paths"]
    if not set(path_records) <= set(PATH_KINDS):
        errors.append("execution contains an unknown path")
    for kind, record in path_records.items():
        if not isinstance(record, dict):
            errors.append(f"execution record is malformed: {kind}")
            continue
        for field in ("argv", "declared_argv"):
            if not isinstance(record.get(field), list) or any(
                not isinstance(item, str) for item in record[field]
            ):
                errors.append(f"{kind}.{field} must be list[str]")
        if record.get("shell") is not False:
            errors.append(f"{kind}.shell must be false")
        if not isinstance(record.get("cwd"), str):
            errors.append(f"{kind}.cwd must be a string")
        if not isinstance(record.get("executed"), bool):
            errors.append(f"{kind}.executed must be boolean")
        returncode = record.get("returncode")
        if returncode is not None and (
            isinstance(returncode, bool) or not isinstance(returncode, int)
        ):
            errors.append(f"{kind}.returncode must be an integer or null")
        if record.get("executed") is True and returncode is None:
            errors.append(f"{kind} executed without a return code")
        if record.get("executed") is False and returncode is not None:
            errors.append(f"{kind} did not execute but has a return code")
        if not isinstance(record.get("logs"), dict) or set(record["logs"]) != {
            "command",
            "stdout",
            "stderr",
        }:
            errors.append(f"{kind}.logs are malformed")
        if not isinstance(record.get("outputs"), dict):
            errors.append(f"{kind}.outputs are malformed")
            continue
        if kind in report_paths and isinstance(report_paths[kind], dict):
            declared_outputs = report_paths[kind].get("outputs")
            if not isinstance(declared_outputs, list) or any(
                not isinstance(item, dict) or not isinstance(item.get("name"), str)
                for item in declared_outputs
            ):
                errors.append(f"{kind} output declarations are malformed")
            else:
                expected_outputs = {item["name"] for item in declared_outputs}
                if set(record["outputs"]) != expected_outputs:
                    errors.append(f"{kind} output records do not match declarations")
        if output_inventory.get(kind) != record["outputs"]:
            errors.append(f"{kind} output inventory differs from execution record")
    controls = execution["negative_controls"]
    declarations = report["negative_controls"]
    valid_declarations = (
        declarations
        if isinstance(declarations, list)
        and all(
            isinstance(item, dict) and isinstance(item.get("name"), str) for item in declarations
        )
        else []
    )
    if not isinstance(declarations, list) or any(
        not isinstance(item, dict) or not isinstance(item.get("name"), str) for item in declarations
    ):
        errors.append("negative control declarations are malformed")
    else:
        declaration_names = [item["name"] for item in declarations]
        if len(declaration_names) != len(set(declaration_names)):
            errors.append("negative control declarations contain duplicates")
        if not set(controls) <= set(declaration_names):
            errors.append("execution contains an undeclared negative control")
        for name, record in controls.items():
            if not isinstance(record, dict) or not isinstance(record.get("passed"), bool):
                errors.append(f"negative control record is malformed: {name}")
                continue
            if not isinstance(record.get("expected_reason"), str):
                errors.append(f"negative control expected_reason is malformed: {name}")
            declaration = next((item for item in declarations if item["name"] == name), {})
            if declaration.get("kind") == "command":
                for field in ("argv", "declared_argv", "logs"):
                    if field not in record:
                        errors.append(f"negative control {name} is missing {field}")
                returncode = record.get("returncode")
                if returncode is not None and (
                    isinstance(returncode, bool) or not isinstance(returncode, int)
                ):
                    errors.append(f"negative control {name} returncode is malformed")
    if not isinstance(report["comparison"], list) or any(
        not isinstance(item, dict) or not isinstance(item.get("passed"), bool)
        for item in report["comparison"]
    ):
        errors.append("comparison records are malformed")
    comparison_records = report["comparison"] if isinstance(report["comparison"], list) else []
    if report["status"] == "passed":
        if not isinstance(gates, dict) or any(
            not isinstance(gates.get(name), dict) or gates[name].get("status") != "pass"
            for name in GATE_NAMES
        ):
            errors.append("passed report has a non-passing gate")
        if set(path_records) != set(PATH_KINDS):
            errors.append("passed report does not contain all three paths")
        if set(controls) != {item["name"] for item in valid_declarations}:
            errors.append("passed report does not contain all negative controls")
        if any(
            not isinstance(record, dict) or not record.get("passed") for record in controls.values()
        ):
            errors.append("passed report contains a failed negative control")
        if not comparison_records or any(
            not isinstance(item, dict) or not item.get("passed") for item in comparison_records
        ):
            errors.append("passed report contains a failed comparison")
    if report["status"] == "blocked" and (path_records or controls):
        errors.append("blocked report contains execution records")
    return errors


def _resume_artifact_record_errors(
    artifact: Any, label: str, output_dir: Path, *, require_present: bool = False
) -> list[str]:
    if not isinstance(artifact, dict):
        return [f"{label}: artifact record is malformed"]
    errors: list[str] = []
    path_value = artifact.get("path")
    present = artifact.get("present")
    digest = artifact.get("sha256")
    size = artifact.get("bytes")
    if not isinstance(path_value, str) or not path_value:
        errors.append(f"{label}: artifact path is missing")
    if not isinstance(present, bool):
        errors.append(f"{label}: artifact present flag is malformed")
    if size is not None and (isinstance(size, bool) or not isinstance(size, int) or size < 0):
        errors.append(f"{label}: artifact size is malformed")
    if digest is not None and not _is_sha256(digest):
        errors.append(f"{label}: artifact hash is malformed")
    if require_present and present is not True:
        errors.append(f"{label}: required artifact record is missing")
    if present is True:
        if not isinstance(path_value, str) or not _is_sha256(digest):
            return errors
        path = Path(path_value)
        try:
            _ensure_within(path, output_dir)
            if not path.is_file():
                errors.append(f"{label}: artifact missing: {path}")
            elif _sha256_file(path) != digest:
                errors.append(f"{label}: artifact checksum mismatch: {path}")
        except (OSError, PilotError) as exc:
            errors.append(f"{label}: {exc}")
    return errors


def _resume_artifact_errors(report: dict[str, Any], output_dir: Path) -> list[str]:
    errors: list[str] = []
    execution = report.get("execution", {})
    for kind, record in execution.get("paths", {}).items():
        for stream, artifact in record.get("logs", {}).items():
            errors.extend(
                _resume_artifact_record_errors(
                    artifact, f"{kind}.logs.{stream}", output_dir, require_present=True
                )
            )
        for name, output in record.get("outputs", {}).items():
            errors.extend(
                _resume_artifact_record_errors(output, f"{kind}.outputs.{name}", output_dir)
            )
    for name, record in execution.get("negative_controls", {}).items():
        for stream, artifact in record.get("logs", {}).items():
            errors.extend(
                _resume_artifact_record_errors(
                    artifact,
                    f"negative_controls.{name}.logs.{stream}",
                    output_dir,
                    require_present=True,
                )
            )
    preregistration = output_dir / "preregistration.json"
    if not preregistration.is_file():
        errors.append(f"resume preregistration missing: {preregistration}")
    elif _sha256_file(preregistration) != report["spec"]["sha256"]:
        errors.append(f"resume preregistration checksum mismatch: {preregistration}")
    bundle = report.get("project_bundle")
    if bundle and report.get("project_bundle_check", {}).get("status") == "passed":
        try:
            _load_project_bundle(bundle, output_dir)
        except Exception as exc:
            errors.append(f"resume project bundle integrity failed: {exc}")
    return errors


def _terminal_sidecar_errors(
    report: dict[str, Any], output_dir: Path, validation: dict[str, Any]
) -> list[str]:
    metadata = report.get("terminal_sidecar")
    if not isinstance(metadata, dict):
        return ["terminal sidecar metadata is missing"]
    if metadata.get("schema") != TERMINAL_SCHEMA or metadata.get("path") != TERMINAL_SIDECAR:
        return ["terminal sidecar metadata is invalid"]
    declared_hash = metadata.get("sha256")
    if not _is_sha256(declared_hash):
        return ["terminal sidecar hash is missing or malformed"]
    sidecar_path = output_dir / TERMINAL_SIDECAR
    try:
        raw = sidecar_path.read_bytes()
        sidecar = _parse_json(raw)
    except (OSError, UnicodeError, ValueError, json.JSONDecodeError) as exc:
        return [f"cannot read terminal sidecar: {exc}"]
    if not isinstance(sidecar, dict):
        return ["terminal sidecar must be an object"]
    if _sha256_bytes(raw) != declared_hash:
        return ["terminal sidecar checksum mismatch"]
    if sidecar.get("schema") != TERMINAL_SCHEMA:
        return ["terminal sidecar schema mismatch"]
    if sidecar.get("identity") != validation["identity"]:
        return ["terminal sidecar identity changed"]
    if sidecar.get("status") != report.get("status") or sidecar.get("run_id") != report.get(
        "run_id"
    ):
        return ["terminal sidecar status/run identity changed"]
    if (
        sidecar.get("report_schema") != REPORT_SCHEMA
        or sidecar.get("report_path") != "mag_pilot_report.json"
    ):
        return ["terminal sidecar report reference is invalid"]
    if sidecar.get("report_sha256") != _report_payload_sha256(report):
        return ["report checksum mismatch"]
    expected_gates = {name: report["gates"][name]["status"] for name in GATE_NAMES}
    if sidecar.get("gates") != expected_gates:
        return ["report gate checksum mismatch"]
    artifacts = sidecar.get("artifacts")
    if not isinstance(artifacts, list):
        return ["terminal sidecar artifact inventory is malformed"]
    expected: dict[str, str] = {}
    for artifact in artifacts:
        if (
            not isinstance(artifact, dict)
            or _safe_relative_output(artifact.get("path")) is None
            or not _is_sha256(artifact.get("sha256"))
        ):
            return ["terminal sidecar artifact record is malformed"]
        relative = artifact["path"]
        if relative in expected:
            return ["terminal sidecar artifact inventory contains duplicates"]
        expected[relative] = artifact["sha256"]
    try:
        actual_inventory = _terminal_artifact_inventory(output_dir)
    except (OSError, PilotError) as exc:
        return [f"terminal artifact inventory failed: {exc}"]
    actual = {item["path"]: item["sha256"] for item in actual_inventory}
    errors: list[str] = []
    for relative, digest in expected.items():
        if relative not in actual:
            errors.append(f"artifact missing: {relative}")
        elif actual[relative] != digest:
            errors.append(f"artifact checksum mismatch: {relative}")
    for relative in sorted(set(actual) - set(expected)):
        errors.append(f"unregistered artifact: {relative}")
    return errors


def _try_resume(
    output_dir: Path,
    validation: dict[str, Any],
    *,
    synthetic_contract_test: bool,
) -> int | None:
    report_path = output_dir / "mag_pilot_report.json"
    if not report_path.is_file():
        raise PilotError(f"cannot resume: report does not exist: {report_path}")
    try:
        report = _parse_json(report_path.read_bytes())
    except (OSError, UnicodeError, ValueError, json.JSONDecodeError) as exc:
        raise PilotError(f"cannot resume: invalid report: {exc}") from exc
    if not isinstance(report, dict):
        raise PilotError("cannot resume: report must be an object")
    if report.get("schema") != REPORT_SCHEMA:
        raise PilotError("cannot resume: report schema mismatch")
    if report.get("identity") != validation["identity"]:
        raise PilotError(
            "cannot resume: spec/input/tool/database/container/execution_mode identity changed; "
            "use a new directory"
        )
    status = report.get("status")
    if not isinstance(status, str) or status not in {"blocked", "failed", "passed"}:
        raise PilotError("cannot resume: report is not a terminal run; use a new directory")
    structure_errors = _resume_structure_errors(
        report, validation, output_dir, synthetic_contract_test=synthetic_contract_test
    )
    if structure_errors:
        raise PilotError("cannot resume: invalid report structure: " + "; ".join(structure_errors))
    sidecar_errors = _terminal_sidecar_errors(report, output_dir, validation)
    if sidecar_errors:
        raise PilotError("cannot resume: " + "; ".join(sidecar_errors))
    artifact_errors = _resume_artifact_errors(report, output_dir)
    if artifact_errors:
        raise PilotError("cannot resume: " + "; ".join(artifact_errors))
    print(f"MAG pilot resumed status: {report['status']}")
    print(f"Report: {report_path}")
    return {"passed": 0, "failed": 1, "blocked": 2}[report["status"]]


def run_pilot(
    spec_path: str | Path,
    output_dir: str | Path,
    *,
    allow_execute: bool = False,
    resume: bool = False,
    synthetic_contract_test: bool = False,
) -> int:
    """Run the state machine and return 0 (passed), 1 (failed), or 2 (blocked)."""

    spec_file = Path(spec_path).expanduser().resolve(strict=False)
    destination = Path(output_dir).expanduser()
    content, spec, load_error = _load_spec(spec_file)
    if load_error is not None:
        validation = {
            "spec_hash": _sha256_bytes(content) if content is not None else None,
            "context": {
                "run_id": None,
                "contract_id": None,
                "contract_ids": [],
                "required_contract_ids": [],
                "capability_enforcement": {},
                "data_state": None,
                "execution_mode": None,
                "execution_environment": None,
                "profile": None,
                "sample_accession": None,
                "data_license": None,
                "parameters": {},
                "inputs": [],
                "tools": [],
                "databases": [],
                "container": {
                    "runtime": None,
                    "resolved_runtime": None,
                    "image": None,
                    "image_digest": None,
                    "enforced": False,
                    "probe": None,
                },
                "pairing": {},
                "quality_table": None,
                "paths": {},
                "negative_controls": [],
                "normalization": {"text": []},
                "tolerances": {"absolute": 0.0, "relative": 0.0},
                "acceptance": {},
            },
            "identity": {"spec_sha256": _sha256_bytes(content) if content is not None else None},
            "blockers": [
                {
                    "gate": "P1a-G0",
                    "code": "spec_load_failed",
                    "subject": "spec",
                    "message": load_error,
                }
            ],
            "ready": False,
        }
    else:
        validation = validate_spec(spec, spec_file, spec_bytes=content)
        expected_synthetic = validation["context"]["data_state"] == "synthetic_contract_test"
        if synthetic_contract_test != expected_synthetic:
            _add_blocker(
                validation["blockers"],
                "P1a-G0",
                "synthetic_mode_mismatch",
                "synthetic_contract_test",
                "The synthetic_contract_test flag must match spec.data_state.",
            )
            validation["ready"] = False
    if resume:
        resumed = _try_resume(
            destination, validation, synthetic_contract_test=synthetic_contract_test
        )
        if resumed is not None:
            return resumed
    _ensure_new_output_dir(destination)
    report = _base_report(validation, spec_file, synthetic_contract_test=synthetic_contract_test)
    report["output_dir"] = str(destination.resolve(strict=False))
    if not validation["ready"]:
        for gate in GATE_NAMES[2:7]:
            report["gates"][gate] = _gate(
                "blocked", "preregistration or inventory gates did not pass"
            )
        report["failure_class"] = "InventoryBlocked"
        report["failure_classes"] = ["InventoryBlocked"]
        _write_validation_artifacts(destination, report, validation, spec_file, content)
        print(f"MAG pilot status: {report['status']}")
        print(f"Report: {destination / 'mag_pilot_report.json'}")
        return 2
    if not allow_execute:
        report["status"] = "blocked"
        report["pass_scope"] = None
        report["evidence_level"] = "none"
        report["gates"]["P1a-G2"] = _gate("blocked", "--allow-execute was not supplied")
        for gate in GATE_NAMES[3:7]:
            report["gates"][gate] = _gate("blocked", "execution was not authorized")
        _add_blocker(
            report["blockers"],
            "P1a-G2",
            "execution_not_authorized",
            "cli",
            "--allow-execute is required.",
        )
        report["failure_class"] = "AuthorizationMissing"
        report["failure_classes"] = ["AuthorizationMissing"]
        _write_validation_artifacts(destination, report, validation, spec_file, content)
        print(f"MAG pilot status: {report['status']}")
        print(f"Report: {destination / 'mag_pilot_report.json'}")
        return 2

    report["gates"]["P1a-G2"] = _gate("pass", "--allow-execute supplied after P1a-G0/P1a-G1 passed")
    report["execution_authorized"] = True
    protected = _protected_paths(validation, spec_file)
    _check_output_root(destination, protected)
    if report["execution_mode"] == "container":
        try:
            probe = _probe_container(validation["context"]["container"])
        except Exception as exc:
            probe = {
                "status": "failed",
                "checked_at": _utc_now(),
                "error": f"{type(exc).__name__}: {exc}",
            }
        report["container"]["probe"] = probe
        write_json_output(destination / "container_probe.json", probe, input_paths=protected)
        if probe["status"] != "verified":
            report["status"] = "blocked"
            report["execution_authorized"] = False
            report["pass_scope"] = None
            report["evidence_level"] = "none"
            report["gates"]["P1a-G2"] = _gate("blocked", "container runtime/image probe failed")
            for gate in GATE_NAMES[3:7]:
                report["gates"][gate] = _gate("blocked", "container runtime/image probe failed")
            _add_blocker(
                report["blockers"],
                "P1a-G2",
                "container_probe_failed",
                "container",
                "Declared runtime version or digest-pinned image could not be verified.",
            )
            report["failure_class"] = "ContainerProbeFailed"
            report["failure_classes"] = ["ContainerProbeFailed"]
            _write_validation_artifacts(destination, report, validation, spec_file, content)
            print(f"MAG pilot status: {report['status']}")
            print(f"Report: {destination / 'mag_pilot_report.json'}")
            return 2
    if content is not None:
        write_text_output(
            destination / "preregistration.json",
            content.decode("utf-8-sig"),
            input_paths=protected,
        )
    write_json_output(
        destination / "mag_pilot_started.json",
        {
            "schema": REPORT_SCHEMA,
            "status": "running",
            "created_at": _utc_now(),
            "identity": validation["identity"],
            "synthetic_contract_test": synthetic_contract_test,
            "gates": report["gates"],
        },
        input_paths=protected,
    )
    run_dirs: dict[str, Path] = {}
    protected_ok = True
    for kind in PATH_KINDS:
        run_dir = destination / kind
        run_dirs[kind] = run_dir
        path_record = report["paths"][kind]
        argv = _execution_argv(path_record["argv"], run_dir, validation)
        execution = _execute_command(
            argv,
            run_dir,
            timeout_seconds=path_record["timeout_seconds"],
            protected=protected,
            execution_mode=report["execution_mode"],
            execution_environment=report["execution_environment"],
            container=report["container"] if report["execution_mode"] == "container" else None,
            declared_argv=path_record["argv"],
        )
        if execution["error"] is not None:
            _record_failure(
                report,
                execution["error"]["type"],
                f"{kind}: {execution['error']['message']}",
            )
        execution["outputs"] = _inventory_outputs(kind, path_record, run_dir, report)
        report["execution"]["paths"][kind] = execution
        report["output_inventory"][kind] = execution["outputs"]
        integrity = _protected_integrity_check(validation, spec_file, stage=f"after:{kind}")
        report["protected_integrity_checks"].append(integrity)
        if integrity["status"] != "passed":
            protected_ok = False
            _record_failure(
                report,
                "ProtectedInputMismatch",
                f"Protected identity changed after {kind}: " + "; ".join(integrity["errors"]),
            )
            break
    if protected_ok:
        _check_quality_table(report, run_dirs)
        report["comparison"] = compare_declared_outputs(report, run_dirs, spec_file.parent)
        for comparison in report["comparison"]:
            if not comparison["passed"] and comparison["failure_class"]:
                _record_failure(
                    report,
                    comparison["failure_class"],
                    f"Output comparison {comparison['name']!r} failed.",
                )
        _check_project_bundle(report, destination)
        _run_negative_controls(report, destination, protected, validation)
        corrupt_control = _run_corrupt_bundle_control(report, destination)
        report["execution"]["negative_controls"]["corrupt-bundle"] = corrupt_control
        tamper_control = next(
            item for item in report["negative_controls"] if item["name"] == "tamper-resume"
        )
        report["execution"]["negative_controls"]["tamper-resume"] = {
            "kind": "harness",
            "expected_reason": tamper_control["expected_reason"],
            "passed": False,
            "status": "pending",
        }
        _aggregate_raw_logs(report)
        _register_output_resources(report, destination)
        _finalize_report(report)
        _write_final_report(destination, report, validation, spec_file)
        report["execution"]["negative_controls"]["tamper-resume"] = _run_tamper_resume_control(
            report, destination, validation, synthetic_contract_test=synthetic_contract_test
        )
    final_integrity = _protected_integrity_check(validation, spec_file, stage="before:final")
    report["protected_integrity_checks"].append(final_integrity)
    if final_integrity["status"] != "passed":
        protected_ok = False
        _record_failure(
            report,
            "ProtectedInputMismatch",
            "Protected identity changed before final pass: " + "; ".join(final_integrity["errors"]),
        )
    _aggregate_raw_logs(report)
    _register_output_resources(report, destination)
    status = _finalize_report(report)
    _write_final_report(destination, report, validation, spec_file)
    print(f"MAG pilot status: {status}")
    print(f"Report: {destination / 'mag_pilot_report.json'}")
    return {"passed": 0, "failed": 1, "blocked": 2}[status]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    validate = subparsers.add_parser(
        "validate", help="validate preregistration without executing commands"
    )
    validate.add_argument("--spec", type=Path, required=True)
    validate.add_argument("--output-dir", type=Path, required=True)
    run = subparsers.add_parser(
        "run", help="execute three paths only after P1a-G0/P1a-G1 and explicit authorization"
    )
    run.add_argument("--spec", type=Path, required=True)
    run.add_argument("--output-dir", type=Path, required=True)
    run.add_argument("--allow-execute", action="store_true")
    run.add_argument(
        "--synthetic-contract-test",
        action="store_true",
        help="required when spec.data_state is synthetic_contract_test; never real pilot evidence",
    )
    run.add_argument(
        "--resume",
        action="store_true",
        help="reuse a terminal report only when identity and artifact hashes still match",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "validate":
            return validate_pilot(args.spec, args.output_dir)
        return run_pilot(
            args.spec,
            args.output_dir,
            allow_execute=args.allow_execute,
            resume=args.resume,
            synthetic_contract_test=args.synthetic_contract_test,
        )
    except (PilotError, FileExistsError, OSError, ValueError) as exc:
        print(f"mag_pilot: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
