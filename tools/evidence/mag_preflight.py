"""Fail-closed preflight for the pinned short-read MAG profile matrix.

The preflight inventories local executables and reference databases, records
executable SHA256 and version-probe output, and writes a machine-readable report.
It never runs a MAG workflow and never treats a successful probe as scientific
validation. Missing tools or databases produce a blocked report and non-zero
exit status.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import platform
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from ._safe_write import write_json_output, write_text_output

SCHEMA = "thetaverse.mag-preflight/v1"


@dataclass(frozen=True)
class ToolSpec:
    name: str
    version_args: tuple[str, ...]
    required: bool = True


TOOL_SPECS = {
    "fastp": ToolSpec("fastp", ("--version",)),
    "megahit": ToolSpec("megahit", ("--version",)),
    "metabat2": ToolSpec("metabat2", ("--help",)),
    "checkm2": ToolSpec("checkm2", ("--version",)),
    "coverm": ToolSpec("coverm", ("--version",)),
    "gtdbtk": ToolSpec("gtdbtk", ("--version",)),
    "drep": ToolSpec("drep", ("--help",)),
    "prodigal": ToolSpec("prodigal", ("-v",)),
    "gunc": ToolSpec("gunc", ("--version",)),
    "bowtie2": ToolSpec("bowtie2", ("--version",)),
    "bowtie2-build": ToolSpec("bowtie2-build", ("--version",)),
    "samtools": ToolSpec("samtools", ("--version",)),
    "jgi_summarize_bam_contig_depths": ToolSpec("jgi_summarize_bam_contig_depths", ("--help",)),
}

DATABASE_SPECS = {
    "gtdbtk": {"env": ("GTDBTK_DATA_PATH",), "required": True},
    "checkm2": {"env": ("CHECKM2_DATA_PATH", "CHECKM2DB"), "required": True},
    "gunc": {"env": ("GUNC_DB",), "required": True},
}

TOOL_ALIASES = {
    "drep": ("dRep", "drep"),
}

WORKFLOW_B_EXTRA_TOOLS = (
    "bowtie2",
    "bowtie2-build",
    "samtools",
    "jgi_summarize",
    "maxbin",
    "concoct",
    "das_tool",
    "quast",
    "diamond",
    "hmmscan",
    "mmseqs2",
    "r",
    "pullseq",
)
WORKFLOW_B_EXTRA_DATABASES = ("host_reference", "arg", "mge", "cazyme")

PROFILES = {
    "short_read_single": {
        "description": "One sample assembled and binned independently.",
        "binning_mode": "single_sample",
        "steps": [
            "fastp",
            "megahit",
            "bowtie2-build",
            "bowtie2",
            "samtools",
            "jgi_summarize_bam_contig_depths",
            "metabat2",
            "checkm2",
            "drep",
            "coverm",
            "gtdbtk",
            "prodigal",
            "gunc",
        ],
        "databases": ["gtdbtk", "checkm2", "gunc"],
    },
    "short_read_multi": {
        "description": "Multiple samples co-assembled and binned with explicit sample scope.",
        "binning_mode": "multi_sample",
        "steps": [
            "fastp",
            "megahit",
            "bowtie2-build",
            "bowtie2",
            "samtools",
            "jgi_summarize_bam_contig_depths",
            "metabat2",
            "checkm2",
            "drep",
            "coverm",
            "gtdbtk",
            "prodigal",
            "gunc",
        ],
        "databases": ["gtdbtk", "checkm2", "gunc"],
    },
}


def utc_now() -> str:
    return datetime.now(UTC).isoformat()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _database_directory_identity(path: Path) -> str:
    """Hash database-tree metadata without reading potentially large data files."""

    digest = hashlib.sha256(b"thetaverse.mag-preflight/database-tree-metadata/v1\0")
    entries = sorted(path.rglob("*"), key=lambda item: item.relative_to(path).as_posix())
    for entry in entries:
        relative = entry.relative_to(path).as_posix().encode("utf-8", errors="surrogateescape")
        stat = entry.lstat()
        digest.update(len(relative).to_bytes(8, "big"))
        digest.update(relative)
        if entry.is_symlink():
            digest.update(b"L")
            target = entry.readlink().as_posix().encode("utf-8", errors="surrogateescape")
            digest.update(len(target).to_bytes(8, "big"))
            digest.update(target)
        elif entry.is_dir():
            digest.update(b"D")
        elif entry.is_file():
            digest.update(b"F")
        else:
            raise ValueError(f"database tree contains a non-regular entry: {entry}")
        digest.update(str(stat.st_size).encode("ascii"))
        digest.update(str(stat.st_mtime_ns).encode("ascii"))
        digest.update(str(stat.st_ctime_ns).encode("ascii"))
    return digest.hexdigest()


def _explicit_paths(items: list[str]) -> dict[str, Path]:
    result: dict[str, Path] = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"expected NAME=PATH, got {item!r}")
        name, raw_path = item.split("=", 1)
        name = name.strip()
        if not name or not raw_path.strip():
            raise ValueError(f"expected NAME=PATH, got {item!r}")
        if name in result:
            raise ValueError(f"duplicate explicit path for {name}")
        result[name] = Path(raw_path).expanduser()
    return result


def _resolve_tool(name: str, explicit: dict[str, Path]) -> Path | None:
    if name in explicit:
        candidate = explicit[name]
        if candidate.is_file():
            return candidate
        return None
    for alias in TOOL_ALIASES.get(name, (name,)):
        found = shutil.which(alias)
        if found:
            return Path(found)
    return None


def _resolve_database(name: str, explicit: dict[str, Path]) -> Path | None:
    if name in explicit:
        candidate = explicit[name]
        return candidate if candidate.exists() else None
    for variable in DATABASE_SPECS[name]["env"]:
        value = os.environ.get(variable)
        if value:
            candidate = Path(value).expanduser()
            if candidate.exists():
                return candidate
    return None


def probe_tool(spec: ToolSpec, path: Path | None, *, timeout: float = 20.0) -> dict[str, Any]:
    if path is None:
        return {
            "name": spec.name,
            "required": spec.required,
            "status": "missing",
            "path": None,
            "sha256": None,
            "version": None,
            "version_args": list(spec.version_args),
            "returncode": None,
            "stdout": "",
            "stderr": "",
            "error": None,
        }
    record: dict[str, Any] = {
        "name": spec.name,
        "required": spec.required,
        "status": "found",
        "path": str(path.resolve()),
        "sha256": None,
        "version": None,
        "version_args": list(spec.version_args),
        "returncode": None,
        "stdout": "",
        "stderr": "",
        "error": None,
    }
    try:
        record["sha256"] = sha256_file(path)
        completed = subprocess.run(
            [str(path), *spec.version_args],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        record["returncode"] = completed.returncode
        record["stdout"] = completed.stdout[-4000:]
        record["stderr"] = completed.stderr[-4000:]
        combined = (completed.stdout + "\n" + completed.stderr).strip()
        record["version"] = combined.splitlines()[0][:500] if combined else None
        if completed.returncode != 0:
            record["status"] = "probe_failed"
            record["error"] = f"version probe exited {completed.returncode}"
    except (OSError, subprocess.TimeoutExpired) as exc:
        record["status"] = "probe_failed"
        record["error"] = f"{type(exc).__name__}: {exc}"
    return record


def probe_database(name: str, path: Path | None) -> dict[str, Any]:
    record: dict[str, Any] = {
        "name": name,
        "required": DATABASE_SPECS[name]["required"],
        "status": "missing" if path is None else "found",
        "path": str(path.resolve()) if path is not None else None,
        "version": None,
        "version_source": None,
        "error": None,
    }
    if path is None:
        return record
    if not path.exists():
        record["status"] = "missing"
        return record
    if path.is_file():
        record["path_type"] = "file"
        record["entry_count"] = 1
        if path.stat().st_size == 0:
            record["status"] = "invalid"
            record["error"] = "database file is empty"
            return record
        record["sha256"] = sha256_file(path)
        return record
    if not path.is_dir():
        record["status"] = "invalid"
        record["error"] = "database path is not a regular file or directory"
        return record
    record["path_type"] = "directory"
    try:
        record["tree_identity_sha256"] = _database_directory_identity(path)
        record["tree_identity_method"] = "filesystem_metadata_v1"
        entries = sorted(item.name for item in path.iterdir())
    except (OSError, ValueError) as exc:
        record["status"] = "invalid"
        record["error"] = f"could not inspect database directory: {exc}"
        return record
    record["entries"] = entries[:100]
    record["entry_count"] = len(entries)
    if not entries:
        record["status"] = "invalid"
        record["error"] = "database directory is empty"
        return record
    for marker in ("VERSION", "version.txt", "metadata/metadata.txt"):
        candidate = path / marker
        if candidate.is_file():
            record["version"] = candidate.read_text(encoding="utf-8", errors="replace")[
                :1000
            ].strip()
            record["version_source"] = marker
            break
    return record


def selected_profile_names(profile: str) -> list[str]:
    aliases = {
        "both": list(PROFILES),
        "single": ["short_read_single"],
        "multi": ["short_read_multi"],
    }
    if profile not in aliases:
        raise ValueError(f"unknown profile {profile!r}")
    return aliases[profile]


def build_preflight(
    *,
    profile: str = "both",
    tools: list[str] | None = None,
    databases: list[str] | None = None,
    probe: bool = True,
    container_digest: str | None = None,
    inputs: list[str] | None = None,
) -> dict[str, Any]:
    explicit_tools = _explicit_paths(tools or [])
    explicit_databases = _explicit_paths(databases or [])
    unknown_tools = sorted(set(explicit_tools) - set(TOOL_SPECS))
    unknown_databases = sorted(set(explicit_databases) - set(DATABASE_SPECS))
    if unknown_tools or unknown_databases:
        raise ValueError(
            f"unknown explicit paths: tools={unknown_tools}, databases={unknown_databases}"
        )

    profiles = selected_profile_names(profile)
    required_tools = sorted({step for name in profiles for step in PROFILES[name]["steps"]})
    required_databases = sorted({db for name in profiles for db in PROFILES[name]["databases"]})

    tool_records = {}
    for name in required_tools:
        path = _resolve_tool(name, explicit_tools)
        tool_records[name] = (
            probe_tool(TOOL_SPECS[name], path)
            if probe
            else {
                "name": name,
                "required": True,
                "status": "found" if path else "missing",
                "path": str(path.resolve()) if path else None,
                "sha256": sha256_file(path) if path else None,
                "version": None,
                "version_args": list(TOOL_SPECS[name].version_args),
                "returncode": None,
                "stdout": "",
                "stderr": "",
                "error": None,
            }
        )

    database_records = {
        name: probe_database(name, _resolve_database(name, explicit_databases))
        for name in required_databases
    }
    missing = sorted(
        {name for name, record in tool_records.items() if record["status"] == "missing"}
        | {name for name, record in database_records.items() if record["status"] == "missing"}
    )
    failed = sorted(
        {name for name, record in tool_records.items() if record["status"] == "probe_failed"}
        | {name for name, record in database_records.items() if record["status"] == "probe_failed"}
    )
    invalid = sorted(
        {name for name, record in database_records.items() if record["status"] == "invalid"}
    )
    input_records = []
    for raw_path in inputs or []:
        path = Path(raw_path).expanduser()
        if path.is_file() and path.stat().st_size > 0:
            input_records.append(
                {"path": str(path.resolve()), "sha256": sha256_file(path), "status": "found"}
            )
        elif path.is_file():
            input_records.append({"path": str(path.resolve()), "sha256": None, "status": "invalid"})
        else:
            input_records.append({"path": str(path.resolve()), "sha256": None, "status": "missing"})
    unique_input_paths = {record["path"] for record in input_records}
    unique_input_hashes = {
        record["sha256"] for record in input_records if record["status"] == "found"
    }
    inputs_inventory_complete = (
        len(input_records) >= 2
        and len(unique_input_paths) == len(input_records)
        and len(unique_input_hashes) == len(input_records)
        and all(record["status"] == "found" for record in input_records)
    )
    if not inputs_inventory_complete:
        missing = sorted(set(missing) | {"input_checksums"})
    if len(unique_input_hashes) != len([r for r in input_records if r["status"] == "found"]):
        invalid = sorted(set(invalid) | {"duplicate_input_contents"})
    if any(record["status"] == "invalid" for record in input_records):
        invalid = sorted(set(invalid) | {"input_files"})
    if container_digest is None:
        container_status = "not_recorded"
    elif (
        re.fullmatch(r"sha256:[0-9a-fA-F]{64}", container_digest)
        and len(set(container_digest.removeprefix("sha256:").lower())) > 1
    ):
        container_status = "declared"
    else:
        container_status = "invalid"
        invalid = sorted(set(invalid) | {"container_digest"})
    if not probe:
        missing = sorted(set(missing) | {"tool_probes"})
    status = (
        "blocked"
        if missing or failed or invalid or container_status != "declared"
        else "inventory_complete"
    )
    return {
        "schema": SCHEMA,
        "status": status,
        "execution_authorized": False,
        "scientific_evidence": False,
        "created_at": utc_now(),
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
            "python": platform.python_version(),
            "executable": sys.executable,
        },
        "selected_profiles": profiles,
        "profile_matrix": {name: PROFILES[name] for name in profiles},
        "tools": tool_records,
        "databases": database_records,
        "container": {
            "digest": container_digest,
            "status": container_status,
        },
        "inputs": input_records,
        "inputs_inventory_complete": inputs_inventory_complete,
        # Backward-compatible alias only; inventory completion is not readiness.
        "inputs_ready": inputs_inventory_complete,
        "unique_inputs": len(unique_input_hashes),
        "unique_input_paths": len(unique_input_paths),
        "probe_mode": "executed" if probe else "inventory_only",
        "workflow_b_dependencies": {
            "status": "not_inventoried",
            "tools": list(WORKFLOW_B_EXTRA_TOOLS),
            "databases": list(WORKFLOW_B_EXTRA_DATABASES),
        },
        "missing": missing,
        "probe_failed": failed,
        "invalid": invalid,
        "limits": [
            "An inventory_complete preflight requires executed tool probes, non-empty databases, a non-placeholder container digest and at least two distinct non-empty input checksums with distinct content.",
            "Inventory completion does not authorize execution and is not scientific evidence.",
            "Database structure, database version and read-pair/sample pairing are not validated by this inventory.",
            "Protected input, tool and database identities are revalidated after report writes; any change blocks inventory completion.",
            "Directory database identity uses filesystem metadata rather than full database-content hashes.",
            "P1a is not the complete Workflow B; additional Workflow B dependencies are listed but not inventoried.",
            "It does not establish wrapper fidelity, tool accuracy, biological validity or L3/L4 evidence.",
            "No MAG workflow was executed by this report.",
        ],
    }


def render_markdown(report: dict[str, Any]) -> str:
    lines = [
        "# MAG P1a preflight",
        "",
        f"Status: **{report['status']}**",
        "",
        f"Created at: {report['created_at']}",
        "",
        "## Profiles",
        "",
    ]
    for name in report["selected_profiles"]:
        profile = report["profile_matrix"][name]
        lines.append(f"- `{name}`: {profile['description']}")
    lines.extend(
        ["", "## Tools", "", "| Tool | Status | Version | SHA256 |", "| --- | --- | --- | --- |"]
    )
    for name, record in report["tools"].items():
        lines.append(
            f"| `{name}` | {record['status']} | {record.get('version') or 'not recorded'} | "
            f"`{record.get('sha256') or 'not recorded'}` |"
        )
    lines.extend(
        ["", "## Databases", "", "| Database | Status | Version source |", "| --- | --- | --- |"]
    )
    for name, record in report["databases"].items():
        lines.append(
            f"| `{name}` | {record['status']} | {record.get('version_source') or 'not recorded'} |"
        )
    if report["missing"]:
        lines.extend(["", "Missing: " + ", ".join(f"`{name}`" for name in report["missing"])])
    if report["probe_failed"]:
        lines.append("Probe failed: " + ", ".join(f"`{name}`" for name in report["probe_failed"]))
    if report.get("invalid"):
        lines.append("Invalid items: " + ", ".join(f"`{name}`" for name in report["invalid"]))
    lines.extend(["", "## Container and inputs", ""])
    lines.append(
        f"- Container digest: {report['container']['digest'] or 'not recorded'} ({report['container']['status']})"
    )
    lines.append(f"- Inputs inventory complete: {report['inputs_inventory_complete']}")
    lines.append(f"- Unique inputs: {report['unique_inputs']}")
    lines.append(f"- Unique input paths: {report['unique_input_paths']}")
    lines.append(f"- Probe mode: {report['probe_mode']}")
    lines.append(f"- Execution authorized: {str(report['execution_authorized']).lower()}")
    lines.append(f"- Scientific evidence: {str(report['scientific_evidence']).lower()}")
    for item in report["inputs"]:
        lines.append(f"- Input `{item['path']}`: {item['status']} {item['sha256'] or ''}")
    lines.extend(["", "## Workflow B gap", ""])
    lines.append("- Status: not inventoried")
    lines.append("- Additional tools: " + ", ".join(report["workflow_b_dependencies"]["tools"]))
    lines.append(
        "- Additional databases: " + ", ".join(report["workflow_b_dependencies"]["databases"])
    )
    lines.extend(["", "## Evidence boundary", ""])
    lines.extend(f"- {item}" for item in report["limits"])
    return "\n".join(lines) + "\n"


def _protected_inventory(
    report: dict[str, Any],
    *,
    inputs: list[str],
    tools: list[str],
    databases: list[str],
) -> tuple[tuple[Path, ...], tuple[Path, ...]]:
    input_paths = [Path(item).expanduser() for item in inputs]
    tool_paths = list(_explicit_paths(tools).values())
    database_paths = list(_explicit_paths(databases).values())
    for record in report["tools"].values():
        path = record.get("path")
        if path:
            tool_paths.append(Path(path))
    for record in report["databases"].values():
        path = record.get("path")
        if path:
            database_paths.append(Path(path))
    protected = tuple(
        dict.fromkeys(
            path.resolve(strict=False) for path in (*input_paths, *tool_paths, *database_paths)
        )
    )
    protected_roots = tuple(
        dict.fromkeys(
            path.resolve(strict=False)
            for path in (
                *(path.parent for path in input_paths),
                *(path.parent for path in tool_paths),
                *database_paths,
                *(path for path in protected if path.is_dir()),
            )
        )
    )
    return protected, protected_roots


def _check_output_paths(
    output_dir: Path,
    outputs: tuple[Path, Path],
    protected: tuple[Path, ...],
    protected_roots: tuple[Path, ...],
) -> None:
    if output_dir.is_symlink():
        raise ValueError(f"refusing symlink output directory: {output_dir}")
    if output_dir.exists() and not output_dir.is_dir():
        raise ValueError(f"output path is not a directory: {output_dir}")
    resolved_output_dir = output_dir.resolve(strict=False)
    for root in protected_roots:
        if resolved_output_dir.is_relative_to(root):
            raise ValueError(f"output directory must not be inside a protected path: {root}")
    for output in outputs:
        resolved_output = output.resolve(strict=False)
        for path in protected:
            if resolved_output == path:
                raise ValueError(f"output must not overwrite input: {output}")
            try:
                if output.exists() and path.exists() and output.samefile(path):
                    raise ValueError(f"output must not overwrite input: {output}")
            except OSError:
                continue


def _protected_identity_errors(report: dict[str, Any]) -> list[str]:
    errors: list[str] = []

    def check_file(path: Path, expected: str, label: str) -> None:
        try:
            if not path.is_file():
                errors.append(f"{label} is no longer a regular file: {path}")
            elif sha256_file(path) != expected:
                errors.append(f"{label} identity changed: {path}")
        except OSError as exc:
            errors.append(f"{label} identity could not be revalidated: {path}: {exc}")

    for record in report["inputs"]:
        if record.get("path") and record.get("sha256"):
            check_file(Path(record["path"]), record["sha256"], "input")
    for name, record in report["tools"].items():
        if record.get("path") and record.get("sha256"):
            check_file(Path(record["path"]), record["sha256"], f"tool {name}")
    for name, record in report["databases"].items():
        path_value = record.get("path")
        if not path_value:
            continue
        path = Path(path_value)
        if record.get("path_type") == "file" and record.get("sha256"):
            check_file(path, record["sha256"], f"database {name}")
        elif record.get("path_type") == "directory" and record.get("tree_identity_sha256"):
            try:
                if not path.is_dir():
                    errors.append(f"database {name} is no longer a directory: {path}")
                elif _database_directory_identity(path) != record["tree_identity_sha256"]:
                    errors.append(f"database {name} identity changed: {path}")
            except (OSError, ValueError) as exc:
                errors.append(f"database {name} identity could not be revalidated: {path}: {exc}")
    return errors


def _write_reports(
    output_dir: Path,
    report: dict[str, Any],
    protected: tuple[Path, ...],
    *,
    force: bool,
) -> None:
    write_json_output(
        output_dir / "mag_preflight.json",
        report,
        input_paths=protected,
        force=force,
    )
    write_text_output(
        output_dir / "mag_preflight.md",
        render_markdown(report),
        input_paths=protected,
        force=force,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--profile", choices=("single", "multi", "both"), default="both")
    parser.add_argument("--tool", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--database", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--container-digest", default=None)
    parser.add_argument("--input", action="append", default=[], metavar="PATH")
    parser.add_argument(
        "--no-probe", action="store_true", help="inventory paths without running version commands"
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    report = build_preflight(
        profile=args.profile,
        tools=args.tool,
        databases=args.database,
        probe=not args.no_probe,
        container_digest=args.container_digest,
        inputs=args.input,
    )
    protected, protected_roots = _protected_inventory(
        report,
        inputs=args.input,
        tools=args.tool,
        databases=args.database,
    )
    outputs = (args.output_dir / "mag_preflight.json", args.output_dir / "mag_preflight.md")
    _check_output_paths(args.output_dir, outputs, protected, protected_roots)
    _write_reports(args.output_dir, report, protected, force=args.force)

    identity_errors = _protected_identity_errors(report)
    if identity_errors:
        report["status"] = "blocked"
        report["invalid"] = sorted(set(report["invalid"]) | {"protected_identity_changed"})
        report["protected_identity_errors"] = identity_errors
        _check_output_paths(args.output_dir, outputs, protected, protected_roots)
        _write_reports(args.output_dir, report, protected, force=True)
    print(f"MAG preflight status: {report['status']}")
    print(f"Report: {args.output_dir / 'mag_preflight.json'}")
    return 0 if report["status"] == "inventory_complete" else 2


if __name__ == "__main__":
    raise SystemExit(main())
