"""Shared, science-free contracts for the synthetic E4 fastp harness."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import sys
from dataclasses import dataclass
from datetime import UTC
from pathlib import Path
from typing import Any

from . import fake_fastp

SCHEMA = "thetaverse.e4.contract-evidence/v1"
FIXTURE_READS = (
    ("synthetic_pair_001", "ACGTACGTACGT", "IIIIIIIIIIII", "GGCATGCAATGC", "IIIIIIIIIIII"),
    ("synthetic_pair_002", "TTGGCCAATTGG", "IIIIIIIIIIII", "AACCGGTTAACC", "IIIIIIIIIIII"),
    ("synthetic_pair_003", "CGTACCGTAATG", "IIIIIIIIIIII", "TTACGGAATCGT", "IIIIIIIIIIII"),
    ("synthetic_pair_004", "AAACCCGGGTTT", "IIIIIIIIIIII", "CCCGGGAAATTT", "IIIIIIIIIIII"),
)
LOGICAL_OUTPUTS = ("clean_r1", "clean_r2", "html_report", "json_report")
OUTPUT_SUFFIXES = {
    "clean_r1": "R1.clean.fastq",
    "clean_r2": "R2.clean.fastq",
    "html_report": "fastp.html",
    "json_report": "fastp.json",
}


@dataclass(frozen=True)
class FastqShape:
    """IDs, order, and shape of one paired-end FASTQ result."""

    r1_ids: tuple[str, ...]
    r2_ids: tuple[str, ...]
    r1_lengths: tuple[int, ...]
    r2_lengths: tuple[int, ...]
    records: int
    bases: int

    def as_dict(self) -> dict[str, Any]:
        return {
            "r1_ids": list(self.r1_ids),
            "r2_ids": list(self.r2_ids),
            "r1_lengths": list(self.r1_lengths),
            "r2_lengths": list(self.r2_lengths),
            "records": self.records,
            "bases": self.bases,
        }


@dataclass
class OutputInspection:
    """Result of checking required fastp outputs without scientific inference."""

    ok: bool
    errors: list[str]
    output_paths: dict[str, Path]
    shape: FastqShape | None = None
    semantics: dict[str, Any] | None = None
    json_keys: list[str] | None = None

    def as_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "errors": self.errors,
            "outputs": {name: str(path) for name, path in self.output_paths.items()},
            "shape": self.shape.as_dict() if self.shape is not None else None,
            "missing_value_unit_semantics": self.semantics,
            "json_keys": self.json_keys,
        }


def sha256_bytes(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def utc_now() -> str:
    from datetime import datetime

    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def write_json(path: Path, payload: Any) -> None:
    """Write deterministic, UTF-8 JSON without following a symlink."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():
        raise ValueError(f"refusing symlink output: {path}")
    temporary = path.with_name(f".{path.name}.tmp")
    if temporary.exists() or temporary.is_symlink():
        temporary.unlink()
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def create_fixture(input_dir: Path) -> dict[str, Any]:
    """Create and fingerprint the immutable synthetic paired-end fixture."""
    input_dir.mkdir(parents=True, exist_ok=True)
    r1_lines: list[str] = []
    r2_lines: list[str] = []
    for pair_id, sequence_1, quality_1, sequence_2, quality_2 in FIXTURE_READS:
        r1_lines.extend((f"@{pair_id}/1", sequence_1, "+", quality_1))
        r2_lines.extend((f"@{pair_id}/2", sequence_2, "+", quality_2))
    reads_1 = input_dir / "R1.fastq"
    reads_2 = input_dir / "R2.fastq"
    reads_1.write_text("\n".join(r1_lines) + "\n", encoding="utf-8", newline="\n")
    reads_2.write_text("\n".join(r2_lines) + "\n", encoding="utf-8", newline="\n")
    reads_1.chmod(stat.S_IREAD)
    reads_2.chmod(stat.S_IREAD)
    payload = {
        "synthetic": True,
        "purpose": "E4 executable contract fixture; not biological input or validation",
        "layout": "paired-end FASTQ, four pairs, /1 and /2 IDs in matching order",
        "identity_transform": True,
        "reads_1": {
            "path": reads_1.name,
            "sha256": sha256_file(reads_1),
            "bytes": reads_1.stat().st_size,
        },
        "reads_2": {
            "path": reads_2.name,
            "sha256": sha256_file(reads_2),
            "bytes": reads_2.stat().st_size,
        },
    }
    write_json(input_dir / "fixture.json", payload)
    return payload


def input_hashes(input_dir: Path) -> dict[str, str]:
    return {
        "R1.fastq": sha256_file(input_dir / "R1.fastq"),
        "R2.fastq": sha256_file(input_dir / "R2.fastq"),
    }


def _windows_launcher_command() -> tuple[str, str]:
    """Return a cmd-safe Python command and its provenance record."""

    if sys.executable.isascii():
        return f'"{sys.executable}"', sys.executable
    py = shutil.which("py")
    if py and py.isascii():
        return f'"{py}" -3.12', f"{py} -3.12"
    python = shutil.which("python")
    if python and python.isascii():
        return f'"{python}"', python
    raise RuntimeError("no ASCII-safe Python launcher is available for the Windows fake tool")


def install_fake_fastp(bin_dir: Path) -> tuple[Path, dict[str, Any]]:
    """Install a deterministic fake executable and return it plus fingerprints."""
    bin_dir.mkdir(parents=True, exist_ok=True)
    source = Path(fake_fastp.__file__).resolve()
    script = bin_dir / "fake_fastp.py"
    shutil.copyfile(source, script)
    if os.name == "nt":
        launcher = bin_dir / "fastp.bat"
        # cmd.exe decodes batch files with the OEM code page. Keep both the
        # script path and interpreter command ASCII-safe; a virtual environment
        # can itself live below a non-ASCII checkout path.
        interpreter, interpreter_record = _windows_launcher_command()
        launcher.write_text(f'@{interpreter} -X utf8 "%~dp0fake_fastp.py" %*\r\n', encoding="utf-8")
        executable = launcher
    else:
        executable = bin_dir / "fastp"
        content = script.read_text(encoding="utf-8").splitlines()
        if content and content[0].startswith("#!"):
            content[0] = f"#!{sys.executable}"
        executable.write_text("\n".join(content) + "\n", encoding="utf-8", newline="\n")
        executable.chmod(0o755)
        interpreter_record = sys.executable
    return executable, {
        "executable": str(executable.resolve()),
        "executable_sha256": sha256_file(executable),
        "script": str(script.resolve()),
        "script_sha256": sha256_file(script),
        "launcher_interpreter": interpreter_record,
    }


def parse_fastq_shape(reads_1: Path, reads_2: Path) -> FastqShape:
    r1 = fake_fastp.parse_fastq(reads_1)
    r2 = fake_fastp.parse_fastq(reads_2)
    fake_fastp.validate_pair(r1, r2)
    return FastqShape(
        r1_ids=tuple(record["id"] for record in r1),
        r2_ids=tuple(record["id"] for record in r2),
        r1_lengths=tuple(len(record["sequence"]) for record in r1),
        r2_lengths=tuple(len(record["sequence"]) for record in r2),
        records=len(r1) + len(r2),
        bases=sum(len(record["sequence"]) for record in [*r1, *r2]),
    )


def semantic_projection(payload: dict[str, Any]) -> dict[str, Any]:
    """Project explicit missing-value and unit sentinels from a fake report."""
    metrics = payload.get("metrics")
    if not isinstance(metrics, dict):
        raise ValueError("synthetic JSON report has no metrics object")
    required = {
        "total_reads": ("value", "unit", "missing"),
        "duplication_rate": ("value", "unit", "missing", "missing_reason"),
        "adapter_trimmed_reads": ("value", "unit", "missing"),
    }
    projection: dict[str, Any] = {}
    for name, fields in required.items():
        metric = metrics.get(name)
        if not isinstance(metric, dict):
            raise ValueError(f"synthetic JSON report missing metric: {name}")
        missing_fields = [field for field in fields if field not in metric]
        if missing_fields:
            raise ValueError(
                f"synthetic JSON metric {name} is missing explicit fields: {', '.join(missing_fields)}"
            )
        projection[name] = {field: metric[field] for field in fields}
    return projection


def inspect_outputs(
    run_dir: Path,
    *,
    synthetic: bool,
    require_nonempty_reads: bool = False,
) -> OutputInspection:
    """Check presence, parsability, IDs/order/shape, and report semantics."""
    paths = {name: run_dir / "outputs" / suffix for name, suffix in OUTPUT_SUFFIXES.items()}
    errors: list[str] = []
    for name, path in paths.items():
        if not path.is_file():
            errors.append(f"missing required output: {name} ({path})")
        elif name in {"html_report", "json_report"} and path.stat().st_size == 0:
            errors.append(f"empty required report: {name} ({path})")
    if errors:
        return OutputInspection(False, errors, paths)

    shape: FastqShape | None = None
    semantics: dict[str, Any] | None = None
    json_keys: list[str] | None = None
    try:
        shape = parse_fastq_shape(paths["clean_r1"], paths["clean_r2"])
        if require_nonempty_reads and shape.records == 0:
            errors.append("synthetic normal run produced zero cleaned records")
    except Exception as exc:  # validator boundary: report all malformed output classes
        errors.append(f"invalid paired FASTQ output: {type(exc).__name__}: {exc}")

    try:
        payload = json.loads(paths["json_report"].read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            raise ValueError("JSON report root is not an object")
        json_keys = sorted(payload)
        if synthetic:
            if payload.get("synthetic_contract") is not True:
                errors.append("JSON report is not marked as synthetic contract evidence")
            if payload.get("biological_qc_performed") is not False:
                errors.append("JSON report must state biological_qc_performed=false")
            semantics = semantic_projection(payload)
    except Exception as exc:
        errors.append(f"invalid JSON report: {type(exc).__name__}: {exc}")

    try:
        html_text = paths["html_report"].read_text(encoding="utf-8")
        if synthetic and "Synthetic E4 contract report" not in html_text:
            errors.append("HTML report is not marked as synthetic contract evidence")
    except Exception as exc:
        errors.append(f"invalid HTML report: {type(exc).__name__}: {exc}")

    return OutputInspection(not errors, errors, paths, shape, semantics, json_keys)


def normalization_spec() -> dict[str, Any]:
    """The only normalization permitted before cross-path SHA256 comparison."""
    return {
        "declared_before_runs": True,
        "fastq": {"operation": "identity", "detail": "byte-for-byte; no normalization"},
        "json": {
            "operation": "parse_json_then_replace_declared_path_prefixes",
            "replace": {
                "input_dir": "<INPUT_DIR>",
                "run_dir": "<RUN_DIR>",
            },
            "remove_keys": [],
            "serialization": "UTF-8 JSON, sort_keys=true, separators=(',', ':'), ensure_ascii=false",
        },
        "html": {
            "operation": "utf8_then_replace_declared_path_prefixes",
            "replace": {
                "input_dir": "<INPUT_DIR>",
                "run_dir": "<RUN_DIR>",
            },
            "remove_keys": [],
        },
        "not_normalized": [
            "read IDs",
            "read order",
            "read lengths",
            "record counts",
            "null versus zero",
            "missing-value reasons",
            "unit strings",
            "metric values",
            "exit codes",
            "argv values except path placeholders used only for argument comparison",
        ],
    }


def _replace_path_prefixes(value: str, input_dir: Path, run_dir: Path) -> str:
    replacements = (
        (str(run_dir), "<RUN_DIR>"),
        (run_dir.as_posix(), "<RUN_DIR>"),
        (str(input_dir), "<INPUT_DIR>"),
        (input_dir.as_posix(), "<INPUT_DIR>"),
    )
    for raw, placeholder in replacements:
        value = value.replace(raw, placeholder)
    return value


def _normalize_json_value(value: Any, input_dir: Path, run_dir: Path) -> Any:
    if isinstance(value, str):
        return _replace_path_prefixes(value, input_dir, run_dir)
    if isinstance(value, list):
        return [_normalize_json_value(item, input_dir, run_dir) for item in value]
    if isinstance(value, dict):
        return {key: _normalize_json_value(item, input_dir, run_dir) for key, item in value.items()}
    return value


def normalized_bytes(path: Path, kind: str, input_dir: Path, run_dir: Path) -> bytes:
    if kind == "fastq":
        return path.read_bytes()
    if kind == "json":
        payload = json.loads(path.read_text(encoding="utf-8"))
        normalized = _normalize_json_value(payload, input_dir, run_dir)
        return json.dumps(
            normalized,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        ).encode("utf-8")
    if kind == "html":
        return _replace_path_prefixes(path.read_text(encoding="utf-8"), input_dir, run_dir).encode(
            "utf-8"
        )
    raise ValueError(f"unknown normalization kind: {kind}")


def output_fingerprints(
    inspection: OutputInspection, input_dir: Path, run_dir: Path
) -> dict[str, Any]:
    kinds = {
        "clean_r1": "fastq",
        "clean_r2": "fastq",
        "html_report": "html",
        "json_report": "json",
    }
    fingerprints: dict[str, Any] = {}
    for name, path in inspection.output_paths.items():
        if not path.is_file():
            fingerprints[name] = {"path": str(path), "present": False}
            continue
        raw = path.read_bytes()
        try:
            normalized = normalized_bytes(path, kinds[name], input_dir, run_dir)
        except (OSError, UnicodeError, ValueError, TypeError) as exc:
            fingerprints[name] = {
                "path": str(path),
                "present": True,
                "bytes": len(raw),
                "raw_sha256": sha256_bytes(raw),
                "normalization": kinds[name],
                "normalization_error": f"{type(exc).__name__}: {exc}",
            }
            continue
        fingerprints[name] = {
            "path": str(path),
            "present": True,
            "bytes": len(raw),
            "raw_sha256": sha256_bytes(raw),
            "normalization": kinds[name],
            "normalized_bytes": len(normalized),
            "normalized_sha256": sha256_bytes(normalized),
        }
    return fingerprints


def canonical_required_args(argv: list[str], input_dir: Path, run_dir: Path) -> dict[str, str]:
    """Return required flag/value mapping with only path placeholders applied."""
    if len(argv) < 2:
        raise ValueError("argv does not contain a fastp command")
    args = argv[1:]
    if len(args) % 2:
        raise ValueError("fastp argv does not contain flag/value pairs")
    parsed: dict[str, str] = {}
    for offset in range(0, len(args), 2):
        flag, value = args[offset : offset + 2]
        if flag in parsed:
            raise ValueError(f"duplicate required argument: {flag}")
        parsed[flag] = value
    required = set(fake_fastp.VALUE_FLAGS)
    if set(parsed) != required:
        raise ValueError(
            f"required argument mismatch: expected {sorted(required)}, got {sorted(parsed)}"
        )
    canonical: dict[str, str] = {}
    for flag, value in parsed.items():
        if flag == "-w":
            canonical[flag] = value
            continue
        path = Path(value)
        try:
            relative_to_input = path.resolve().relative_to(input_dir.resolve())
        except ValueError:
            relative_to_input = None
        if relative_to_input is not None:
            canonical[flag] = f"<INPUT_DIR>/{relative_to_input.as_posix()}"
            continue
        try:
            relative_to_run = path.resolve().relative_to(run_dir.resolve())
        except ValueError:
            relative_to_run = None
        if relative_to_run is not None:
            canonical[flag] = f"<RUN_DIR>/{relative_to_run.as_posix()}"
            continue
        canonical[flag] = str(path.resolve())
    return canonical


def read_invocations(log_path: Path) -> list[dict[str, Any]]:
    if not log_path.is_file():
        return []
    events: list[dict[str, Any]] = []
    for line in log_path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            event = json.loads(line)
            if isinstance(event, dict):
                events.append(event)
    return events


def main_invocations(log_path: Path) -> list[dict[str, Any]]:
    return [
        event
        for event in read_invocations(log_path)
        if event.get("event") == "invoke" and "-i" in event.get("argv", [])
    ]


def main_exit_codes(log_path: Path) -> list[int]:
    return [
        int(event["returncode"])
        for event in read_invocations(log_path)
        if event.get("event") == "exit"
        and "-i" in event.get("argv", [])
        and isinstance(event.get("returncode"), int)
    ]
