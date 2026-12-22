"""Deterministic fake ``fastp`` used only by the E4 contract harness.

The executable validates the small paired-end FASTQ contract and performs an
explicit identity transform.  It does **not** implement quality filtering,
adapter trimming, duplication estimation, or any biological claim.

Modes are selected with ``E4_FAKE_FASTP_MODE``.  Every invocation, including
``--version``, is appended as JSON to ``E4_FAKE_FASTP_ARGV_LOG``.
"""

from __future__ import annotations

import hashlib
import html
import json
import os
import sys
from pathlib import Path
from typing import Any

VERSION = "fake-fastp 1.0.0 (synthetic E4 contract fixture)"
VALUE_FLAGS = ("-i", "-I", "-o", "-O", "-h", "-j", "-w")
READ_MODES = {
    "normal",
    "missing_reports",
    "missing_html_report",
    "missing_json_report",
    "empty_reports",
    "missing_output",
    "zero_exit_no_output",
}


class FakeFastpError(Exception):
    """A deterministic fixture contract violation."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_fastq(path: Path) -> list[dict[str, str]]:
    """Parse the deliberately small FASTQ subset used by the fixture."""
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise FakeFastpError(f"cannot read input {path}: {exc}") from exc
    if not lines:
        raise FakeFastpError(f"empty FASTQ input: {path}")
    if len(lines) % 4:
        raise FakeFastpError(f"FASTQ record is not four lines in {path}")
    records: list[dict[str, str]] = []
    for offset in range(0, len(lines), 4):
        header, sequence, plus, quality = lines[offset : offset + 4]
        if not header.startswith("@") or len(header) < 2:
            raise FakeFastpError(f"invalid FASTQ header at line {offset + 1} in {path}")
        if not plus.startswith("+"):
            raise FakeFastpError(f"invalid FASTQ plus line at line {offset + 3} in {path}")
        if not sequence:
            raise FakeFastpError(f"empty FASTQ sequence at line {offset + 2} in {path}")
        if len(sequence) != len(quality):
            raise FakeFastpError(f"sequence/quality length mismatch at line {offset + 2} in {path}")
        records.append(
            {
                "id": header[1:].split()[0],
                "header": header,
                "sequence": sequence,
                "plus": plus,
                "quality": quality,
            }
        )
    return records


def parse_args(argv: list[str]) -> dict[str, str]:
    if len(argv) % 2:
        raise FakeFastpError("every fake-fastp option must have one value")
    parsed: dict[str, str] = {}
    for offset in range(0, len(argv), 2):
        flag, value = argv[offset : offset + 2]
        if flag not in VALUE_FLAGS:
            raise FakeFastpError(f"unsupported fake-fastp option: {flag}")
        if flag in parsed:
            raise FakeFastpError(f"duplicate fake-fastp option: {flag}")
        if not value:
            raise FakeFastpError(f"empty value for fake-fastp option: {flag}")
        parsed[flag] = value
    required = set(VALUE_FLAGS)
    missing = sorted(required.difference(parsed))
    if missing:
        raise FakeFastpError(f"missing required fake-fastp options: {', '.join(missing)}")
    try:
        threads = int(parsed["-w"])
    except ValueError as exc:
        raise FakeFastpError("-w must be a positive integer") from exc
    if threads < 1:
        raise FakeFastpError("-w must be a positive integer")
    paths = [Path(parsed[flag]).resolve() for flag in VALUE_FLAGS if flag != "-w"]
    if len(set(paths)) != len(paths):
        raise FakeFastpError("inputs, outputs, and reports must use distinct paths")
    return parsed


def validate_pair(r1: list[dict[str, str]], r2: list[dict[str, str]]) -> None:
    if len(r1) != len(r2):
        raise FakeFastpError("paired FASTQ inputs have different record counts")
    for index, (left, right) in enumerate(zip(r1, r2, strict=True), start=1):
        left_id = left["id"]
        right_id = right["id"]
        if not left_id.endswith("/1") or not right_id.endswith("/2"):
            raise FakeFastpError(f"paired record {index} must end in /1 and /2")
        if left_id[:-2] != right_id[:-2]:
            raise FakeFastpError(f"paired record {index} IDs or order differ")


def report_payload(
    parsed: dict[str, str], r1: list[dict[str, str]], r2: list[dict[str, str]]
) -> dict[str, Any]:
    paths = {flag: str(Path(parsed[flag]).resolve()) for flag in VALUE_FLAGS if flag != "-w"}
    records = len(r1) + len(r2)
    bases = sum(len(record["sequence"]) for record in [*r1, *r2])
    return {
        "synthetic_contract": True,
        "tool": "fake-fastp",
        "tool_version": VERSION,
        "identity_transform": True,
        "biological_qc_performed": False,
        "paths": paths,
        "inputs": {
            "reads_1_sha256": sha256_file(Path(parsed["-i"])),
            "reads_2_sha256": sha256_file(Path(parsed["-I"])),
        },
        "shape": {
            "read_pairs": len(r1),
            "records": records,
            "bases": bases,
            "r1_lengths": [len(record["sequence"]) for record in r1],
            "r2_lengths": [len(record["sequence"]) for record in r2],
        },
        "metrics": {
            "total_reads": {"value": records, "unit": "reads", "missing": False},
            # null is deliberately different from an observed zero.  These are
            # sentinel semantics for the contract checker, not fastp estimates.
            "duplication_rate": {
                "value": None,
                "unit": "fraction",
                "missing": True,
                "missing_reason": "not_estimated_synthetic",
            },
            "adapter_trimmed_reads": {"value": 0, "unit": "reads", "missing": False},
        },
    }


def render_html(payload: dict[str, Any]) -> str:
    rows = []
    for name, metric in payload["metrics"].items():
        value = "null" if metric["value"] is None else str(metric["value"])
        rows.append(
            "<tr>"
            f"<td>{html.escape(name)}</td>"
            f"<td>{html.escape(value)}</td>"
            f"<td>{html.escape(metric['unit'])}</td>"
            f"<td>{str(metric['missing']).lower()}</td>"
            "</tr>"
        )
    path_rows = "".join(
        f"<li>{html.escape(flag)}: {html.escape(value)}</li>"
        for flag, value in payload["paths"].items()
    )
    return (
        '<!doctype html>\n<html><head><meta charset="utf-8">'
        "<title>synthetic E4 fastp contract report</title></head><body>"
        "<h1>Synthetic E4 contract report</h1>"
        "<p>Identity transform only; no biological QC or validation claim.</p>"
        f"<ul>{path_rows}</ul>"
        "<table><thead><tr><th>metric</th><th>value</th><th>unit</th><th>missing</th></tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table>"
        "</body></html>\n"
    )


def log_event(event: dict[str, Any]) -> None:
    raw_path = os.environ.get("E4_FAKE_FASTP_ARGV_LOG")
    if not raw_path:
        return
    path = Path(raw_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(event, sort_keys=True, separators=(",", ":")) + "\n")


def write_outputs(
    parsed: dict[str, str], mode: str, r1: list[dict[str, str]], r2: list[dict[str, str]]
) -> None:
    if mode == "zero_exit_no_output":
        return
    output_1 = Path(parsed["-o"])
    output_2 = Path(parsed["-O"])
    output_1.parent.mkdir(parents=True, exist_ok=True)
    output_2.parent.mkdir(parents=True, exist_ok=True)
    # Identity transform: preserve the exact input bytes after validation.
    output_1.write_bytes(Path(parsed["-i"]).read_bytes())
    if mode != "missing_output":
        output_2.write_bytes(Path(parsed["-I"]).read_bytes())

    payload = report_payload(parsed, r1, r2)
    report_specs = (
        ("-h", Path(parsed["-h"]), render_html(payload).encode("utf-8")),
        (
            "-j",
            Path(parsed["-j"]),
            (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode(
                "utf-8"
            ),
        ),
    )
    for flag, path, content in report_specs:
        if mode == "missing_reports":
            continue
        if mode == "missing_html_report" and flag == "-h":
            continue
        if mode == "missing_json_report" and flag == "-j":
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"" if mode == "empty_reports" else content)


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    mode = os.environ.get("E4_FAKE_FASTP_MODE", "normal")
    log_event({"event": "invoke", "argv": args, "mode": mode})
    if args == ["--version"]:
        print(VERSION)
        log_event({"event": "exit", "argv": args, "mode": mode, "returncode": 0})
        return 0
    try:
        if mode not in READ_MODES:
            raise FakeFastpError(f"unknown fake-fastp mode: {mode}")
        parsed = parse_args(args)
        r1 = parse_fastq(Path(parsed["-i"]))
        r2 = parse_fastq(Path(parsed["-I"]))
        validate_pair(r1, r2)
        write_outputs(parsed, mode, r1, r2)
        print("fake-fastp: synthetic identity-transform contract run")
        print("fake-fastp: no biological QC was performed", file=sys.stderr)
        returncode = 0
    except (FakeFastpError, OSError, UnicodeError, ValueError) as exc:
        print(f"fake-fastp: {exc}", file=sys.stderr)
        returncode = 2
    log_event({"event": "exit", "argv": args, "mode": mode, "returncode": returncode})
    return returncode


if __name__ == "__main__":
    raise SystemExit(main())
