#!/usr/bin/env python3
"""Prepare an E9 external-usability study without inventing study evidence.

The generator creates an empty, consent-aware study pack.  The preflight is
fail-closed: a fixed commit or hash-pinned artifact and explicitly requested
read-only checks of all three public entry points are required before it can
return ``ready``.  Neither command publishes anything or records participants.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import textwrap
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any
from urllib.request import HTTPRedirectHandler

from tools.evidence._safe_write import write_json_output

DEFAULT_ENTRY_POINTS = {
    "github": "https://github.com/PKU-EMBL/ThetaVerse",
    "rtd": "https://thetaverse.readthedocs.io",
    "pypi": "https://pypi.org/project/thetaverse/",
}
ALLOWED_HOSTS = {
    "github": {"github.com"},
    "rtd": {"readthedocs.io"},
    "pypi": {"pypi.org"},
}
FIXED_REF_PLACEHOLDERS = {"", "latest", "main", "master", "none", "tbd", "todo"}
SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
COMMIT_RE = re.compile(r"^[0-9a-fA-F]{40}(?:[0-9a-fA-F]{24})?$")

PACK_BLOCKERS = [
    "No non-core participants have been recruited or consented.",
    "No participant has attempted or completed any task.",
    "No fixed public artifact or commit has been supplied to the preflight.",
    "Public GitHub, Read the Docs and PyPI entry-point availability has not been verified.",
]
OBSERVATION_COLUMNS = [
    "participant_id",
    "task_id",
    "task_order",
    "start_time",
    "end_time",
    "duration_seconds",
    "completion_status",
    "help_request_count",
    "help_request_details",
    "error_ids",
    "max_severity",
    "result_check_status",
    "artifact_sha256",
    "observer_id",
    "notes",
]

PARTICIPANT_INSTRUCTIONS = textwrap.dedent(
    """\
    # E9 participant instructions

    ## Before you begin

    - Participation is voluntary. The observer will record your consent separately.
    - Use a clean environment and only the public materials supplied in this pack.
    - Do not ask a core developer for help. If you need help, select **Help requested**
      in the observation record and describe what you tried. The observer will not coach.
    - Keep commands, error messages and output paths in your terminal history. Do not
      include credentials, tokens or private data in any record.
    - Tasks are attempted in the order assigned by the observer. You may stop at any time.

    ## What we are testing

    We are testing whether the fixed public artifact and its documentation are usable,
    not your background or speed. There are no trick questions. A failure is useful evidence.

    ## During each task

    1. Record the start time.
    2. Work only from the participant-facing instructions and public documentation.
    3. Record every help request and error, including errors you recovered from.
    4. Save the declared outputs and their checksums.
    5. Record the end time and whether you believe the task is complete.

    ## After each task

    The observer will run the result checker against your saved outputs. You will not be
    shown expected values during the attempt. Do not delete logs or intermediate outputs
    until the observer confirms they have been recorded.
    """
)

TASK_DEFINITIONS = textwrap.dedent(
    """\
    # E9 task definitions

    All tasks use the same fixed commit or hash-pinned artifact recorded in the preflight
    report. The observer records the assigned order. No task is complete until its declared
    outputs exist and the result checker passes.

    ## T1 — Clean install

    **Goal:** Install the fixed artifact in a new environment using a public entry point.

    **Participant steps:** Create a clean virtual environment, install the fixed artifact,
    import the package, and record the installed version and environment manifest.

    **Declared outputs:** Install transcript, environment manifest, import/version output.

    **Checker:** Environment is newly created; install command uses the fixed reference;
    import succeeds; installed version matches the fixed reference.

    ## T2 — Read-based tutorial

    **Goal:** Complete the public read-based tutorial without developer intervention.

    **Participant steps:** Follow the tutorial from its documented starting state, run all
    required cells or commands, and save every declared table and figure.

    **Declared outputs:** Tutorial transcript and the output files named by the tutorial.

    **Checker:** All required steps execute; declared outputs exist; output schemas and
    fixed-fixture values match the tutorial's expected results.

    ## T3 — Assembly/MAG tutorial

    **Goal:** Complete the public assembly/MAG tutorial without developer intervention.

    **Participant steps:** Follow the tutorial using its fixed public example and documented
    tool/database requirements, then save the assembly, MAG and downstream outputs named
    by the tutorial.

    **Declared outputs:** Tutorial transcript and the output files named by the tutorial.

    **Checker:** All required steps execute; declared outputs exist; IDs, counts and
    fixed-fixture values match the tutorial's expected results.

    ## T4 — External import and downstream statistics

    **Goal:** Import a supplied external result and run downstream statistics.

    **Participant steps:** Load the fixed external-result fixture, preserve its provenance,
    run the documented downstream statistical task, and export the result table.

    **Declared outputs:** Import log, provenance record, statistical result table and export log.

    **Checker:** Imported IDs and values match the fixture; required provenance is retained;
    statistical outputs match the fixed reference within the predeclared tolerance.
    """
)

RESULT_CHECKER_CONTRACT = textwrap.dedent(
    """\
    # E9 result checker contract

    The checker is run by the observer after each task. It consumes only preserved
    participant artifacts and the fixed study reference; it does not modify them.

    ## Required checker input

    - `participant_id`: anonymised study ID, never a name or email address.
    - `task_id`: one of `T1`, `T2`, `T3`, `T4`.
    - `fixed_ref`: the commit or hash-pinned artifact accepted by preflight.
    - `artifact_dir`: directory containing the participant's declared outputs.
    - `reference_dir`: immutable expected outputs for the same fixed reference.
    - `checker_version`: version or commit of the independent checker implementation.

    ## Required checker output

    - Task ID, participant ID, checker version and fixed reference.
    - One result per required check: `pass`, `fail` or `not_assessed` with a reason.
    - Expected and observed values for every mismatch.
    - Checksums for all compared files.
    - Overall task result: `pass` only when every required check passes.
    - Exit code `0` for pass, `1` for fail and `2` for not assessed.

    ## Comparison rules

    - Categorical IDs, row counts and ordering: exact unless the tutorial declares otherwise.
    - Floating values: absolute and relative tolerance must be fixed before the study.
    - Paths and timestamps: normalize only fields declared in advance.
    - Missing output, unreadable output or checker exception: fail closed, never pass.
    - A checker that was not run is `not_assessed`, not a participant failure or success.

    This contract does not claim that any checker or task has been executed. The generated
    study status remains `not_started` until real consented observations are recorded.
    """
)

SEVERITY_RUBRIC = textwrap.dedent(
    """\
    # E9 severity rubric

    Severity is assigned from observed evidence, not inferred intent.

    ## Critical

    Blocks installation or task completion; loses or corrupts data; exposes credentials or
    private data; produces a scientifically misleading result without warning; or has no
    safe participant workaround. Any unresolved critical error fails the study criterion.

    ## Major

    Prevents correct completion without substantial undocumented work, causes a result-check
    failure, or requires core-developer intervention. Recovery is possible but the defect is
    likely to affect an external user.

    ## Minor

    Causes confusion, extra steps or delay but has a documented workaround and does not
    change the result. Examples include an unclear error message or a broken nonessential link.

    ## Observation

    No failure occurred. Use for neutral notes, successful recovery without intervention, or
    suggestions that do not meet another severity definition.

    ## Recording rules

    - Give every error a stable ID and link it to the task and observation row.
    - Record the highest severity observed for the task.
    - Record all help requests, including requests that did not lead to coaching.
    - Do not downgrade an error because the participant eventually succeeded.
    """
)

SUMMARY_TEMPLATE = textwrap.dedent(
    """\
    # E9 study summary template

    Status: **not_started**

    > This file is a template. Do not replace `not_started` or add participant rows until
    > real consented observations and checker reports exist.

    ## Study identity

    - Fixed artifact/commit: [pending preflight]
    - Preflight report: [pending]
    - Study dates: [pending]
    - Observer IDs: [pending]

    ## Participant accounting

    - Consented participants: [pending]
    - Participants attempting each task: [pending]
    - Participants completing each task: [pending]
    - Participants completing all four tasks: [pending]
    - Withdrawals and protocol deviations: [pending]

    ## Results

    | Task | Attempted | Completed | Result-check passes | Median time | Help requests | Critical | Major | Minor |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | T1 clean install | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] |
    | T2 read-based | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] |
    | T3 assembly/MAG | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] |
    | T4 import/stats | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] | [pending] |

    ## Proposed acceptance assessment

    - At least two of three participants complete all tasks: [pending]
    - Completed-task result agreement is 100%: [pending]
    - Zero unresolved critical errors: [pending]
    - Installation success, time, help requests and severity reported in full: [pending]
    - At least one complete workflow executed for any L4 claim: [pending]

    ## Limitations and follow-up

    [pending]
    """
)


def _fixed_reference(artifact_ref: str | None, artifact_sha256: str | None) -> dict[str, Any]:
    ref = (artifact_ref or "").strip()
    digest = (artifact_sha256 or "").strip().lower()
    normalized = ref.lower()
    result: dict[str, Any] = {
        "supplied": bool(ref),
        "fixed": False,
        "kind": None,
        "value": ref or None,
        "sha256": digest or None,
        "reason": None,
    }
    if not ref:
        result["reason"] = "No fixed artifact or commit was supplied."
        return result
    if normalized in FIXED_REF_PLACEHOLDERS or normalized.startswith(("refs/heads/", "heads/")):
        result["reason"] = "A branch name or placeholder is not a fixed artifact/commit."
        return result
    if COMMIT_RE.fullmatch(ref):
        result.update(fixed=True, kind="commit")
        return result
    if not SHA256_RE.fullmatch(digest):
        result["reason"] = "A non-commit artifact reference requires a 64-character SHA256."
        return result
    parsed = urllib.parse.urlsplit(ref)
    if parsed.scheme and parsed.scheme not in {"http", "https"}:
        result["reason"] = "Artifact URL scheme must be HTTP or HTTPS."
        return result
    result.update(fixed=True, kind="artifact")
    return result


def _entry_point_error(name: str, url: str) -> str | None:
    try:
        parsed = urllib.parse.urlsplit(url)
    except ValueError as exc:
        return f"{name} entry point is not a valid URL: {exc}"
    if parsed.scheme != "https":
        return f"{name} entry point must use HTTPS."
    hostname = (parsed.hostname or "").lower()
    allowed = ALLOWED_HOSTS[name]
    if not any(hostname == host or hostname.endswith(f".{host}") for host in allowed):
        return f"{name} entry point must be hosted on {', '.join(sorted(allowed))}."
    if parsed.username or parsed.password:
        return f"{name} entry point must not contain credentials."
    if not parsed.path.strip("/") and name != "rtd":
        return f"{name} entry point must include a public project path."
    return None


class _NoRedirectHandler(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _read_only_check(
    url: str,
    *,
    name: str,
    timeout: float,
    opener: Callable[..., Any] | None,
) -> dict[str, Any]:
    request = urllib.request.Request(
        url,
        method="GET",
        headers={"User-Agent": "ThetaVerse-E9-preflight/1.0 (read-only availability check)"},
    )
    open_url = opener
    if open_url is None:
        open_url = urllib.request.build_opener(_NoRedirectHandler()).open
    try:
        with open_url(request, timeout=timeout) as response:
            status = getattr(response, "status", None) or response.getcode()
            final_url = response.geturl()
            response.read(1)
    except (urllib.error.URLError, OSError, ValueError) as exc:
        return {
            "available": False,
            "status_code": None,
            "final_url": None,
            "error": str(exc),
        }
    redirect_error = _entry_point_error(name, final_url)
    if redirect_error is not None:
        return {
            "available": False,
            "status_code": int(status),
            "final_url": final_url,
            "error": redirect_error,
        }
    available = 200 <= int(status) < 400
    return {
        "available": available,
        "status_code": int(status),
        "final_url": final_url,
        "error": None if available else f"HTTP status {status} is not a public success response.",
    }


def run_preflight(
    *,
    artifact_ref: str | None = None,
    artifact_sha256: str | None = None,
    entry_points: Mapping[str, str] | None = None,
    check_network: bool = False,
    timeout: float = 10.0,
    opener: Callable[..., Any] | None = None,
) -> dict[str, Any]:
    """Return a fail-closed E9 preflight report.

    Network access is opt-in.  When requested it performs read-only HTTP GETs and
    reports that scope explicitly; it does not install, publish or mutate anything.
    """

    if timeout <= 0:
        raise ValueError("timeout must be positive")
    urls = dict(DEFAULT_ENTRY_POINTS)
    if entry_points:
        unknown = set(entry_points) - set(urls)
        if unknown:
            raise ValueError(f"unknown entry points: {', '.join(sorted(unknown))}")
        urls.update(entry_points)

    blockers: list[str] = []
    fixed = _fixed_reference(artifact_ref, artifact_sha256)
    if not fixed["fixed"]:
        blockers.append(fixed["reason"] or "No fixed artifact or commit was supplied.")

    endpoint_reports: dict[str, Any] = {}
    for name, url in urls.items():
        error = _entry_point_error(name, url)
        endpoint_reports[name] = {
            "url": url,
            "valid": error is None,
            "validation_error": error,
            "network_check": "not_requested",
            "available": None,
            "status_code": None,
            "final_url": None,
            "error": None,
        }
        if error:
            blockers.append(error)

    if not check_network:
        blockers.append(
            "Public entry-point availability was not verified; rerun with --check-network "
            "to opt in to read-only HTTP GET checks."
        )
    else:
        for name, url in urls.items():
            report = endpoint_reports[name]
            if not report["valid"]:
                report["network_check"] = "not_run_invalid_url"
                continue
            report["network_check"] = "read_only_http_get"
            network = _read_only_check(url, name=name, timeout=timeout, opener=opener)
            report.update(network)
            if not network["available"]:
                blockers.append(f"{name} public entry point is unavailable: {network['error']}")

    return {
        "schema": "thetaverse.e9.preflight/v1",
        "status": "blocked" if blockers else "ready",
        "study_status": "not_started",
        "fixed_reference": fixed,
        "entry_points": endpoint_reports,
        "network_checks": {
            "requested": check_network,
            "method": "read_only_http_get" if check_network else "not_requested",
            "scope": (
                "HTTP reachability of public GitHub, Read the Docs and PyPI entry points only; "
                "installation semantics are tested later by consented participants."
            ),
        },
        "blockers": blockers,
        "disclaimer": (
            "A ready preflight is not a completed install or usability result. No participants "
            "or task completions are recorded by this command."
        ),
    }


def _write_new(path: Path, content: str) -> None:
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(content)


def generate_study_pack(output_dir: str | Path) -> dict[str, Any]:
    """Create a new E9 study pack, refusing to overwrite existing evidence."""

    destination = Path(output_dir)
    if destination.exists() and any(destination.iterdir()):
        raise FileExistsError(f"Refusing to overwrite non-empty study pack: {destination}")
    destination.mkdir(parents=True, exist_ok=True)

    files = {
        "participant_instructions.md": PARTICIPANT_INSTRUCTIONS,
        "task_definitions.md": TASK_DEFINITIONS,
        "result_checker_contract.md": RESULT_CHECKER_CONTRACT,
        "severity_rubric.md": SEVERITY_RUBRIC,
        "summary_template.md": SUMMARY_TEMPLATE,
    }
    for name, content in files.items():
        _write_new(destination / name, content)

    observation_path = destination / "observation_table.tsv"
    with observation_path.open("x", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerow(OBSERVATION_COLUMNS)

    manifest = {
        "schema": "thetaverse.e9.study-pack/v1",
        "status": "not_started",
        "participants": [],
        "completed_tasks": [],
        "blockers": PACK_BLOCKERS,
        "preflight": {
            "status": "not_assessed",
            "network_checks": "not_requested",
        },
        "acceptance_criteria": {
            "status": "proposed",
            "participants": "two to three non-core developers",
            "minimum_all_task_completers": 2,
            "completed_task_result_agreement": 1.0,
            "unresolved_critical_errors": 0,
            "l4_requirement": "at least one complete workflow must execute",
        },
        "files": {
            "participant_instructions": "participant_instructions.md",
            "task_definitions": "task_definitions.md",
            "observation_table": "observation_table.tsv",
            "result_checker_contract": "result_checker_contract.md",
            "severity_rubric": "severity_rubric.md",
            "summary_template": "summary_template.md",
        },
        "recording_rules": [
            "Do not add participant rows without recorded consent.",
            "Do not mark a task complete without a passing result-checker report.",
            "Do not replace not_started with a completion claim in this generated pack.",
        ],
    }
    _write_new(destination / "study_manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    generate = subparsers.add_parser("generate-pack", help="create an empty E9 study pack")
    generate.add_argument("--output-dir", required=True, type=Path)

    preflight = subparsers.add_parser("preflight", help="run the fail-closed E9 preflight")
    preflight.add_argument("--artifact-ref", help="full commit SHA or artifact URL/filename")
    preflight.add_argument("--artifact-sha256", help="required SHA256 for a non-commit artifact")
    preflight.add_argument("--github-url", default=DEFAULT_ENTRY_POINTS["github"])
    preflight.add_argument("--rtd-url", default=DEFAULT_ENTRY_POINTS["rtd"])
    preflight.add_argument("--pypi-url", default=DEFAULT_ENTRY_POINTS["pypi"])
    preflight.add_argument(
        "--check-network",
        action="store_true",
        help="opt in to read-only HTTP GET availability checks; no publication is performed",
    )
    preflight.add_argument("--timeout", type=float, default=10.0)
    preflight.add_argument("--output", type=Path, help="also write the JSON report to this path")
    preflight.add_argument("--force", action="store_true", help="replace an existing report")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "generate-pack":
        try:
            report = generate_study_pack(args.output_dir)
        except FileExistsError as exc:
            print(json.dumps({"status": "blocked", "error": str(exc)}, indent=2))
            return 1
        print(json.dumps(report, indent=2))
        return 0

    try:
        report = run_preflight(
            artifact_ref=args.artifact_ref,
            artifact_sha256=args.artifact_sha256,
            entry_points={
                "github": args.github_url,
                "rtd": args.rtd_url,
                "pypi": args.pypi_url,
            },
            check_network=args.check_network,
            timeout=args.timeout,
        )
    except ValueError as exc:
        print(
            json.dumps(
                {"status": "blocked", "study_status": "not_started", "error": str(exc)}, indent=2
            )
        )
        return 1
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        write_json_output(args.output, report, force=args.force)
    print(rendered, end="")
    return 0 if report["status"] == "ready" else 1


if __name__ == "__main__":
    sys.exit(main())
