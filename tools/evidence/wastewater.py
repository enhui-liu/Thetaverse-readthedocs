#!/usr/bin/env python3
"""Assess wastewater metadata readiness and emit a preregistration template.

This checker evaluates declared metadata only.  It never infers biological
independence, treatment effects, mobility, host linkage or validation success.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from tools.evidence._safe_write import write_json_output, write_text_output

MANIFEST_REQUIRED_COLUMNS = (
    "sample_id",
    "cohort",
    "stage",
    "site",
    "season",
    "batch",
    "depth_m",
    "treatment",
    "collection_date",
    "read1_sha256",
    "read2_sha256",
)
METADATA_REQUIRED_COLUMNS = (
    "sample_id",
    "subject_id",
    "timepoint",
    "replicate",
    "coassembly_id",
    "host_reference",
    "annotation_database",
    "database_version",
    "independent_sample",
)
MANIFEST_NONEMPTY_COLUMNS = MANIFEST_REQUIRED_COLUMNS
METADATA_NONEMPTY_COLUMNS = METADATA_REQUIRED_COLUMNS
REQUIRED_STAGES = ("influent", "treatment", "effluent", "receiving_water")
VALID_COHORTS = {"discovery", "validation"}
TRUE_VALUES = {"true", "yes", "1"}
FALSE_VALUES = {"false", "no", "0"}
STAGE_ALIASES = {
    "influent": "influent",
    "treatment": "treatment",
    "effluent": "effluent",
    "receiving_water": "receiving_water",
    "receiving water": "receiving_water",
    "receiving-water": "receiving_water",
    "receiving": "receiving_water",
}
SHA256_LENGTH = 64
SHA256_HEX = set("0123456789abcdef")
TEMPLATE_DIR = Path(__file__).resolve().parent / "templates"
PREREGISTRATION_TEMPLATE = TEMPLATE_DIR / "wastewater_preregistration_template.md"
CHECKER_VERSION = "1.0.0"


def _file_identity(path: str | Path) -> dict[str, Any]:
    file_path = Path(path)
    digest = hashlib.sha256()
    with file_path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"bytes": file_path.stat().st_size, "sha256": digest.hexdigest()}


def _read_tsv(path: Path, label: str) -> dict[str, Any]:
    result: dict[str, Any] = {
        "path": str(path),
        "exists": path.is_file(),
        "fieldnames": [],
        "rows": [],
        "errors": [],
    }
    if not result["exists"]:
        result["errors"].append(f"{label} TSV does not exist or is not a file: {path}")
        return result
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames
            if not fieldnames:
                result["errors"].append(f"{label} TSV is empty or has no header.")
                return result
            result["fieldnames"] = list(fieldnames)
            duplicates = sorted(name for name, count in Counter(fieldnames).items() if count > 1)
            if duplicates:
                result["errors"].append(
                    f"{label} TSV has duplicate header columns: {', '.join(duplicates)}"
                )
            for line_number, row in enumerate(reader, start=2):
                if None in row:
                    result["errors"].append(
                        f"{label} TSV row {line_number} has more fields than the header."
                    )
                    continue
                cleaned = {key: (value or "").strip() for key, value in row.items()}
                if any(cleaned.values()):
                    result["rows"].append(cleaned)
    except (OSError, UnicodeError, csv.Error) as exc:
        result["errors"].append(f"Could not read {label} TSV: {exc}")
    if not result["rows"] and not result["errors"]:
        result["errors"].append(f"{label} TSV has a header but no sample rows.")
    return result


def _missing_columns(fieldnames: Sequence[str], required: Sequence[str]) -> list[str]:
    present = set(fieldnames)
    return [column for column in required if column not in present]


def _duplicate_values(rows: Sequence[dict[str, str]], column: str) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = defaultdict(list)
    for row in rows:
        value = row.get(column, "").strip()
        if value:
            groups[value].append(row.get("sample_id", "").strip() or "<missing sample_id>")
    return {value: ids for value, ids in groups.items() if len(ids) > 1}


def _is_sha256(value: str) -> bool:
    return len(value) == SHA256_LENGTH and set(value.lower()) <= SHA256_HEX


def _normalise_stage(value: str) -> str | None:
    return STAGE_ALIASES.get(value.strip().lower().replace("_", " "))


def _normalise_cohort(value: str) -> str | None:
    normalized = value.strip().lower()
    return normalized if normalized in VALID_COHORTS else None


def _not_assessed(reason: str) -> dict[str, Any]:
    return {
        "schema": "thetaverse.wastewater.readiness/v1",
        "status": "not_assessed",
        "assessment_scope": "metadata readiness only",
        "inputs": {},
        "checks": [],
        "metrics": {},
        "warnings": [],
        "blockers": [reason],
        "disclaimers": [
            "Biological independence is not inferred by this checker.",
            "Treatment effects, mobility and host linkage are not assessed.",
            "Independent validation is a declared cohort flag, not a validation result.",
        ],
    }


def assess_wastewater(
    manifest_path: str | Path | None = None,
    metadata_path: str | Path | None = None,
) -> dict[str, Any]:
    """Return a fail-closed readiness report for manifest and metadata TSV files."""

    if manifest_path is None or metadata_path is None:
        return _not_assessed("Both manifest and metadata TSV inputs must be supplied.")

    manifest_file = _read_tsv(Path(manifest_path), "Manifest")
    metadata_file = _read_tsv(Path(metadata_path), "Metadata")
    blockers = list(manifest_file["errors"]) + list(metadata_file["errors"])
    warnings: list[str] = []
    checks: list[dict[str, Any]] = []

    def add_check(check_id: str, passed: bool, details: Any) -> None:
        checks.append({"id": check_id, "status": "pass" if passed else "fail", "details": details})
        if not passed and isinstance(details, str):
            blockers.append(details)

    missing_manifest = _missing_columns(manifest_file["fieldnames"], MANIFEST_REQUIRED_COLUMNS)
    missing_metadata = _missing_columns(metadata_file["fieldnames"], METADATA_REQUIRED_COLUMNS)
    add_check(
        "manifest_required_columns",
        not missing_manifest,
        {"missing": missing_manifest},
    )
    add_check(
        "metadata_required_columns",
        not missing_metadata,
        {"missing": missing_metadata},
    )
    if missing_manifest:
        blockers.append(f"Manifest is missing required columns: {', '.join(missing_manifest)}")
    if missing_metadata:
        blockers.append(f"Metadata is missing required columns: {', '.join(missing_metadata)}")

    manifest_rows: list[dict[str, str]] = manifest_file["rows"]
    metadata_rows: list[dict[str, str]] = metadata_file["rows"]
    manifest_ids = [row.get("sample_id", "") for row in manifest_rows if row.get("sample_id", "")]
    metadata_ids = [row.get("sample_id", "") for row in metadata_rows if row.get("sample_id", "")]
    manifest_id_set = set(manifest_ids)
    metadata_id_set = set(metadata_ids)

    manifest_duplicates = _duplicate_values(manifest_rows, "sample_id")
    metadata_duplicates = _duplicate_values(metadata_rows, "sample_id")
    add_check(
        "sample_id_uniqueness",
        not manifest_duplicates and not metadata_duplicates,
        {
            "manifest_duplicates": manifest_duplicates,
            "metadata_duplicates": metadata_duplicates,
        },
    )
    if manifest_duplicates or metadata_duplicates:
        blockers.append("sample_id must be unique within both manifest and metadata TSV files.")

    missing_manifest_values = {
        column: [
            row.get("sample_id", "<missing>") for row in manifest_rows if not row.get(column, "")
        ]
        for column in MANIFEST_NONEMPTY_COLUMNS
        if column in manifest_file["fieldnames"]
    }
    missing_manifest_values = {
        key: value for key, value in missing_manifest_values.items() if value
    }
    missing_metadata_values = {
        column: [
            row.get("sample_id", "<missing>") for row in metadata_rows if not row.get(column, "")
        ]
        for column in METADATA_NONEMPTY_COLUMNS
        if column in metadata_file["fieldnames"]
    }
    missing_metadata_values = {
        key: value for key, value in missing_metadata_values.items() if value
    }
    add_check(
        "required_value_completeness",
        not missing_manifest_values and not missing_metadata_values,
        {"manifest": missing_manifest_values, "metadata": missing_metadata_values},
    )
    if missing_manifest_values or missing_metadata_values:
        blockers.append("One or more required metadata values are empty.")

    missing_covariates = {
        column: [
            row.get("sample_id", "<missing>") for row in manifest_rows if not row.get(column, "")
        ]
        for column in ("site", "season", "depth_m", "batch")
        if column in manifest_file["fieldnames"]
    }
    missing_covariates = {key: value for key, value in missing_covariates.items() if value}
    add_check(
        "site_season_depth_batch_completeness",
        not missing_covariates,
        {"missing_by_column": missing_covariates},
    )
    if missing_covariates:
        blockers.append("site, season, depth_m and batch must be complete for every sample.")

    invalid_depths = []
    for row in manifest_rows:
        value = row.get("depth_m", "")
        if not value:
            continue
        try:
            depth = float(value)
        except ValueError:
            invalid_depths.append({"sample_id": row.get("sample_id", "<missing>"), "value": value})
            continue
        if not math.isfinite(depth):
            invalid_depths.append({"sample_id": row.get("sample_id", "<missing>"), "value": value})
    add_check("depth_numeric", not invalid_depths, {"invalid": invalid_depths})
    if invalid_depths:
        blockers.append("depth_m must be a finite numeric value for every sample.")

    invalid_checksums = []
    checksum_occurrences: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for row in manifest_rows:
        sample_id = row.get("sample_id", "<missing>")
        for column in ("read1_sha256", "read2_sha256"):
            if column not in manifest_file["fieldnames"]:
                continue
            value = row.get(column, "")
            if not _is_sha256(value):
                invalid_checksums.append({"sample_id": sample_id, "column": column, "value": value})
            else:
                checksum_occurrences[value.lower()].append((sample_id, column))
    add_check(
        "file_checksum_presence",
        not invalid_checksums
        and "read1_sha256" in manifest_file["fieldnames"]
        and "read2_sha256" in manifest_file["fieldnames"],
        {"invalid_or_missing": invalid_checksums},
    )
    if (
        invalid_checksums
        or "read1_sha256" not in manifest_file["fieldnames"]
        or "read2_sha256" not in manifest_file["fieldnames"]
    ):
        blockers.append(
            "Every paired-read sample requires valid read1_sha256 and read2_sha256 values."
        )

    invalid_cohorts = []
    stage_counts: Counter[str] = Counter()
    all_stage_counts: Counter[str] = Counter()
    for row in manifest_rows:
        sample_id = row.get("sample_id", "<missing>")
        cohort = _normalise_cohort(row.get("cohort", ""))
        if cohort is None:
            invalid_cohorts.append({"sample_id": sample_id, "value": row.get("cohort", "")})
        stage = _normalise_stage(row.get("stage", ""))
        if stage is None:
            invalid_cohorts.append({"sample_id": sample_id, "stage": row.get("stage", "")})
        else:
            all_stage_counts[stage] += 1
    add_check(
        "cohort_and_stage_values",
        not invalid_cohorts,
        {
            "invalid": invalid_cohorts,
            "allowed_cohorts": sorted(VALID_COHORTS),
            "allowed_stages": list(REQUIRED_STAGES),
        },
    )
    if invalid_cohorts:
        blockers.append(
            "cohort must be discovery/validation and stage must use a declared wastewater stage."
        )

    independent_ids: set[str] = set()
    invalid_independence = []
    for row in metadata_rows:
        sample_id = row.get("sample_id", "")
        value = row.get("independent_sample", "").strip().lower()
        if value in TRUE_VALUES:
            if sample_id:
                independent_ids.add(sample_id)
        elif value not in FALSE_VALUES:
            invalid_independence.append({"sample_id": sample_id or "<missing>", "value": value})
    add_check(
        "explicit_independence_flag",
        "independent_sample" in metadata_file["fieldnames"] and not invalid_independence,
        {"invalid": invalid_independence},
    )
    if "independent_sample" not in metadata_file["fieldnames"]:
        blockers.append(
            "Biological independence cannot be inferred; metadata must declare independent_sample."
        )
    elif invalid_independence:
        blockers.append("independent_sample must be true/false (or yes/no or 1/0) for every row.")

    independent_ids &= manifest_id_set
    declared_independent_count = len(independent_ids)
    add_check(
        "minimum_independent_samples",
        declared_independent_count >= 30,
        {"required": 30, "declared_independent_samples": declared_independent_count},
    )
    if declared_independent_count < 30:
        blockers.append(
            "Biological independence cannot be inferred from row count; only "
            f"{declared_independent_count} samples are explicitly declared independent and at least 30 are required."
        )

    for row in manifest_rows:
        if row.get("sample_id", "") in independent_ids:
            stage = _normalise_stage(row.get("stage", ""))
            if stage:
                stage_counts[stage] += 1
    missing_stages = [stage for stage in REQUIRED_STAGES if stage_counts[stage] == 0]
    add_check(
        "stage_coverage",
        not missing_stages,
        {
            "required_stages": list(REQUIRED_STAGES),
            "independent_stage_counts": dict(stage_counts),
            "missing": missing_stages,
        },
    )
    if missing_stages:
        blockers.append(
            "Declared independent samples do not cover all required stages: "
            + ", ".join(missing_stages)
        )

    cohort_counts: Counter[str] = Counter()
    independent_cohort_counts: Counter[str] = Counter()
    for row in manifest_rows:
        cohort = _normalise_cohort(row.get("cohort", ""))
        if cohort:
            cohort_counts[cohort] += 1
            if row.get("sample_id", "") in independent_ids:
                independent_cohort_counts[cohort] += 1
    validation_declared = independent_cohort_counts["validation"] > 0
    add_check(
        "validation_cohort_flag",
        validation_declared,
        {"independent_cohort_counts": dict(independent_cohort_counts)},
    )
    if not validation_declared:
        blockers.append(
            "At least one explicitly independent sample must be flagged cohort=validation; "
            "this flag does not establish validation success."
        )

    manifest_only = sorted(manifest_id_set - metadata_id_set)
    metadata_only = sorted(metadata_id_set - manifest_id_set)
    add_check(
        "manifest_metadata_id_join",
        not manifest_only and not metadata_only,
        {"manifest_only": manifest_only, "metadata_only": metadata_only},
    )
    if manifest_only or metadata_only:
        blockers.append("Manifest and metadata sample_id sets must match exactly.")

    for label, duplicates in (
        ("subject_id", _duplicate_values(metadata_rows, "subject_id")),
        ("coassembly_id", _duplicate_values(metadata_rows, "coassembly_id")),
    ):
        for value, sample_ids in sorted(duplicates.items()):
            warnings.append(
                f"Repeated {label}={value!r} across samples {', '.join(sample_ids)}; "
                "review pairing, repeated measures or coassembly. Independence is not inferred."
            )
    repeated_checksums = {
        digest: locations
        for digest, locations in checksum_occurrences.items()
        if len({sample_id for sample_id, _ in locations}) > 1
    }
    for digest, locations in sorted(repeated_checksums.items()):
        rendered_locations = ", ".join(f"{sample_id}:{column}" for sample_id, column in locations)
        warnings.append(
            f"Checksum {digest} is reused across samples at {rendered_locations}; "
            "verify duplicate files or intentional controls."
        )

    collection_groups: dict[tuple[str, ...], list[str]] = defaultdict(list)
    metadata_by_id = {row.get("sample_id", ""): row for row in metadata_rows}
    for row in manifest_rows:
        sample_id = row.get("sample_id", "")
        meta = metadata_by_id.get(sample_id, {})
        key = (
            row.get("cohort", ""),
            row.get("site", ""),
            row.get("stage", ""),
            row.get("collection_date", ""),
            meta.get("subject_id", ""),
            meta.get("timepoint", ""),
        )
        if all(key):
            collection_groups[key].append(sample_id)
    for key, sample_ids in sorted(collection_groups.items()):
        if len(sample_ids) > 1:
            warnings.append(
                "Repeated collection key "
                f"{key!r} across samples {', '.join(sample_ids)}; verify duplicate or paired records."
            )

    return {
        "schema": "thetaverse.wastewater.readiness/v1",
        "status": "blocked" if blockers else "ready_for_preregistration",
        "assessment_scope": "declared metadata readiness only",
        "checker_version": CHECKER_VERSION,
        "assessed_at": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "inputs": {
            "manifest": {
                "path": str(manifest_path),
                "rows": len(manifest_rows),
                **_file_identity(manifest_path),
            },
            "metadata": {
                "path": str(metadata_path),
                "rows": len(metadata_rows),
                **_file_identity(metadata_path),
            },
        },
        "checks": checks,
        "metrics": {
            "manifest_rows": len(manifest_rows),
            "metadata_rows": len(metadata_rows),
            "declared_independent_samples": declared_independent_count,
            "all_stage_counts": dict(all_stage_counts),
            "independent_stage_counts": dict(stage_counts),
            "all_cohort_counts": dict(cohort_counts),
            "independent_cohort_counts": dict(independent_cohort_counts),
            "validation_cohort_declared": validation_declared,
            "paired_read_checksums_valid": not invalid_checksums,
        },
        "warnings": warnings,
        "blockers": blockers,
        "disclaimers": [
            "The independent-sample count uses explicit independent_sample declarations only; biological independence is not inferred.",
            "No treatment effect, ARG burden, mobility, host linkage or other biological result is inferred.",
            "cohort=validation is a preregistration flag, not evidence of successful independent validation.",
            "Validation-cohort size, power and stage coverage are not assessed by this metadata checker.",
            "ready_for_preregistration means metadata prerequisites pass; it is not approval to interpret treatment effects.",
        ],
    }


def preregistration_template() -> str:
    """Return the wastewater preregistration template without modifying it."""

    return PREREGISTRATION_TEMPLATE.read_text(encoding="utf-8")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    check = subparsers.add_parser("check", help="assess manifest/metadata readiness")
    check.add_argument("--manifest", type=Path, help="sample manifest TSV")
    check.add_argument("--metadata", type=Path, help="sample metadata TSV")
    check.add_argument("--output", type=Path, help="also write the JSON report to this path")
    check.add_argument("--force", action="store_true", help="replace an existing report")

    template = subparsers.add_parser(
        "preregistration-template", help="print the H1-H4 preregistration template"
    )
    template.add_argument("--output", type=Path, help="write the template to this path")
    template.add_argument("--force", action="store_true", help="replace an existing template")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "preregistration-template":
        content = preregistration_template()
        if args.output:
            write_text_output(args.output, content, force=args.force)
        else:
            print(content, end="")
        return 0

    report = assess_wastewater(args.manifest, args.metadata)
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        inputs = tuple(path for path in (args.manifest, args.metadata) if path is not None)
        write_json_output(args.output, report, input_paths=inputs, force=args.force)
    print(rendered, end="")
    return {"ready_for_preregistration": 0, "blocked": 1, "not_assessed": 2}[report["status"]]


if __name__ == "__main__":
    sys.exit(main())
