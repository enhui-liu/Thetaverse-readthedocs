"""Run the E5 synthetic CAMI evaluator parity harness.

Usage from the repository root::

    python -m tools.evidence.e5 --output-dir artifacts/e5

This is a synthetic software parity check only.  It does not run CAMI biological
evaluation and does not use official CAMI data, OPAL, or AMBER.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from tools.evidence._safe_write import write_json_output

_REPO_ROOT = Path(__file__).resolve().parents[2]
_SRC_DIR = _REPO_ROOT / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from tools.evidence._e5_evaluator import (  # noqa: E402
    E5InputError,
    TaxonomyTree,
    evaluate_profile,
    load_profile,
    load_taxonomy_tree,
)
from tools.evidence._e5_reference import (  # noqa: E402
    ReferenceInputError,
    evaluate_reference_profile,
    parse_reference_profile,
)

_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "e5"
_TREE_PATH = _FIXTURE_DIR / "taxonomy_tree.json"
_EXPECTED_PATH = _FIXTURE_DIR / "expected.json"
_REPORT_NAME = "e5_parity_report.json"


@dataclass(frozen=True)
class CaseSpec:
    case_id: str
    description: str
    truth: str
    prediction: str
    rank: str = "species"


def _profile(sample: str, rows: list[tuple[str, str, str, str]], ranks: str = "species") -> str:
    lines = [
        "@Version:0.9.2",
        f"@SampleID:{sample}",
        f"@Ranks:{ranks}",
        "@TaxonomyID:e5-synthetic-tree-v1",
        "@@TAXID\tRANK\tTAXPATH\tPERCENTAGE",
    ]
    lines.extend("\t".join(row) for row in rows)
    return "\n".join(lines) + "\n"


_PATH_A = "2|10|101|1001"
_PATH_B = "2|10|101|1002"
_PATH_C = "2|10|102|1003"
_PATH_D = "2|11|103|1004"
_PATH_GENUS_A = "2|10|101"

_TRUTH_S1 = _profile(
    "s1",
    [
        ("1001", "species", _PATH_A, "60"),
        ("1002", "species", _PATH_B, "40"),
    ],
)
_TRUTH_S1_S2 = _TRUTH_S1 + _profile(
    "s2",
    [
        ("1001", "species", _PATH_A, "25"),
        ("1002", "species", _PATH_B, "75"),
    ],
)
_PREDICTION_BASELINE = _profile(
    "s1",
    [
        ("1001", "species", _PATH_A, "30"),
        ("1002", "species", _PATH_B, "30"),
        ("1003", "species", _PATH_C, "40"),
    ],
)

_CASES = (
    CaseSpec(
        case_id="baseline",
        description="Hand-computed two-truth-taxon, three-prediction-taxon profile.",
        truth=_TRUTH_S1,
        prediction=_PREDICTION_BASELINE,
    ),
    CaseSpec(
        case_id="duplicate_taxon_rows",
        description="Repeated prediction rows for species:1001 sum to 30 percent.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "10"),
                ("1001", "species", _PATH_A, "20"),
                ("1002", "species", _PATH_B, "30"),
                ("1003", "species", _PATH_C, "40"),
            ],
        ),
    ),
    CaseSpec(
        case_id="missing_rank_rows",
        description="Prediction genus rows are ignored when evaluating species.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("101", "genus", _PATH_GENUS_A, "10"),
                ("1001", "species", _PATH_A, "30"),
                ("1002", "species", _PATH_B, "30"),
                ("1003", "species", _PATH_C, "40"),
            ],
            ranks="genus|species",
        ),
    ),
    CaseSpec(
        case_id="zero_rows",
        description="An exact zero prediction row is omitted by both parsers.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "30"),
                ("1002", "species", _PATH_B, "30"),
                ("1003", "species", _PATH_C, "40"),
                ("1004", "species", _PATH_D, "0"),
            ],
        ),
    ),
    CaseSpec(
        case_id="truth_sample_missing_prediction",
        description="A truth sample without prediction is scored as an empty prediction.",
        truth=_TRUTH_S1_S2,
        prediction=_PREDICTION_BASELINE,
    ),
    CaseSpec(
        case_id="extra_prediction_sample",
        description="A prediction sample without truth is reported and left unscored.",
        truth=_TRUTH_S1,
        prediction=_PREDICTION_BASELINE
        + _profile(
            "s2",
            [
                ("1001", "species", _PATH_A, "50"),
                ("1002", "species", _PATH_B, "50"),
            ],
        ),
    ),
    CaseSpec(
        case_id="empty_predictions",
        description="An all-zero prediction is evaluated as a zero profile.",
        truth=_TRUTH_S1,
        prediction=_profile("s1", [("1001", "species", _PATH_A, "0")]),
    ),
    CaseSpec(
        case_id="invalid_negative",
        description="Negative prediction abundance is rejected by both implementations.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "-1"),
                ("1002", "species", _PATH_B, "101"),
            ],
        ),
    ),
    CaseSpec(
        case_id="invalid_nan",
        description="NaN prediction abundance is rejected by both implementations.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "nan"),
                ("1002", "species", _PATH_B, "100"),
            ],
        ),
    ),
    CaseSpec(
        case_id="invalid_inf",
        description="Infinite prediction abundance is rejected by both implementations.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "inf"),
                ("1002", "species", _PATH_B, "100"),
            ],
        ),
    ),
    CaseSpec(
        case_id="taxonomy_tree_mismatch",
        description="A known taxid with the wrong fixed-tree lineage is rejected.",
        truth=_TRUTH_S1,
        prediction=_profile(
            "s1",
            [
                ("1001", "species", _PATH_A, "30"),
                ("1002", "species", _PATH_B, "30"),
                ("1003", "species", "2|11|103|1003", "40"),
            ],
        ),
    ),
)


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _exact_check(
    name: str, expected: Any, evaluator: Any, reference: Any, *, kind: str = "exact"
) -> dict[str, Any]:
    evaluator_match = type(evaluator) is type(expected) and evaluator == expected
    reference_match = type(reference) is type(evaluator) and reference == evaluator
    return {
        "name": name,
        "kind": kind,
        "expected": expected,
        "evaluator": evaluator,
        "reference": reference,
        "evaluator_matches_expected": evaluator_match,
        "reference_matches_evaluator": reference_match,
        "passed": evaluator_match and reference_match,
    }


def _float_check(
    name: str,
    expected: float,
    evaluator: Any,
    reference: Any,
    absolute_tolerance: float,
    relative_tolerance: float,
) -> dict[str, Any]:
    numeric = (
        isinstance(evaluator, (int, float))
        and not isinstance(evaluator, bool)
        and isinstance(reference, (int, float))
        and not isinstance(reference, bool)
        and math.isfinite(float(evaluator))
        and math.isfinite(float(reference))
    )
    tolerance = absolute_tolerance + relative_tolerance * abs(expected)
    evaluator_delta = abs(float(evaluator) - expected) if numeric else None
    reference_delta = abs(float(reference) - float(evaluator)) if numeric else None
    evaluator_match = numeric and evaluator_delta <= tolerance
    reference_match = numeric and reference_delta <= tolerance
    return {
        "name": name,
        "kind": "float_tolerance",
        "expected": expected,
        "evaluator": evaluator,
        "reference": reference,
        "absolute_tolerance": absolute_tolerance,
        "relative_tolerance": relative_tolerance,
        "allowed_delta": tolerance,
        "evaluator_abs_delta": evaluator_delta,
        "reference_abs_delta": reference_delta,
        "evaluator_matches_expected": evaluator_match,
        "reference_matches_evaluator": reference_match,
        "passed": evaluator_match and reference_match,
    }


def _compare_metrics(
    expected: dict[str, Any],
    evaluator: dict[str, Any],
    reference: dict[str, Any],
    absolute_tolerance: float,
    relative_tolerance: float,
) -> list[dict[str, Any]]:
    checks: list[dict[str, Any]] = []
    for field in (
        "truth_samples",
        "prediction_samples",
        "scored_samples",
        "missing_prediction_samples",
        "missing_truth_samples",
    ):
        checks.append(
            _exact_check(
                f"sample_alignment.{field}",
                expected["sample_alignment"][field],
                evaluator["sample_alignment"].get(field),
                reference["sample_alignment"].get(field),
                kind="exact_sample_ids",
            )
        )

    sections: list[tuple[str, dict[str, Any], dict[str, Any], dict[str, Any]]] = [
        (
            f"samples.{sample}",
            values,
            evaluator.get("samples", {}).get(sample, {}),
            reference.get("samples", {}).get(sample, {}),
        )
        for sample, values in expected["samples"].items()
    ]
    sections.append(
        (
            "aggregate",
            expected["aggregate"],
            evaluator.get("aggregate", {}),
            reference.get("aggregate", {}),
        )
    )
    for section_name, expected_values, evaluator_values, reference_values in sections:
        for count_name, expected_count in expected_values["counts"].items():
            checks.append(
                _exact_check(
                    f"{section_name}.counts.{count_name}",
                    expected_count,
                    evaluator_values.get("counts", {}).get(count_name),
                    reference_values.get("counts", {}).get(count_name),
                    kind="exact_count",
                )
            )
        checks.append(
            _exact_check(
                f"{section_name}.false_positive_taxa",
                expected_values["false_positive_taxa"],
                evaluator_values.get("false_positive_taxa"),
                reference_values.get("false_positive_taxa"),
                kind="exact_taxa",
            )
        )
        for metric_name, expected_metric in expected_values["metrics"].items():
            checks.append(
                _float_check(
                    f"{section_name}.metrics.{metric_name}",
                    expected_metric,
                    evaluator_values.get("metrics", {}).get(metric_name),
                    reference_values.get("metrics", {}).get(metric_name),
                    absolute_tolerance,
                    relative_tolerance,
                )
            )
    return checks


def _error_category(error: BaseException | None) -> str | None:
    if error is None:
        return None
    if isinstance(error, (E5InputError, ReferenceInputError)):
        return error.category
    return "unexpected_error"


def _run_case(
    spec: CaseSpec,
    expected: dict[str, Any],
    tree: TaxonomyTree,
    raw_tree: dict[str, Any],
    temporary_dir: Path,
    absolute_tolerance: float,
    relative_tolerance: float,
) -> dict[str, Any]:
    truth_path = temporary_dir / f"{spec.case_id}.truth.profile"
    prediction_path = temporary_dir / f"{spec.case_id}.prediction.profile"
    truth_path.write_text(spec.truth, encoding="utf-8")
    prediction_path.write_text(spec.prediction, encoding="utf-8")

    evaluator_result: dict[str, Any] | None = None
    reference_result: dict[str, Any] | None = None
    evaluator_error: BaseException | None = None
    reference_error: BaseException | None = None
    truth_parser: str | None = None
    prediction_parser: str | None = None

    try:
        truth_profile = load_profile(truth_path, rank=spec.rank)
        prediction_profile = load_profile(prediction_path, rank=spec.rank, allow_empty=True)
        truth_parser = truth_profile.parser
        prediction_parser = prediction_profile.parser
        evaluator_result = evaluate_profile(truth_profile, prediction_profile, tree, rank=spec.rank)
    except Exception as error:  # parity reports must retain unexpected failures
        evaluator_error = error

    try:
        reference_truth = parse_reference_profile(spec.truth, rank=spec.rank)
        reference_prediction = parse_reference_profile(spec.prediction, rank=spec.rank)
        reference_result = evaluate_reference_profile(
            reference_truth,
            reference_prediction,
            raw_tree,
            rank=spec.rank,
        )
    except Exception as error:
        reference_error = error

    if expected["outcome"] == "metrics":
        if evaluator_error is None and reference_error is None:
            checks = _compare_metrics(
                expected,
                evaluator_result,
                reference_result,
                absolute_tolerance,
                relative_tolerance,
            )
        else:
            checks = [
                {
                    "name": "unexpected_rejection",
                    "kind": "exact_outcome",
                    "expected": "metrics",
                    "evaluator": _error_category(evaluator_error),
                    "reference": _error_category(reference_error),
                    "evaluator_error": str(evaluator_error),
                    "reference_error": str(reference_error),
                    "passed": False,
                }
            ]
    else:
        evaluator_rejected = evaluator_error is not None
        reference_rejected = reference_error is not None
        evaluator_category = _error_category(evaluator_error)
        reference_category = _error_category(reference_error)
        expected_category = expected["error_category"]
        checks = [
            {
                "name": "outcome",
                "kind": "exact_outcome",
                "expected": "rejected",
                "evaluator": "rejected" if evaluator_rejected else "metrics",
                "reference": "rejected" if reference_rejected else "metrics",
                "passed": evaluator_rejected and reference_rejected,
            },
            {
                "name": "evaluator.error_category",
                "kind": "exact_error_category",
                "expected": expected_category,
                "evaluator": evaluator_category,
                "reference": reference_category,
                "passed": evaluator_category == expected_category,
            },
            {
                "name": "reference.error_category",
                "kind": "exact_error_category",
                "expected": expected_category,
                "evaluator": evaluator_category,
                "reference": reference_category,
                "passed": reference_category == expected_category,
            },
        ]

    return {
        "id": spec.case_id,
        "description": spec.description,
        "rank": spec.rank,
        "input_sha256": {
            "truth": _sha256_text(spec.truth),
            "prediction": _sha256_text(spec.prediction),
        },
        "parsing": {
            "truth": truth_parser,
            "prediction": prediction_parser,
        },
        "expected_outcome": expected["outcome"],
        "evaluator_error": None if evaluator_error is None else str(evaluator_error),
        "reference_error": None if reference_error is None else str(reference_error),
        "evaluator_result": evaluator_result,
        "reference_result": reference_result,
        "checks": checks,
        "status": "pass" if all(check["passed"] for check in checks) else "fail",
    }


def build_report() -> dict[str, Any]:
    """Build the deterministic machine-readable synthetic parity report."""

    tree, raw_tree = load_taxonomy_tree(_TREE_PATH)
    expected_document = json.loads(_EXPECTED_PATH.read_text(encoding="utf-8"))
    expected_cases = expected_document["cases"]
    tolerance = expected_document["tolerance"]
    absolute_tolerance = float(tolerance["absolute"])
    relative_tolerance = float(tolerance["relative"])

    with tempfile.TemporaryDirectory(prefix="thetaverse-e5-") as temporary:
        temporary_dir = Path(temporary)
        cases = [
            _run_case(
                spec,
                expected_cases[spec.case_id],
                tree,
                raw_tree,
                temporary_dir,
                absolute_tolerance,
                relative_tolerance,
            )
            for spec in _CASES
        ]

    checks = [check for case in cases for check in case["checks"]]
    failed_cases = sum(case["status"] != "pass" for case in cases)
    failed_checks = sum(not check["passed"] for check in checks)
    return {
        "schema": "thetaverse.e5.synthetic-parity-report.v1",
        "scope": "synthetic_evaluator_parity_only",
        "status": "pass" if failed_cases == 0 and failed_checks == 0 else "fail",
        "biological_evaluation_performed": False,
        "official_cami_data_used": False,
        "external_evaluators_run": [],
        "fixtures": {
            "taxonomy_tree": {
                "path": str(_TREE_PATH.relative_to(_REPO_ROOT)),
                "sha256": _sha256_file(_TREE_PATH),
            },
            "hand_computed_expected": {
                "path": str(_EXPECTED_PATH.relative_to(_REPO_ROOT)),
                "sha256": _sha256_file(_EXPECTED_PATH),
            },
        },
        "tolerances": {
            "counts_and_ids": "exact",
            "floating_absolute": absolute_tolerance,
            "floating_relative": relative_tolerance,
            "floating_rule": "abs(delta) <= absolute + relative * abs(expected)",
        },
        "definitions": {
            "normalization": "Each sample is normalized to sum to one at the evaluated rank.",
            "precision": "sum(min(truth, prediction)) / sum(prediction); zero when denominator is zero.",
            "recall": "sum(min(truth, prediction)) / sum(truth); zero when denominator is zero.",
            "f1": "Harmonic mean of precision and recall; zero when both are zero.",
            "l1_error": "0.5 * sum(abs(truth - prediction)) over the taxon union.",
            "false_positive_taxa": "Predicted positive taxa with zero truth abundance.",
            "unweighted_unifrac": (
                "Exclusive supported non-root branch length / all supported non-root branch length; "
                "root excluded and zero/zero defined as zero."
            ),
            "weighted_unifrac": (
                "sum(branch_length * abs(truth_mass - prediction_mass)) / "
                "sum(branch_length * (truth_mass + prediction_mass)); root excluded and zero/zero "
                "defined as zero. Internal-node mass is the sum of evaluated-rank descendant mass."
            ),
            "aggregate": (
                "Arithmetic mean of per-sample floating metrics, summed exact counts, and the "
                "sorted union of false-positive taxa."
            ),
            "sample_gaps": (
                "Truth samples missing from predictions are scored as empty predictions. "
                "Prediction samples absent from truth are reported and not scored."
            ),
        },
        "summary": {
            "case_count": len(cases),
            "passed_case_count": len(cases) - failed_cases,
            "failed_case_count": failed_cases,
            "metric_case_count": sum(case["expected_outcome"] == "metrics" for case in cases),
            "rejection_case_count": sum(case["expected_outcome"] == "rejected" for case in cases),
            "check_count": len(checks),
            "passed_check_count": len(checks) - failed_checks,
            "failed_check_count": failed_checks,
        },
        "cases": cases,
        "limitations": [
            "All profiles and the taxonomy tree are synthetic and fixed for this harness.",
            "UniFrac is implemented only for the fixed unit-branch-length synthetic tree.",
            "The existing CAMI reader rejects all-zero profiles; the harness converts only that "
            "known prediction case to a zero profile without changing reader semantics.",
            "No official CAMI data, OPAL, AMBER, or biological workflow evaluation was run.",
            "Passing this report does not close E5 or establish biological accuracy.",
        ],
    }


def write_report(report: dict[str, Any], output_dir: str | Path, *, force: bool = False) -> Path:
    """Write the parity report atomically and return its path."""

    directory = Path(output_dir)
    if directory.is_symlink():
        raise ValueError(f"refusing symlink output directory: {directory}")
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / _REPORT_NAME
    return write_json_output(destination, report, force=force)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Directory in which to write e5_parity_report.json.",
    )
    parser.add_argument("--force", action="store_true", help="replace an existing report")
    arguments = parser.parse_args(argv)
    report = build_report()
    destination = write_report(report, arguments.output_dir, force=arguments.force)
    summary = report["summary"]
    print(
        f"E5 synthetic evaluator parity: {report['status'].upper()} "
        f"({summary['passed_case_count']}/{summary['case_count']} cases); "
        f"report: {str(destination)!a}"
    )
    return 0 if report["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
