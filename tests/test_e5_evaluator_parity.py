"""Focused contracts for the E5 synthetic CAMI evaluator parity harness."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from tools.evidence._e5_evaluator import E5InputError, load_profile
from tools.evidence._e5_reference import ReferenceInputError, parse_reference_profile
from tools.evidence.e5 import build_report

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def parity_report() -> dict:
    return build_report()


def _case(report: dict, case_id: str) -> dict:
    return next(case for case in report["cases"] if case["id"] == case_id)


def test_report_is_synthetic_only_and_all_cases_pass(parity_report: dict) -> None:
    assert parity_report["schema"] == "thetaverse.e5.synthetic-parity-report.v1"
    assert parity_report["scope"] == "synthetic_evaluator_parity_only"
    assert parity_report["status"] == "pass"
    assert parity_report["biological_evaluation_performed"] is False
    assert parity_report["official_cami_data_used"] is False
    assert parity_report["external_evaluators_run"] == []
    assert parity_report["summary"] == {
        "case_count": 11,
        "passed_case_count": 11,
        "failed_case_count": 0,
        "metric_case_count": 7,
        "rejection_case_count": 4,
        "check_count": 272,
        "passed_check_count": 272,
        "failed_check_count": 0,
    }
    assert any("does not close E5" in item for item in parity_report["limitations"])


def test_baseline_matches_hand_computed_metrics(parity_report: dict) -> None:
    result = _case(parity_report, "baseline")["evaluator_result"]
    assert result["rank"] == "species"
    assert result["normalization"] == "per_sample_per_rank"
    sample = result["samples"]["s1"]
    assert sample["counts"] == {
        "truth_taxon_count": 2,
        "prediction_taxon_count": 3,
        "true_positive_taxon_count": 2,
        "false_positive_taxon_count": 1,
        "false_negative_taxon_count": 0,
        "union_taxon_count": 3,
        "supported_branch_count": 7,
        "exclusive_branch_count": 2,
    }
    assert sample["metrics"] == pytest.approx(
        {
            "precision": 0.6,
            "recall": 0.6,
            "f1": 0.6,
            "l1_error": 0.4,
            "weighted_unifrac": 0.2,
            "unweighted_unifrac": 2 / 7,
        }
    )
    assert sample["false_positive_taxa"] == ["species:1003"]


@pytest.mark.parametrize(
    "case_id",
    ["duplicate_taxon_rows", "missing_rank_rows", "zero_rows"],
)
def test_parser_edge_cases_match_baseline(parity_report: dict, case_id: str) -> None:
    baseline = _case(parity_report, "baseline")["evaluator_result"]["samples"]["s1"]
    edge_case = _case(parity_report, case_id)
    assert edge_case["status"] == "pass"
    assert edge_case["evaluator_result"]["rank"] == "species"
    assert edge_case["evaluator_result"]["samples"]["s1"]["counts"] == baseline["counts"]
    assert edge_case["evaluator_result"]["samples"]["s1"]["metrics"] == pytest.approx(
        baseline["metrics"]
    )
    assert edge_case["evaluator_result"]["samples"]["s1"]["false_positive_taxa"] == ["species:1003"]


def test_truth_sample_missing_prediction_is_scored_as_empty(parity_report: dict) -> None:
    case = _case(parity_report, "truth_sample_missing_prediction")
    result = case["evaluator_result"]
    assert result["sample_alignment"]["missing_prediction_samples"] == ["s2"]
    assert result["sample_alignment"]["scored_samples"] == ["s1", "s2"]
    assert result["samples"]["s2"]["counts"]["false_negative_taxon_count"] == 2
    assert result["samples"]["s2"]["metrics"] == pytest.approx(
        {
            "precision": 0.0,
            "recall": 0.0,
            "f1": 0.0,
            "l1_error": 0.5,
            "weighted_unifrac": 1.0,
            "unweighted_unifrac": 1.0,
        }
    )
    assert result["aggregate"]["metrics"] == pytest.approx(
        {
            "precision": 0.3,
            "recall": 0.3,
            "f1": 0.3,
            "l1_error": 0.45,
            "weighted_unifrac": 0.6,
            "unweighted_unifrac": 9 / 14,
        }
    )


def test_extra_prediction_sample_is_reported_and_not_scored(parity_report: dict) -> None:
    result = _case(parity_report, "extra_prediction_sample")["evaluator_result"]
    assert result["sample_alignment"] == {
        "truth_samples": ["s1"],
        "prediction_samples": ["s1", "s2"],
        "scored_samples": ["s1"],
        "missing_prediction_samples": [],
        "missing_truth_samples": ["s2"],
    }
    assert list(result["samples"]) == ["s1"]


def test_empty_prediction_uses_explicit_zero_profile_fallback(parity_report: dict) -> None:
    case = _case(parity_report, "empty_predictions")
    assert case["status"] == "pass"
    assert case["parsing"]["prediction"] == "empty_zero_profile_fallback"
    sample = case["evaluator_result"]["samples"]["s1"]
    assert sample["counts"]["prediction_taxon_count"] == 0
    assert sample["counts"]["false_negative_taxon_count"] == 2
    assert sample["metrics"]["l1_error"] == pytest.approx(0.5)
    assert sample["metrics"]["weighted_unifrac"] == pytest.approx(1.0)
    assert sample["metrics"]["unweighted_unifrac"] == pytest.approx(1.0)


@pytest.mark.parametrize("case_id", ["invalid_negative", "invalid_nan", "invalid_inf"])
def test_invalid_profile_values_are_rejected_by_both_implementations(
    parity_report: dict, case_id: str
) -> None:
    case = _case(parity_report, case_id)
    assert case["status"] == "pass"
    assert case["expected_outcome"] == "rejected"
    assert case["evaluator_result"] is None
    assert case["reference_result"] is None
    assert all(check["passed"] for check in case["checks"])
    assert all(check["expected"] == "invalid_profile_value" for check in case["checks"][1:])


@pytest.mark.parametrize("value", ["-1", "nan", "inf", "-inf"])
def test_negative_and_nonfinite_values_are_rejected(tmp_path: Path, value: str) -> None:
    content = (
        "@Version:0.9.2\n"
        "@SampleID:s1\n"
        "@Ranks:species\n"
        "@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n"
        f"1001\tspecies\t2|10|101|1001\t{value}\n"
    )
    path = tmp_path / "invalid.profile"
    path.write_text(content, encoding="utf-8")
    with pytest.raises(E5InputError) as evaluator_error:
        load_profile(path, rank="species")
    with pytest.raises(ReferenceInputError) as reference_error:
        parse_reference_profile(content, rank="species")
    assert evaluator_error.value.category == "invalid_profile_value"
    assert reference_error.value.category == "invalid_profile_value"


def test_taxonomy_tree_mismatch_is_rejected_by_both_implementations(parity_report: dict) -> None:
    case = _case(parity_report, "taxonomy_tree_mismatch")
    assert case["status"] == "pass"
    assert case["expected_outcome"] == "rejected"
    assert case["evaluator_result"] is None
    assert case["reference_result"] is None
    assert all(check["passed"] for check in case["checks"])
    assert all(check["expected"] == "taxonomy_tree_mismatch" for check in case["checks"][1:])


def test_report_contains_exact_count_and_tolerated_float_checks(parity_report: dict) -> None:
    checks = [check for case in parity_report["cases"] for check in case["checks"]]
    count_checks = [check for check in checks if check["kind"] == "exact_count"]
    float_checks = [check for check in checks if check["kind"] == "float_tolerance"]
    assert count_checks
    assert float_checks
    assert all(check["passed"] for check in checks)
    for check in count_checks:
        assert check["expected"] == check["evaluator"] == check["reference"]
        assert type(check["evaluator"]) is int
    for check in float_checks:
        assert check["evaluator_abs_delta"] <= check["allowed_delta"]
        assert check["reference_abs_delta"] <= check["allowed_delta"]
    assert parity_report["tolerances"]["counts_and_ids"] == "exact"
    assert parity_report["tolerances"]["floating_absolute"] == 1e-12
    assert parity_report["tolerances"]["floating_relative"] == 1e-12


def test_cli_writes_machine_readable_report(tmp_path: Path) -> None:
    output_dir = tmp_path / "e5-output"
    environment = os.environ.copy()
    environment["PYTHONPATH"] = str(REPO / "src") + os.pathsep + environment.get("PYTHONPATH", "")
    completed = subprocess.run(
        [sys.executable, "-m", "tools.evidence.e5", "--output-dir", str(output_dir)],
        cwd=REPO,
        env=environment,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "E5 synthetic evaluator parity: PASS (11/11 cases)" in completed.stdout
    report_path = output_dir / "e5_parity_report.json"
    assert report_path.is_file()
    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["status"] == "pass"
    assert report["summary"]["failed_check_count"] == 0
    assert report["biological_evaluation_performed"] is False


def test_write_report_refuses_overwrite_without_force(tmp_path: Path) -> None:
    from tools.evidence.e5 import write_report

    output = tmp_path / "e5"
    write_report({"status": "pass"}, output)
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        write_report({"status": "failed"}, output)
    write_report({"status": "failed"}, output, force=True)
    assert (
        json.loads((output / "e5_parity_report.json").read_text(encoding="utf-8"))["status"]
        == "failed"
    )


def test_write_report_rejects_nonfinite_json(tmp_path: Path) -> None:
    from tools.evidence.e5 import write_report

    with pytest.raises(ValueError, match="Out of range float values"):
        write_report({"value": float("nan")}, tmp_path / "e5")
    assert not (tmp_path / "e5" / "e5_parity_report.json").exists()


def test_cli_handles_non_ascii_output_with_non_utf8_stdout(tmp_path: Path) -> None:
    output_dir = tmp_path / "推进" / "证据"
    environment = os.environ.copy()
    environment["PYTHONPATH"] = str(REPO / "src") + os.pathsep + environment.get("PYTHONPATH", "")
    environment["PYTHONUTF8"] = "0"
    environment["PYTHONIOENCODING"] = "cp1252"
    completed = subprocess.run(
        [sys.executable, "-m", "tools.evidence.e5", "--output-dir", str(output_dir)],
        cwd=REPO,
        env=environment,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert completed.stdout.isascii()
    assert (output_dir / "e5_parity_report.json").is_file()
