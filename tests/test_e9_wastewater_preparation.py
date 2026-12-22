"""Focused tests for E9 study preparation and wastewater metadata readiness."""

from __future__ import annotations

import csv
import importlib.util
import json
import urllib.error
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
E9_PATH = REPO / "tools" / "evidence" / "e9.py"
WASTEWATER_PATH = REPO / "tools" / "evidence" / "wastewater.py"
TEMPLATE_DIR = REPO / "tools" / "evidence" / "templates"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


e9 = _load_module("e9_evidence_tool", E9_PATH)
wastewater = _load_module("wastewater_evidence_tool", WASTEWATER_PATH)


def _write_tsv(path: Path, fieldnames, rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _synthetic_cohort(tmp_path: Path, count: int = 32) -> tuple[Path, Path]:
    manifest_path = tmp_path / "manifest.tsv"
    metadata_path = tmp_path / "metadata.tsv"
    manifest_rows = []
    metadata_rows = []
    for index in range(count):
        sample_id = f"S{index + 1:02d}"
        stage = wastewater.REQUIRED_STAGES[index % len(wastewater.REQUIRED_STAGES)]
        manifest_rows.append(
            {
                "sample_id": sample_id,
                "cohort": "discovery" if index < 24 else "validation",
                "stage": stage,
                "site": f"site_{index % 2}",
                "season": "wet" if index % 2 else "dry",
                "batch": f"batch_{index % 3}",
                "depth_m": "1.5",
                "treatment": stage,
                "collection_date": f"2026-01-{index % 28 + 1:02d}",
                "read1_sha256": f"{index + 1:064x}",
                "read2_sha256": f"{index + 1001:064x}",
                "notes": "",
            }
        )
        metadata_rows.append(
            {
                "sample_id": sample_id,
                "subject_id": f"SUBJ{index + 1:02d}",
                "timepoint": "1",
                "replicate": "1",
                "coassembly_id": f"CO{index + 1:02d}",
                "host_reference": "test-host-reference",
                "annotation_database": "CARD",
                "database_version": "synthetic-v1",
                "independent_sample": "true",
                "notes": "",
            }
        )
    _write_tsv(manifest_path, [*wastewater.MANIFEST_REQUIRED_COLUMNS, "notes"], manifest_rows)
    _write_tsv(metadata_path, [*wastewater.METADATA_REQUIRED_COLUMNS, "notes"], metadata_rows)
    return manifest_path, metadata_path


def _rewrite_rows(path: Path, mutate) -> None:
    fieldnames, rows = _read_tsv(path)
    mutate(rows)
    _write_tsv(path, fieldnames, rows)


class _FakeResponse:
    def __init__(self, status: int = 200, url: str = "https://example.invalid/final"):
        self.status = status
        self.url = url

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        return False

    def getcode(self):
        return self.status

    def geturl(self):
        return self.url

    def read(self, size):
        return b""


def test_generate_study_pack_is_empty_and_not_started(tmp_path):
    output = tmp_path / "e9-pack"
    manifest = e9.generate_study_pack(output)

    assert manifest["status"] == "not_started"
    assert manifest["participants"] == []
    assert manifest["completed_tasks"] == []
    assert manifest["blockers"]
    assert (output / "study_manifest.json").is_file()
    assert (output / "participant_instructions.md").is_file()
    assert (output / "task_definitions.md").is_file()
    assert (output / "result_checker_contract.md").is_file()
    assert (output / "severity_rubric.md").is_file()
    assert (output / "summary_template.md").is_file()

    observation_header, observation_rows = _read_tsv(output / "observation_table.tsv")
    assert observation_header == e9.OBSERVATION_COLUMNS
    assert observation_rows == []

    tasks = (output / "task_definitions.md").read_text(encoding="utf-8")
    for task in ("T1", "T2", "T3", "T4"):
        assert task in tasks
    assert "not_started" in (output / "summary_template.md").read_text(encoding="utf-8")


def test_generate_study_pack_refuses_to_overwrite_evidence(tmp_path):
    output = tmp_path / "e9-pack"
    e9.generate_study_pack(output)
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        e9.generate_study_pack(output)


def test_e9_preflight_without_fixed_reference_fails_closed():
    report = e9.run_preflight()
    assert report["status"] == "blocked"
    assert report["study_status"] == "not_started"
    assert report["fixed_reference"]["fixed"] is False
    assert any("No fixed artifact" in blocker for blocker in report["blockers"])


def test_e9_preflight_requires_opt_in_network_checks():
    report = e9.run_preflight(artifact_ref="a" * 40)
    assert report["status"] == "blocked"
    assert report["network_checks"] == {
        "requested": False,
        "method": "not_requested",
        "scope": report["network_checks"]["scope"],
    }
    assert all(item["network_check"] == "not_requested" for item in report["entry_points"].values())


def test_e9_preflight_requires_hash_for_non_commit_artifact():
    report = e9.run_preflight(artifact_ref="https://example.invalid/thetaverse.whl")
    assert report["status"] == "blocked"
    assert report["fixed_reference"]["fixed"] is False
    assert any("SHA256" in blocker for blocker in report["blockers"])


def test_e9_preflight_passes_only_after_explicit_read_only_checks():
    calls = []

    def opener(request, timeout):
        calls.append((request, timeout))
        return _FakeResponse(url=request.full_url)

    report = e9.run_preflight(
        artifact_ref="a" * 40,
        check_network=True,
        timeout=3.0,
        opener=opener,
    )
    assert report["status"] == "ready"
    assert report["study_status"] == "not_started"
    assert report["network_checks"]["requested"] is True
    assert report["network_checks"]["method"] == "read_only_http_get"
    assert len(calls) == 3
    assert all(request.get_method() == "GET" for request, _ in calls)
    assert all(timeout == 3.0 for _, timeout in calls)
    assert all(item["available"] for item in report["entry_points"].values())


def test_e9_preflight_blocks_when_one_public_entry_point_is_unavailable():
    def opener(request, timeout):
        if "readthedocs.io" in request.full_url:
            raise urllib.error.URLError("synthetic outage")
        return _FakeResponse(url=request.full_url)

    report = e9.run_preflight(
        artifact_ref="a" * 40,
        check_network=True,
        opener=opener,
    )
    assert report["status"] == "blocked"
    assert report["entry_points"]["rtd"]["available"] is False
    assert any("rtd public entry point is unavailable" in blocker for blocker in report["blockers"])


def test_e9_preflight_rejects_off_host_redirect():
    def opener(request, timeout):
        return _FakeResponse(url="https://evil.invalid/final")

    report = e9.run_preflight(
        artifact_ref="a" * 40,
        check_network=True,
        opener=opener,
    )
    assert report["status"] == "blocked"
    assert all(item["available"] is False for item in report["entry_points"].values())
    assert all("must be hosted" in item["error"] for item in report["entry_points"].values())


def test_e9_preflight_rejects_non_public_entry_point_host():
    report = e9.run_preflight(
        artifact_ref="a" * 40,
        entry_points={"github": "https://example.invalid/private"},
        check_network=True,
    )
    assert report["status"] == "blocked"
    assert report["entry_points"]["github"]["valid"] is False
    assert report["entry_points"]["github"]["network_check"] == "not_run_invalid_url"


def test_wastewater_without_inputs_is_not_assessed():
    report = wastewater.assess_wastewater()
    assert report["status"] == "not_assessed"
    assert report["blockers"]
    assert report["metrics"] == {}


def test_wastewater_valid_synthetic_cohort_is_ready_for_preregistration(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    report = wastewater.assess_wastewater(manifest, metadata)

    assert report["status"] == "ready_for_preregistration"
    assert report["blockers"] == []
    assert report["warnings"] == []
    assert report["metrics"]["declared_independent_samples"] == 32
    assert report["metrics"]["validation_cohort_declared"] is True
    assert set(report["metrics"]["independent_stage_counts"]) == set(wastewater.REQUIRED_STAGES)
    assert any("biological independence is not inferred" in item for item in report["disclaimers"])
    assert any("No treatment effect" in item for item in report["disclaimers"])


@pytest.mark.parametrize("target", ["manifest", "metadata"])
def test_wastewater_missing_required_column_blocks(tmp_path, target):
    manifest, metadata = _synthetic_cohort(tmp_path)
    path = manifest if target == "manifest" else metadata
    fieldnames, rows = _read_tsv(path)
    if target == "manifest":
        fieldnames.remove("season")
        for row in rows:
            row.pop("season")
    else:
        fieldnames.remove("independent_sample")
        for row in rows:
            row.pop("independent_sample")
    _write_tsv(path, fieldnames, rows)

    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("missing required columns" in blocker for blocker in report["blockers"])


@pytest.mark.parametrize("target", ["manifest", "metadata"])
def test_wastewater_duplicate_sample_ids_block(tmp_path, target):
    manifest, metadata = _synthetic_cohort(tmp_path)
    path = manifest if target == "manifest" else metadata
    _rewrite_rows(path, lambda rows: rows[1].update(sample_id=rows[0]["sample_id"]))

    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("sample_id must be unique" in blocker for blocker in report["blockers"])


def test_wastewater_fewer_than_30_declared_independent_samples_blocks(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path, count=32)
    _rewrite_rows(
        metadata,
        lambda rows: [row.update(independent_sample="false") for row in rows[29:]],
    )
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert report["metrics"]["declared_independent_samples"] == 29
    assert any("at least 30 are required" in blocker for blocker in report["blockers"])


def test_wastewater_does_not_infer_independence_from_unique_rows(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path, count=32)
    _rewrite_rows(metadata, lambda rows: [row.update(independent_sample="false") for row in rows])
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert report["metrics"]["declared_independent_samples"] == 0
    assert any("cannot be inferred" in blocker for blocker in report["blockers"])


def test_wastewater_missing_stage_blocks(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(
        manifest,
        lambda rows: [row.update(stage="influent") for row in rows if row["stage"] == "effluent"],
    )
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any(
        "required stages" in blocker and "effluent" in blocker for blocker in report["blockers"]
    )


@pytest.mark.parametrize("column", ["site", "season", "depth_m", "batch"])
def test_wastewater_missing_covariate_blocks(tmp_path, column):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(manifest, lambda rows: rows[0].update({column: ""}))
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("site, season, depth_m and batch" in blocker for blocker in report["blockers"])


@pytest.mark.parametrize(
    "column",
    [
        "subject_id",
        "timepoint",
        "replicate",
        "coassembly_id",
        "host_reference",
        "annotation_database",
        "database_version",
    ],
)
def test_wastewater_missing_metadata_traceability_blocks(tmp_path, column):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(metadata, lambda rows: rows[0].update({column: ""}))
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("required metadata values are empty" in blocker for blocker in report["blockers"])


def test_wastewater_missing_validation_cohort_blocks(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(manifest, lambda rows: [row.update(cohort="discovery") for row in rows])
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert report["metrics"]["validation_cohort_declared"] is False
    assert any("cohort=validation" in blocker for blocker in report["blockers"])


def test_wastewater_missing_checksum_blocks(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(manifest, lambda rows: rows[0].update(read2_sha256=""))
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("paired-read sample" in blocker for blocker in report["blockers"])


def test_wastewater_warns_on_paired_coassembly_and_duplicate_file_evidence(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(metadata, lambda rows: rows[1].update(subject_id=rows[0]["subject_id"]))
    _rewrite_rows(metadata, lambda rows: rows[2].update(coassembly_id=rows[0]["coassembly_id"]))
    _rewrite_rows(manifest, lambda rows: rows[3].update(read1_sha256=rows[0]["read1_sha256"]))

    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "ready_for_preregistration"
    assert any("Repeated subject_id" in warning for warning in report["warnings"])
    assert any("Repeated coassembly_id" in warning for warning in report["warnings"])
    assert any("Checksum" in warning and "reused" in warning for warning in report["warnings"])
    assert any("Independence is not inferred" in warning for warning in report["warnings"])


def test_wastewater_manifest_metadata_id_mismatch_blocks(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(metadata, lambda rows: rows[0].update(sample_id="NOT_IN_MANIFEST"))
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "blocked"
    assert any("sample_id sets must match" in blocker for blocker in report["blockers"])


def test_wastewater_cli_exit_codes_and_json(tmp_path, capsys):
    assert wastewater.main(["check"]) == 2
    not_assessed = json.loads(capsys.readouterr().out)
    assert not_assessed["status"] == "not_assessed"

    manifest, metadata = _synthetic_cohort(tmp_path)
    assert wastewater.main(["check", "--manifest", str(manifest), "--metadata", str(metadata)]) == 0
    ready = json.loads(capsys.readouterr().out)
    assert ready["status"] == "ready_for_preregistration"

    assert e9.main(["preflight"]) == 1
    blocked = json.loads(capsys.readouterr().out)
    assert blocked["status"] == "blocked"
    assert blocked["study_status"] == "not_started"


def test_wastewater_preregistration_template_covers_required_design(tmp_path):
    output = tmp_path / "preregistration.md"
    assert wastewater.main(["preregistration-template", "--output", str(output)]) == 0
    text = output.read_text(encoding="utf-8")
    for required in (
        "H1",
        "H2",
        "H3",
        "H4",
        "Primary endpoint",
        "Statistical models",
        "Power analysis",
        "BH-FDR",
        "95% confidence",
        "Negative controls",
        "Sensitivity analyses",
        "Independent validation",
        "not_started",
    ):
        assert required in text


def test_wastewater_checksum_warning_handles_colons_in_sample_ids(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    _rewrite_rows(
        manifest,
        lambda rows: (
            rows[0].update(sample_id="a:x01"),
            rows[1].update(sample_id="a:y01"),
            rows[1].update(read1_sha256=rows[0]["read1_sha256"]),
        ),
    )
    _rewrite_rows(
        metadata,
        lambda rows: (
            rows[0].update(sample_id="a:x01"),
            rows[1].update(sample_id="a:y01"),
        ),
    )
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["status"] == "ready_for_preregistration"
    assert any("a:x01:read1_sha256" in warning for warning in report["warnings"])
    assert any("a:y01:read1_sha256" in warning for warning in report["warnings"])


def test_wastewater_report_binds_input_hashes(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    report = wastewater.assess_wastewater(manifest, metadata)
    assert report["checker_version"] == wastewater.CHECKER_VERSION
    assert report["assessed_at"].endswith("Z")
    assert report["inputs"]["manifest"]["sha256"] == wastewater._file_identity(manifest)["sha256"]
    assert report["inputs"]["metadata"]["sha256"] == wastewater._file_identity(metadata)["sha256"]


def test_wastewater_output_refuses_overwrite_and_input_collision(tmp_path):
    manifest, metadata = _synthetic_cohort(tmp_path)
    output = tmp_path / "report.json"
    assert (
        wastewater.main(
            [
                "check",
                "--manifest",
                str(manifest),
                "--metadata",
                str(metadata),
                "--output",
                str(output),
            ]
        )
        == 0
    )
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        wastewater.main(
            [
                "check",
                "--manifest",
                str(manifest),
                "--metadata",
                str(metadata),
                "--output",
                str(output),
            ]
        )
    with pytest.raises(ValueError, match="must not overwrite input"):
        wastewater.main(
            [
                "check",
                "--manifest",
                str(manifest),
                "--metadata",
                str(metadata),
                "--output",
                str(manifest),
            ]
        )


def test_e9_output_refuses_overwrite(tmp_path):
    output = tmp_path / "preflight.json"
    assert e9.main(["preflight", "--output", str(output)]) == 1
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        e9.main(["preflight", "--output", str(output)])


def test_wastewater_templates_match_checker_contract():
    manifest_header, _ = _read_tsv(TEMPLATE_DIR / "wastewater_manifest_template.tsv")
    metadata_header, _ = _read_tsv(TEMPLATE_DIR / "wastewater_metadata_template.tsv")
    assert manifest_header == [*wastewater.MANIFEST_REQUIRED_COLUMNS, "notes"]
    assert metadata_header == [*wastewater.METADATA_REQUIRED_COLUMNS, "notes"]
