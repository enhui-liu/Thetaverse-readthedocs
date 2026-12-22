"""S4 planning/input boundaries; these fixtures are not raw CAMI runs."""

import gzip
import hashlib

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


def paired(tmp_path, *, gz=False):
    paths = []
    for mate in [1, 2]:
        path = tmp_path / (f"R{mate}.fastq" + (".gz" if gz else ""))
        content = f"@read1/{mate}\nACGTN\n+\nIIIII\n@read2/{mate}\nTGCAA\n+\nHHHHH\n"
        if gz:
            with gzip.open(path, "wt", encoding="ascii") as handle:
                handle.write(content)
        else:
            path.write_text(content)
        paths.append(path)
    return pd.DataFrame(
        {"sample_id": ["explicit-sample"], "reads_1": [paths[0].name], "reads_2": [paths[1].name]}
    )


@pytest.mark.parametrize("gz", [False, True])
def test_full_paired_scan_hashes_and_metadata_are_explicit(tmp_path, gz):
    manifest = paired(tmp_path, gz=gz)
    manifest.attrs["source"] = "constructed fixture"
    for mate in [1, 2]:
        manifest[f"sha256_{mate}"] = hashlib.sha256(
            (tmp_path / manifest.iloc[0][f"reads_{mate}"]).read_bytes()
        ).hexdigest()
    actual = tv.workflow.validate_paired_manifest(
        manifest, base_dir=tmp_path, scan_reads=True, hash_files=True
    )
    assert actual.verified_pairs.tolist() == [2]
    assert actual.sample_id.tolist() == ["explicit-sample"]
    assert actual.attrs["source"] == "constructed fixture"
    state = actual.attrs["input_verification"]
    assert state["all_expected_checksums_verified"]
    assert not state["biological_independence_verified"] and not state["complete_workflow_verified"]
    assert manifest.reads_1.iloc[0].startswith("R1")


def test_paths_only_audit_is_not_a_full_fastq_check(tmp_path):
    manifest = paired(tmp_path)
    actual = tv.workflow.validate_paired_manifest(manifest, base_dir=tmp_path)
    assert "verified_pairs" not in actual
    assert not actual.attrs["input_verification"]["four_line_fastq_scanned"]
    hashed = tv.workflow.validate_paired_manifest(manifest, base_dir=tmp_path, hash_files=True)
    assert hashed.attrs["input_verification"]["raw_file_hashes_computed"]
    assert not hashed.attrs["input_verification"]["all_expected_checksums_verified"]


@pytest.mark.parametrize(
    "fault",
    [
        "sample_duplicate",
        "index_duplicate",
        "shared_mates",
        "missing_mate",
        "wrong_id",
        "wrong_mate",
        "conflicting_mate",
        "unpaired_tail",
        "quality_length",
        "bad_plus",
        "wrong_plus_id",
        "empty_gzip",
        "wrong_hash",
        "bad_hash",
        "truncated_gzip",
    ],
)
def test_invalid_paired_inputs_fail_without_silent_alignment(tmp_path, fault):
    manifest = paired(tmp_path)
    second = tmp_path / "R2.fastq"
    if fault == "sample_duplicate":
        manifest = pd.concat([manifest, manifest], ignore_index=True)
    if fault == "index_duplicate":
        manifest = pd.concat([manifest, manifest.assign(sample_id="other")])
    if fault == "shared_mates":
        manifest["reads_2"] = manifest.reads_1
    if fault == "missing_mate":
        manifest["reads_2"] = "missing.fastq"
    if fault == "wrong_id":
        second.write_text(second.read_text().replace("read1", "other"))
    if fault == "wrong_mate":
        second.write_text(second.read_text().replace("/2", "/1"))
    if fault == "conflicting_mate":
        second.write_text(second.read_text().replace("@read1/2", "@read1/2 1:N:0:1"))
    if fault == "unpaired_tail":
        second.write_text("\n".join(second.read_text().splitlines()[:4]) + "\n")
    if fault == "quality_length":
        second.write_text(second.read_text().replace("IIIII", "IIII"))
    if fault == "bad_plus":
        second.write_text(second.read_text().replace("\n+\n", "\n-\n"))
    if fault == "wrong_plus_id":
        second.write_text(second.read_text().replace("\n+\n", "\n+other\n"))
    if fault in {"empty_gzip", "truncated_gzip"}:
        p = tmp_path / "empty.fastq.gz"
        with gzip.open(p, "wt") as f:
            f.write("")
        if fault == "truncated_gzip":
            p.write_bytes(p.read_bytes()[:10])
        manifest["reads_2"] = p.name
    if fault == "wrong_hash":
        manifest["sha256_1"] = "0" * 64
    if fault == "bad_hash":
        manifest["sha256_1"] = "unknown"
    with pytest.raises(ValidationError):
        tv.workflow.validate_paired_manifest(
            manifest, base_dir=tmp_path, scan_reads=True, hash_files=True
        )


@pytest.mark.parametrize("name", ["A", "B", "reference-paper", "reference-archive"])
def test_profile_planning_does_not_execute_or_promote_maturity(name, tmp_path):
    before = list(tmp_path.iterdir())
    profile = tv.workflow.get_reference_profile(name)
    assert profile["execution_state"] == "planning_definition_only"
    assert not profile["complete_reference_validated"]
    seen = set()
    for stage in profile["stages"]:
        assert set(stage["depends_on"]) <= seen
        seen.add(stage["name"])
    profile["stages"].clear()
    assert tv.workflow.get_reference_profile(name)["stages"]
    result = tv.workflow.reference_readiness(name, {})
    assert result["missing"]
    assert not result["ready_for_scientific_execution"]
    assert before == list(tmp_path.iterdir())


def test_paper_archive_parameters_and_tool_choices_are_not_substituted():
    paper = tv.workflow.get_reference_profile("reference-paper")
    archive = tv.workflow.get_reference_profile("reference-archive")
    assert paper["parameters"]["sourmash.scaled"] == 10
    assert archive["parameters"]["sourmash.scaled"] == 100
    assert paper["parameters"]["abundance.min_base_quality"] == 20
    assert archive["parameters"]["abundance.min_base_quality"] == 0
    assert paper["parameters"]["taxonomy.confidence"] is None
    assert archive["parameters"]["taxonomy.confidence"] == 0
    assert paper["parameters"]["abundance.metric"] is None
    assert archive["parameters"]["abundance.metric"] == "TPM"
    assert paper["parameters"]["quality.where"] == "completeness>50"
    tools = {t for s in archive["stages"] for t in s["tools"]}
    assert {"spades.py", "busco", "sourmash", "kraken2"} <= tools
    assert not {"megahit", "checkm2", "gtdbtk"} & tools


def test_existing_recipe_api_and_two_reference_origins_remain_distinct():
    from thetaverse.workflows import build_workflow

    assert tv.workflow.build_workflow is build_workflow
    a = tv.workflow.get_reference_profile("A")
    b = tv.workflow.get_reference_profile("B")
    assert {"metaphlan", "humann"} <= {t for s in a["stages"] for t in s["tools"]}
    assert {"megahit", "DAS_Tool", "checkm2", "gunc", "gtdbtk"} <= {
        t for s in b["stages"] for t in s["tools"]
    }


def test_resource_presence_and_declared_hash_are_not_database_validation(tmp_path):
    fake = tmp_path / "present.dat"
    fake.write_text("not a database")
    result = tv.workflow.reference_readiness(
        "A", {"metaphlan_db": {"path": fake, "version": "declared", "sha256": "a" * 64}}
    )
    row = next(x for x in result["resources"] if x["id"] == "metaphlan_db")
    assert row["state"] == "path_present_not_validated"
    assert not row["checksum_verified"]
    assert not result["complete_reference_validated"]


def test_unknown_profile_and_resource_mapping_are_rejected():
    with pytest.raises(ValidationError):
        tv.workflow.get_reference_profile("all-metagenomics")
    with pytest.raises(ValidationError):
        tv.workflow.reference_readiness("A", [])
