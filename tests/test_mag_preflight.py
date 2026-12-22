from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest
from tools.evidence import mag_preflight


def test_profile_matrix_contains_single_and_multi_sample_modes() -> None:
    report = mag_preflight.build_preflight(profile="both", probe=False)
    assert report["selected_profiles"] == ["short_read_single", "short_read_multi"]
    assert report["profile_matrix"]["short_read_single"]["binning_mode"] == "single_sample"
    assert report["profile_matrix"]["short_read_multi"]["binning_mode"] == "multi_sample"
    assert set(report["tools"]) == {
        "fastp",
        "megahit",
        "metabat2",
        "checkm2",
        "coverm",
        "gtdbtk",
        "drep",
        "prodigal",
        "gunc",
        "bowtie2",
        "bowtie2-build",
        "samtools",
        "jgi_summarize_bam_contig_depths",
    }


def test_missing_tools_and_databases_are_blocked(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    for variable in ("GTDBTK_DATA_PATH", "CHECKM2_DATA_PATH", "CHECKM2DB", "GUNC_DB"):
        monkeypatch.delenv(variable, raising=False)
    report = mag_preflight.build_preflight(profile="single", probe=False)
    assert report["status"] == "blocked"
    assert set(report["missing"]) == set(report["tools"]) | set(report["databases"]) | {
        "input_checksums",
        "tool_probes",
    }


def test_probe_tool_records_hash_version_and_returncode(tmp_path, monkeypatch) -> None:
    executable = tmp_path / "fastp"
    executable.write_text("fake", encoding="utf-8")
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "fastp 0.23.4\n", ""),
    )
    record = mag_preflight.probe_tool(mag_preflight.TOOL_SPECS["fastp"], executable)
    assert record["status"] == "found"
    assert record["version"] == "fastp 0.23.4"
    assert record["returncode"] == 0
    assert len(record["sha256"]) == 64


def test_probe_failure_is_not_inventory_complete(tmp_path, monkeypatch) -> None:
    executable = tmp_path / "fastp"
    executable.write_text("fake", encoding="utf-8")
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 1, "", "failed"),
    )
    record = mag_preflight.probe_tool(mag_preflight.TOOL_SPECS["fastp"], executable)
    assert record["status"] == "probe_failed"
    assert record["error"] == "version probe exited 1"


def test_drep_probe_uses_help_and_checkm2_accepts_alternate_env(monkeypatch, tmp_path) -> None:
    assert mag_preflight.TOOL_SPECS["drep"].version_args == ("--help",)
    database = tmp_path / "checkm2db"
    database.mkdir()
    (database / "CHECKM2_DB").write_text("fixture", encoding="utf-8")
    monkeypatch.setenv("CHECKM2DB", str(database))
    record = mag_preflight.probe_database("checkm2", mag_preflight._resolve_database("checkm2", {}))
    assert record["status"] == "found"
    assert record["entry_count"] == 1


def test_drep_resolution_accepts_adapter_case(monkeypatch, tmp_path) -> None:
    executable = tmp_path / "dRep"
    executable.write_text("fake", encoding="utf-8")
    monkeypatch.setattr(
        mag_preflight.shutil,
        "which",
        lambda name: str(executable) if name == "dRep" else None,
    )
    assert mag_preflight._resolve_tool("drep", {}) == executable


def test_database_probe_rejects_empty_directory_and_empty_file_and_accepts_file(tmp_path) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    assert mag_preflight.probe_database("gunc", empty)["status"] == "invalid"
    empty_file = tmp_path / "empty.dmnd"
    empty_file.write_bytes(b"")
    assert mag_preflight.probe_database("gunc", empty_file)["status"] == "invalid"
    plain = tmp_path / "gunc.dmnd"
    plain.write_bytes(b"database-file")
    record = mag_preflight.probe_database("gunc", plain)
    assert record["status"] == "found"
    assert record["path_type"] == "file"
    assert record["sha256"]


def test_preflight_records_container_and_input_checksums(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    for variable in ("GTDBTK_DATA_PATH", "CHECKM2_DATA_PATH", "CHECKM2DB", "GUNC_DB"):
        monkeypatch.delenv(variable, raising=False)
    input_path = tmp_path / "reads_R1.fastq.gz"
    input_path.write_bytes(b"synthetic-reads-1")
    second_input = tmp_path / "reads_R2.fastq.gz"
    second_input.write_bytes(b"synthetic-reads-2")
    report = mag_preflight.build_preflight(
        profile="single",
        probe=False,
        container_digest="sha256:" + "0123456789abcdef" * 4,
        inputs=[str(input_path), str(second_input)],
    )
    assert report["container"]["status"] == "declared"
    assert report["inputs_inventory_complete"] is True
    assert report["inputs"][0]["sha256"]


def test_preflight_rejects_placeholder_container_digest(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    report = mag_preflight.build_preflight(
        profile="single",
        probe=False,
        container_digest="sha256:REPLACE_ME",
        inputs=[str(tmp_path / "R1"), str(tmp_path / "R2")],
    )
    assert report["status"] == "blocked"
    assert report["container"]["status"] == "invalid"
    assert "container_digest" in report["invalid"]


def _complete_inventory(tmp_path):
    tools = []
    for name in mag_preflight.TOOL_SPECS:
        path = tmp_path / f"{name}.exe"
        path.write_bytes(b"executable")
        tools.append(f"{name}={path}")
    databases = []
    for name in mag_preflight.DATABASE_SPECS:
        path = tmp_path / f"{name}.db"
        path.write_bytes(b"database")
        databases.append(f"{name}={path}")
    inputs = []
    for index, name in enumerate(("reads_R1.fastq.gz", "reads_R2.fastq.gz")):
        path = tmp_path / name
        path.write_bytes(f"reads-{index}".encode())
        inputs.append(str(path))
    return {
        "tools": tools,
        "databases": databases,
        "inputs": inputs,
        "container_digest": "sha256:" + "0123456789abcdef" * 4,
    }


def _cli_args(inventory, output_dir: Path) -> list[str]:
    args = [
        "--output-dir",
        str(output_dir),
        "--profile",
        "single",
        "--container-digest",
        inventory["container_digest"],
    ]
    for tool in inventory["tools"]:
        args.extend(["--tool", tool])
    for database in inventory["databases"]:
        args.extend(["--database", database])
    for input_path in inventory["inputs"]:
        args.extend(["--input", input_path])
    return args


def _hide_external_inventory(monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    for variable in ("GTDBTK_DATA_PATH", "CHECKM2_DATA_PATH", "CHECKM2DB", "GUNC_DB"):
        monkeypatch.delenv(variable, raising=False)


def test_inventory_complete_requires_executed_probes_and_distinct_nonempty_inputs(
    tmp_path, monkeypatch
) -> None:
    inventory = _complete_inventory(tmp_path)
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    report = mag_preflight.build_preflight(profile="single", probe=True, **inventory)
    assert report["status"] == "inventory_complete"
    assert report["probe_mode"] == "executed"
    assert report["inputs_inventory_complete"] is True
    assert report["inputs_ready"] is True
    assert report["unique_inputs"] == 2


def test_inventory_complete_is_not_execution_authorization_or_scientific_evidence(
    tmp_path, monkeypatch
) -> None:
    inventory = _complete_inventory(tmp_path)
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    report = mag_preflight.build_preflight(profile="single", probe=True, **inventory)
    assert report["status"] == "inventory_complete"
    assert report["execution_authorized"] is False
    assert report["scientific_evidence"] is False
    assert any("does not authorize execution" in limit for limit in report["limits"])

    markdown = mag_preflight.render_markdown(report)
    assert "Status: **inventory_complete**" in markdown
    assert "Inputs inventory complete: True" in markdown
    assert "Execution authorized: false" in markdown
    assert "Scientific evidence: false" in markdown
    assert "Inputs ready:" not in markdown


def test_inventory_only_cannot_be_inventory_complete(tmp_path) -> None:
    inventory = _complete_inventory(tmp_path)
    report = mag_preflight.build_preflight(profile="single", probe=False, **inventory)
    assert report["status"] == "blocked"
    assert report["probe_mode"] == "inventory_only"
    assert "tool_probes" in report["missing"]


def test_duplicate_and_empty_inputs_cannot_be_inventory_complete(tmp_path, monkeypatch) -> None:
    inventory = _complete_inventory(tmp_path)
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    duplicate = mag_preflight.build_preflight(
        profile="single",
        probe=True,
        **{**inventory, "inputs": [inventory["inputs"][0]] * 2},
    )
    assert duplicate["status"] == "blocked"
    assert duplicate["unique_inputs"] == 1
    assert duplicate["unique_input_paths"] == 1

    same_content = tmp_path / "same_content_R2.fastq.gz"
    same_content.write_bytes(Path(inventory["inputs"][0]).read_bytes())
    duplicate_content = mag_preflight.build_preflight(
        profile="single",
        probe=True,
        **{**inventory, "inputs": [inventory["inputs"][0], str(same_content)]},
    )
    assert duplicate_content["status"] == "blocked"
    assert duplicate_content["unique_inputs"] == 1
    assert duplicate_content["unique_input_paths"] == 2
    assert "duplicate_input_contents" in duplicate_content["invalid"]

    empty = tmp_path / "empty.fastq.gz"
    empty.write_bytes(b"")
    empty_input = mag_preflight.build_preflight(
        profile="single",
        probe=True,
        **{**inventory, "inputs": [inventory["inputs"][0], str(empty)]},
    )
    assert empty_input["status"] == "blocked"
    assert "input_files" in empty_input["invalid"]


def test_all_zero_container_digest_is_invalid(tmp_path, monkeypatch) -> None:
    inventory = _complete_inventory(tmp_path)
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    report = mag_preflight.build_preflight(
        profile="single",
        probe=True,
        **{**inventory, "container_digest": "sha256:" + "0" * 64},
    )
    assert report["status"] == "blocked"
    assert report["container"]["status"] == "invalid"


def test_cli_rejects_output_input_collision_before_writing(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    output = tmp_path / "preflight"
    output.mkdir()
    collision = output / "mag_preflight.json"
    collision.write_text("original input", encoding="utf-8")
    with pytest.raises(ValueError, match="protected path"):
        mag_preflight.main(
            [
                "--output-dir",
                str(output),
                "--profile",
                "single",
                "--input",
                str(collision),
                "--force",
            ]
        )
    assert collision.read_text(encoding="utf-8") == "original input"
    assert not (output / "mag_preflight.md").exists()


def test_cli_rejects_output_inside_database_directory(tmp_path, monkeypatch) -> None:
    _hide_external_inventory(monkeypatch)
    database = tmp_path / "database"
    database.mkdir()
    marker = database / "marker"
    marker.write_text("original", encoding="utf-8")
    output = database / "reports"

    with pytest.raises(ValueError, match="protected path"):
        mag_preflight.main(
            [
                "--output-dir",
                str(output),
                "--profile",
                "single",
                "--database",
                f"gunc={database}",
                "--no-probe",
            ]
        )

    assert marker.read_text(encoding="utf-8") == "original"
    assert not output.exists()


@pytest.mark.parametrize("protected_kind", ["input", "tool", "database"])
def test_cli_rejects_output_equal_to_protected_directory(
    tmp_path, monkeypatch, protected_kind: str
) -> None:
    _hide_external_inventory(monkeypatch)
    protected = tmp_path / "protected"
    protected.mkdir()
    option = {
        "input": "--input",
        "tool": "--tool",
        "database": "--database",
    }[protected_kind]
    if protected_kind == "input":
        declaration = str(protected / "reads_R1.fastq.gz")
        (protected / "reads_R1.fastq.gz").write_bytes(b"reads")
    elif protected_kind == "tool":
        declaration = f"fastp={protected / 'fastp.exe'}"
        (protected / "fastp.exe").write_bytes(b"executable")
    else:
        declaration = f"gunc={protected}"
        (protected / "marker").write_text("database", encoding="utf-8")

    with pytest.raises(ValueError, match="protected path"):
        mag_preflight.main(
            [
                "--output-dir",
                str(protected),
                "--profile",
                "single",
                option,
                declaration,
                "--no-probe",
            ]
        )

    assert not (protected / "mag_preflight.json").exists()
    assert not (protected / "mag_preflight.md").exists()


@pytest.mark.parametrize("protected_kind", ["input", "tool"])
def test_cli_rejects_output_inside_declared_file_parent(
    tmp_path, monkeypatch, protected_kind: str
) -> None:
    _hide_external_inventory(monkeypatch)
    protected = tmp_path / "protected"
    protected.mkdir()
    if protected_kind == "input":
        path = protected / "reads_R1.fastq.gz"
        option = "--input"
        declaration = str(path)
    else:
        path = protected / "fastp.exe"
        option = "--tool"
        declaration = f"fastp={path}"
    path.write_bytes(b"protected")
    output = protected / "reports"

    with pytest.raises(ValueError, match="protected path"):
        mag_preflight.main(
            [
                "--output-dir",
                str(output),
                "--profile",
                "single",
                option,
                declaration,
                "--no-probe",
            ]
        )

    assert not output.exists()


def test_cli_rejects_output_database_file_collision(tmp_path, monkeypatch) -> None:
    _hide_external_inventory(monkeypatch)
    output = tmp_path / "preflight"
    output.mkdir()
    collision = output / "mag_preflight.json"
    collision.write_bytes(b"original database")

    with pytest.raises(ValueError, match="output must not overwrite input"):
        mag_preflight.main(
            [
                "--output-dir",
                str(output),
                "--profile",
                "single",
                "--database",
                f"gunc={collision}",
                "--force",
                "--no-probe",
            ]
        )

    assert collision.read_bytes() == b"original database"
    assert not (output / "mag_preflight.md").exists()


def test_cli_complete_inventory_remains_inventory_only_after_identity_revalidation(
    tmp_path, monkeypatch
) -> None:
    protected = tmp_path / "protected"
    protected.mkdir()
    inventory = _complete_inventory(protected)
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    output = tmp_path / "reports"

    assert mag_preflight.main(_cli_args(inventory, output)) == 0

    report = json.loads((output / "mag_preflight.json").read_text(encoding="utf-8"))
    assert report["status"] == "inventory_complete"
    assert report["execution_authorized"] is False
    assert report["scientific_evidence"] is False
    assert "protected_identity_errors" not in report


@pytest.mark.parametrize("database_kind", ["file", "directory"])
def test_cli_post_write_database_identity_change_blocks_report(
    tmp_path, monkeypatch, database_kind: str
) -> None:
    protected = tmp_path / "protected"
    protected.mkdir()
    inventory = _complete_inventory(protected)
    database = protected / "gunc.db"
    if database_kind == "directory":
        database.unlink()
        database.mkdir()
        (database / "marker").write_text("original", encoding="utf-8")
        inventory["databases"] = [
            f"gunc={database}" if item.startswith("gunc=") else item
            for item in inventory["databases"]
        ]
    monkeypatch.setattr(
        mag_preflight.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, "tool 1.0\n", ""),
    )
    original_write = mag_preflight.write_json_output

    def write_then_mutate(path, payload, **kwargs):
        result = original_write(path, payload, **kwargs)
        if payload.get("status") == "inventory_complete":
            if database_kind == "file":
                database.write_bytes(b"mutated database")
            else:
                (database / "added-by-report-write").write_text("mutated", encoding="utf-8")
        return result

    monkeypatch.setattr(mag_preflight, "write_json_output", write_then_mutate)
    output = tmp_path / "reports"

    assert mag_preflight.main(_cli_args(inventory, output)) == 2

    report = json.loads((output / "mag_preflight.json").read_text(encoding="utf-8"))
    assert report["status"] == "blocked"
    assert "protected_identity_changed" in report["invalid"]
    assert report["protected_identity_errors"]
    assert report["execution_authorized"] is False
    assert report["scientific_evidence"] is False
    assert "Status: **blocked**" in (output / "mag_preflight.md").read_text(encoding="utf-8")


def test_explicit_paths_reject_unknown_names() -> None:
    with pytest.raises(ValueError, match="unknown explicit paths"):
        mag_preflight.build_preflight(tools=["not_a_tool= somewhere"])


def test_cli_writes_blocked_report_and_refuses_overwrite(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(mag_preflight.shutil, "which", lambda name: None)
    for variable in ("GTDBTK_DATA_PATH", "CHECKM2_DATA_PATH", "CHECKM2DB", "GUNC_DB"):
        monkeypatch.delenv(variable, raising=False)
    output = tmp_path / "preflight"
    assert mag_preflight.main(["--output-dir", str(output), "--profile", "single"]) == 2
    assert (output / "mag_preflight.json").is_file()
    assert (output / "mag_preflight.md").is_file()
    with pytest.raises(FileExistsError):
        mag_preflight.main(["--output-dir", str(output), "--profile", "single"])
