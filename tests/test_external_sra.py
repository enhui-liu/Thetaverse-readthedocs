"""SRA command contracts and simulated execution; no network or real samples."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from thetaverse.core.exceptions import ValidationError
from thetaverse.external import FasterqDumpRunner, SraPrefetchRunner
from thetaverse.workflows import build_workflow


@pytest.fixture
def toolkit(tmp_path, monkeypatch):
    script = (
        f"#!{sys.executable}\n"
        + r"""
import os
import sys
from pathlib import Path

if sys.argv[1:] == ["--version"]:
    print("simulated SRA Toolkit 3.0")
    raise SystemExit(0)
args = sys.argv[1:]
kind = Path(sys.argv[0]).stem
with Path(os.environ["CALL_LOG"]).open("a") as log:
    log.write(kind + "\n")
mode = os.environ.get("MODE", "paired")
if kind == "prefetch":
    accession = args[0]
    output = Path(args[args.index("--output-directory") + 1])
    assert output.name == accession
    output.mkdir(parents=True, exist_ok=True)
    if mode == "no_archive":
        (output / "download.log").write_text("no archive")
    else:
        (output / (accession + ".sra")).write_bytes(b"simulated archive")
        (output / "reference.sidecar").write_bytes(b"simulated sidecar")
else:
    source = Path(args[0])
    assert source.is_dir()
    assert (source / "reference.sidecar").read_bytes() == b"simulated sidecar"
    accession = source.name
    output = Path(args[args.index("--outdir") + 1])
    assert output.name == accession
    if output.exists() and any(output.glob("*.fastq")) and "--force" not in args:
        raise SystemExit(3)
    output.mkdir(parents=True, exist_ok=True)
    suffixes = ("",) if mode == "single" else ("", "_1", "_2")
    for suffix in suffixes:
        text = "@artificial\nACGT\n+\nIIII\n"
        if mode == "malformed":
            text = "@artificial\nACGT\n+\nI\n"
        elif mode == "empty":
            text = ""
        (output / (accession + suffix + ".fastq")).write_text(text)
"""
    )
    for name, variable in (("prefetch", "PREFETCH_EXE"), ("fasterq-dump", "FASTERQ_DUMP_EXE")):
        executable = tmp_path / name
        executable.write_text(script)
        if os.name == "nt":
            launcher = executable.with_name(executable.name + ".bat")
            launcher.write_text(
                f'@chcp 65001 >nul\n@"{sys.executable}" "{executable}" %*\n', encoding="utf-8"
            )
            executable = launcher
        else:
            executable.chmod(0o755)
        monkeypatch.setenv(variable, str(executable))
    calls = tmp_path / "calls.log"
    monkeypatch.setenv("CALL_LOG", str(calls))
    return calls


@pytest.mark.parametrize("accession", ["SRR000001", "ERR42", "DRR123"])
def test_sra_planning_preserves_accession_container_without_side_effects(tmp_path, accession):
    root = tmp_path / "output with spaces; literal"
    workflow = build_workflow(
        "sra",
        inputs={"accession": accession},
        output_dir=root,
        threads=3,
        options={"fetch": {"max_size": "40G"}, "fastq": {"split_files": True}},
    )
    fetch, fastq = workflow.steps
    assert fetch.argv[-2:] == ("--max-size", "40G")
    assert fetch.argv[fetch.argv.index("--output-directory") + 1] == str(root / "sra" / accession)
    assert fastq.inputs == fetch.outputs
    assert fastq.argv[1] == str(fetch.outputs[0])
    assert fastq.argv[-1] == "--split-files"
    assert fastq.depends_on == ("fetch",)
    assert not workflow.run(dry_run=True).verified
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "accession", ["SRP123", "SRR", "srr123", "../SRR123", "--help", Path("SRR1")]
)
def test_sra_rejects_non_run_accessions(tmp_path, accession):
    with pytest.raises(ValueError, match="SRA run ID"):
        build_workflow("sra", inputs={"accession": accession}, output_dir=tmp_path)


@pytest.mark.parametrize("max_size", ["", "0", "-1", "20GB", "--help", 20])
def test_prefetch_rejects_invalid_size(tmp_path, max_size):
    with pytest.raises(ValueError, match="max_size"):
        SraPrefetchRunner(dry_run=True).build_command("SRR1", tmp_path, max_size=max_size)


@pytest.mark.parametrize("threads", [0, -1, True, 1.5])
def test_fasterq_validates_threads(tmp_path, threads):
    with pytest.raises(ValueError, match="threads"):
        FasterqDumpRunner(dry_run=True).build_command(
            tmp_path / "input" / "SRR1", tmp_path / "output", threads=threads
        )


def test_fasterq_requires_local_input_and_keeps_outputs_separate(tmp_path, toolkit):
    source = tmp_path / "sra" / "SRR1"
    with pytest.raises(ValueError, match="overlap"):
        FasterqDumpRunner(dry_run=True).build_command(source, source.parent)
    with pytest.raises(ValidationError, match="archive"):
        FasterqDumpRunner().export(source, tmp_path / "fastq")
    assert not toolkit.exists()


@pytest.mark.parametrize("mode, expected_files", [("single", 1), ("paired", 3)])
def test_sra_workflow_executes_and_resumes_with_all_sidecars(
    tmp_path, toolkit, monkeypatch, mode, expected_files
):
    monkeypatch.setenv("MODE", mode)
    workflow = build_workflow(
        "sra",
        inputs={"accession": "SRR1"},
        output_dir=tmp_path / "run",
        options={"fastq": {"force": True}},
    )
    first = workflow.run()
    assert first.verified
    assert toolkit.read_text().splitlines() == ["prefetch", "fasterq-dump"]
    fastqs = sorted(workflow.steps[1].outputs[0].glob("*.fastq"))
    assert len(fastqs) == expected_files
    resumed = workflow.run()
    assert resumed.verified
    assert all(command.manifest_verified for command in resumed.commands.values())
    assert len(toolkit.read_text().splitlines()) == 2
    fastqs[0].write_text("damaged")
    assert workflow.run().verified
    assert toolkit.read_text().splitlines() == ["prefetch", "fasterq-dump", "fasterq-dump"]
    # Sidecars are part of the download evidence, not just the primary archive.
    (workflow.steps[0].outputs[0] / "reference.sidecar").write_text("damaged")
    assert workflow.run().verified
    assert toolkit.read_text().splitlines()[-1] == "prefetch"


@pytest.mark.parametrize("mode", ["no_archive", "empty", "malformed"])
def test_failed_output_validation_does_not_leave_success_manifest(tmp_path, toolkit, mode):
    workflow = build_workflow("sra", inputs={"accession": "ERR1"}, output_dir=tmp_path / "run")
    with pytest.raises(ValidationError):
        workflow.run(env={"MODE": mode})
    manifests = list((workflow.work_dir / "manifests").glob("*.json"))
    assert len(manifests) == (0 if mode == "no_archive" else 1)
    if mode == "no_archive":
        assert toolkit.read_text().splitlines() == ["prefetch"]


def test_direct_adapters_validate_and_preserve_default_size_limit(tmp_path, toolkit):
    fetch = SraPrefetchRunner(manifest_dir=tmp_path / "manifests", resume=True)
    command = fetch.build_command("DRR1", tmp_path / "sra")
    assert "--max-size" not in command
    downloaded = fetch.fetch("DRR1", tmp_path / "sra")
    assert downloaded.real_success
    exporter = FasterqDumpRunner(manifest_dir=tmp_path / "manifests", resume=True)
    result = exporter.export(downloaded.outputs[0], tmp_path / "fastq", temp_dir=tmp_path / "tmp")
    assert result.real_success
    assert exporter.export(
        downloaded.outputs[0], tmp_path / "fastq", temp_dir=tmp_path / "tmp"
    ).manifest_verified


def test_direct_failed_validation_invalidates_manifest(tmp_path, toolkit, monkeypatch):
    monkeypatch.setenv("MODE", "no_archive")
    runner = SraPrefetchRunner(manifest_dir=tmp_path / "manifests")
    with pytest.raises(ValidationError, match="archive"):
        runner.fetch("SRR1", tmp_path / "sra")
    assert not list((tmp_path / "manifests").glob("*.json"))


def test_direct_dry_run_does_not_fetch_or_create_files(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", "")
    archive = SraPrefetchRunner(dry_run=True).fetch("SRR1", tmp_path / "sra")
    fastq = FasterqDumpRunner(dry_run=True).export(archive.outputs[0], tmp_path / "fastq")
    assert archive.dry_run and fastq.dry_run
    assert not list(tmp_path.iterdir())


def test_sralite_and_optional_empty_unpaired_fastq_are_accepted(tmp_path):
    archive = tmp_path / "sra" / "SRR1"
    archive.mkdir(parents=True)
    (archive / "SRR1.sralite").write_bytes(b"artificial archive")
    SraPrefetchRunner._validate_output(archive)
    fastq = tmp_path / "fastq" / "SRR1"
    fastq.mkdir(parents=True)
    (fastq / "SRR1.fastq").touch()
    for mate in (1, 2):
        (fastq / f"SRR1_{mate}.fastq").write_text("@artificial\nACGT\n+\nIIII\n")
    FasterqDumpRunner._validate_output(fastq)
