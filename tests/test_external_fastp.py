"""fastp I/O and resume contracts using artificial files and a simulated tool."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from thetaverse.core.exceptions import ValidationError
from thetaverse.external import FastpRunner


@pytest.fixture
def fastp(tmp_path):
    executable = tmp_path / "fastp"
    executable.write_text(
        f"#!{sys.executable}\n"
        + r"""
import os
import sys
from pathlib import Path

args = sys.argv[1:]
if args == ["--version"]:
    print("simulated fastp 1.0")
    raise SystemExit(0)
def value(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default
mode = os.environ.get("FASTP_TEST_MODE", "normal")
with Path(os.environ["FASTP_TEST_CALLS"]).open("a") as log:
    log.write("run\n")
for input_flag, output_flag in (("-i", "-o"), ("-I", "-O")):
    if input_flag in args and mode != "missing_reads":
        content = Path(value(input_flag)).read_bytes()
        Path(value(output_flag)).write_bytes(b"" if mode == "empty_reads" else content)
for flag, default, content in (("-h", "fastp.html", "<html>simulated</html>"),
                               ("-j", "fastp.json", '{"summary": {}}')):
    if mode != "missing_report":
        Path(value(flag, default)).write_text("" if mode == "empty_report" else content)
"""
    )
    if os.name == "nt":
        launcher = executable.with_name(executable.name + ".bat")
        launcher.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{executable}" %*\n', encoding="utf-8"
        )
        executable = launcher
    else:
        executable.chmod(0o755)
    calls = tmp_path / "calls.log"
    return FastpRunner(
        executable=executable,
        resume=True,
        manifest_dir=tmp_path / "manifests",
        env={"FASTP_TEST_CALLS": str(calls)},
    ), calls


def _reads(tmp_path):
    reads = [tmp_path / "R1.fq", tmp_path / "R2.fq"]
    for path in reads:
        path.write_text("@artificial\nACGT\n+\nIIII\n")
    return reads


@pytest.mark.parametrize("paired", [False, True])
def test_fastp_tracks_inputs_and_reports_and_invalidates_resume(tmp_path, fastp, paired):
    runner, calls = fastp
    r1, r2 = _reads(tmp_path)
    out1, out2 = tmp_path / "clean" / "R1.fq", tmp_path / "clean" / "R2.fq"
    html, report = tmp_path / "reports" / "qc.html", tmp_path / "reports" / "qc.json"
    options = {"html": html, "json": report}
    if paired:
        options.update(reads_2=r2, output_2=out2)
    first = runner.filter(r1, out1, **options)
    assert first.real_success
    assert first.outputs == [out1, *([out2] if paired else []), html, report]
    assert runner.provenance[-1].inputs == [str(r1), *([str(r2)] if paired else [])]
    assert runner.filter(r1, out1, **options).manifest_verified
    assert calls.read_text().splitlines() == ["run"]
    changed = r2 if paired else r1
    changed.write_text("@changed\nTGCA\n+\nIIII\n")
    assert runner.filter(r1, out1, **options).executed
    assert (out2 if paired else out1).read_bytes() == changed.read_bytes()
    for path in (html, report):
        path.unlink()
        assert runner.filter(r1, out1, **options).executed
    assert len(calls.read_text().splitlines()) == 4


def test_fastp_tracks_default_report_paths_without_changing_tool_defaults(
    tmp_path, fastp, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    runner, _ = fastp
    reads, _ = _reads(tmp_path)
    result = runner.filter(reads, tmp_path / "clean.fq")
    assert result.outputs[-2:] == [Path("fastp.html"), Path("fastp.json")]
    assert runner.filter(reads, tmp_path / "clean.fq").manifest_verified


@pytest.mark.parametrize("mode", ["missing_reads", "missing_report", "empty_report"])
def test_fastp_does_not_attest_to_missing_outputs_or_empty_reports(tmp_path, fastp, mode):
    runner, _ = fastp
    runner.env_overrides["FASTP_TEST_MODE"] = mode
    reads, _ = _reads(tmp_path)
    with pytest.raises(ValidationError, match="missing outputs or empty reports"):
        runner.filter(
            reads, tmp_path / "clean.fq", html=tmp_path / "qc.html", json=tmp_path / "qc.json"
        )
    assert not list((tmp_path / "manifests").glob("*.json"))


def test_fastp_accepts_empty_cleaned_reads_when_all_are_filtered(tmp_path, fastp):
    runner, _ = fastp
    runner.env_overrides["FASTP_TEST_MODE"] = "empty_reads"
    reads, _ = _reads(tmp_path)
    result = runner.filter(
        reads, tmp_path / "clean.fq", html=tmp_path / "qc.html", json=tmp_path / "qc.json"
    )
    assert result.real_success and result.outputs[0].stat().st_size == 0


@pytest.mark.parametrize(
    "options",
    [
        {"reads_2": "r2"},
        {"output_2": "o2"},
        {"threads": 0},
        {"threads": True},
        {"threads": -1},
        {"threads": 1.5},
        {"--in2": "r2"},
        {"--json": "report"},
    ],
)
def test_fastp_rejects_ambiguous_pairing_or_overridden_contracts(options):
    with pytest.raises(ValueError):
        FastpRunner(dry_run=True).build_command("r1", "o1", **options)


@pytest.mark.parametrize("collision", ["input", "mate", "report"])
def test_fastp_rejects_overlapping_inputs_outputs_and_reports(tmp_path, collision):
    output = tmp_path / "clean.fq"
    reads = output if collision == "input" else tmp_path / "reads.fq"
    options = {"html": tmp_path / "report.html", "json": tmp_path / "report.json"}
    if collision == "mate":
        options.update(reads_2=tmp_path / "R2.fq", output_2=output)
    elif collision == "report":
        options["html"] = output
    with pytest.raises(ValueError, match="distinct paths"):
        FastpRunner(dry_run=True).filter(reads, output, **options)
    assert not list(tmp_path.iterdir())


def test_fastp_dry_run_keeps_trimming_options_and_creates_no_files(tmp_path):
    runner = FastpRunner(executable="fastp", dry_run=True)
    result = runner.filter(
        tmp_path / "reads with spaces.fq",
        tmp_path / "clean.fq",
        html=tmp_path / "reports" / "qc.html",
        json=tmp_path / "reports" / "qc.json",
        **{"--trim_front1": 4, "--detect_adapter_for_pe": True},
    )
    assert result.dry_run and len(result.outputs) == 3
    assert result.argv[result.argv.index("--trim_front1") + 1] == "4"
    assert "--detect_adapter_for_pe" in result.argv
    assert not list(tmp_path.iterdir())
