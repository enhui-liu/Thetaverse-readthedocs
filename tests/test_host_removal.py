"""Host filtering contracts on artificial SAM records, without reference downloads."""

from __future__ import annotations

import os
import shutil
import sys

import pytest

from thetaverse.external import Bowtie2Runner, SamtoolsRunner
from thetaverse.workflows import build_workflow


def _sam(paired=True, only_host=False):
    records = [("mapped", 99), ("mapped", 147)] if paired else [("mapped", 0)]
    if not only_host:
        records += (
            [
                ("keep", 141),
                ("mixed", 73),
                ("keep", 77),
                ("mixed", 133),
                ("orphan", 77),
                ("secondary", 333),
                ("supplementary", 2125),
            ]
            if paired
            else [("keep", 4), ("secondary", 260), ("supplementary", 2052)]
        )
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:host\tLN:100"]
    for name, flag in records:
        reference, position, cigar = ("*", 0, "*") if flag & 4 else ("host", 1, "4M")
        lines.append(f"{name}\t{flag}\t{reference}\t{position}\t0\t{cigar}\t*\t0\t0\tACGT\tIIII")
    return "\n".join(lines) + "\n"


@pytest.fixture
def toolchain(tmp_path, monkeypatch):
    script = (
        f"#!{sys.executable}\n"
        + r"""
import hashlib
import os
import sys
from collections import defaultdict
from pathlib import Path

args = sys.argv[1:]
kind = Path(sys.argv[0]).stem
if args == ["--version"]:
    print("simulated " + kind + " 1.0")
    raise SystemExit(0)
def value(flag):
    return args[args.index(flag) + 1]
stage = kind if kind != "samtools" else args[0]
with Path(os.environ["HOST_TEST_CALLS"]).open("a") as log:
    log.write(stage + "\n")
if kind == "bowtie2-build":
    assert "--large-index" in args
    digest = hashlib.sha256(Path(args[-2]).read_bytes()).hexdigest()
    for suffix in ("1", "2", "3", "4", "rev.1", "rev.2"):
        Path(args[-1] + "." + suffix + ".bt2l").write_text(digest)
elif kind == "bowtie2":
    assert "--no-unal" not in args and "--no-mixed" not in args
    Path(value("-S")).write_text(Path(os.environ["HOST_TEST_SAM"]).read_text())
else:
    lines = Path(args[-1]).read_text().splitlines()
    headers = [line for line in lines if line.startswith("@")]
    records = [line.split("\t") for line in lines if not line.startswith("@")]
    if args[0] == "view":
        required, excluded = int(value("-f")), int(value("-F"))
        records = [r for r in records if int(r[1]) & required == required and not int(r[1]) & excluded]
    elif args[0] == "sort":
        assert "-n" in args
        records.sort(key=lambda r: r[0])
    elif args[0] == "fastq":
        assert "-n" in args
        assert [r[0] for r in records] == sorted(r[0] for r in records)
        groups = defaultdict(dict)
        for record in records:
            flag = int(record[1])
            category = 1 if flag & 64 and not flag & 128 else 2 if flag & 128 and not flag & 64 else 0
            groups[record[0]][category] = record
        outputs = {value(flag): [] for flag in ("-1", "-2", "-0", "-s")}
        for group in groups.values():
            for category, record in group.items():
                target = "-s" if category and not {1, 2}.issubset(group) else "-" + str(category)
                outputs[value(target)].append("@" + record[0] + "\n" + record[9] + "\n+\n" + record[10] + "\n")
        for path, chunks in outputs.items():
            if path != os.devnull:
                Path(path).write_text("".join(chunks))
        raise SystemExit(0)
    Path(value("-o")).write_text("\n".join(headers + ["\t".join(r) for r in records]) + "\n")
"""
    )
    for tool, env in (
        ("bowtie2-build", "BOWTIE2_BUILD_EXE"),
        ("bowtie2", "BOWTIE2_EXE"),
        ("samtools", "SAMTOOLS_EXE"),
    ):
        path = tmp_path / tool
        path.write_text(script)
        if os.name == "nt":
            launcher = path.with_name(path.name + ".bat")
            launcher.write_text(
                f'@chcp 65001 >nul\n@"{sys.executable}" "{path}" %*\n', encoding="utf-8"
            )
            path = launcher
        else:
            path.chmod(0o755)
        monkeypatch.setenv(env, str(path))
    fixture = tmp_path / "fixture.sam"
    calls = tmp_path / "calls.log"
    monkeypatch.setenv("HOST_TEST_SAM", str(fixture))
    monkeypatch.setenv("HOST_TEST_CALLS", str(calls))
    return fixture, calls


def _inputs(tmp_path, paired):
    reference, r1, r2 = (tmp_path / name for name in ("host.fa", "r1.fq", "r2.fq"))
    reference.write_text(">artificial_host\nACGTACGT\n")
    for reads in (r1, r2):
        reads.write_text("@artificial\nACGT\n+\nIIII\n")
    return {"host_reference": reference, "reads_1": r1, **({"reads_2": r2} if paired else {})}


@pytest.mark.parametrize("paired", [False, True])
def test_host_filter_declares_every_input_output_and_correct_flags(tmp_path, monkeypatch, paired):
    monkeypatch.setenv("PATH", "")
    inputs = {"host_reference": "host.fa", "reads_1": "r1.fq"}
    if paired:
        inputs["reads_2"] = "r2.fq"
    workflow = build_workflow("host_removal", inputs=inputs, output_dir=tmp_path / "run")
    index, mapping, selection, grouping, export = workflow.steps
    assert len(index.outputs) == 6 and set(index.outputs).issubset(mapping.inputs)
    assert len(mapping.inputs) == (8 if paired else 7)
    assert "--sensitive-local" in mapping.argv
    assert selection.argv[selection.argv.index("-f") + 1] == ("12" if paired else "4")
    assert selection.argv[selection.argv.index("-F") + 1] == "2304"
    assert "-n" in grouping.argv and grouping.outputs == export.inputs
    assert len(export.outputs) == (4 if paired else 1)
    assert not workflow.run(dry_run=True).verified
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("paired", [False, True])
@pytest.mark.parametrize("only_host", [False, True])
def test_simulated_host_filter_execution_and_resume(tmp_path, toolchain, paired, only_host):
    fixture, calls = toolchain
    fixture.write_text(_sam(paired, only_host))
    inputs = _inputs(tmp_path, paired)
    workflow = build_workflow("host_removal", inputs=inputs, output_dir=tmp_path / "run")
    assert workflow.run().verified
    selected = (workflow.work_dir / "unmapped.bam").read_text()  # simulated BAM is SAM text
    assert (
        "mixed\t" not in selected
        and "secondary\t" not in selected
        and "supplementary\t" not in selected
    )
    outputs = workflow.steps[-1].outputs
    if only_host:
        assert all(path.stat().st_size == 0 for path in outputs)
    else:
        assert outputs[0].read_text() == "@keep\nACGT\n+\nIIII\n"
        if paired:
            assert outputs[1].read_bytes() == outputs[0].read_bytes()
            assert outputs[2].stat().st_size == 0
            assert outputs[3].read_text().startswith("@orphan\n")
    assert all(command.manifest_verified for command in workflow.run().commands.values())
    assert len(calls.read_text().splitlines()) == 5
    outputs[0].unlink()
    rerun = workflow.run()
    assert rerun.commands["fastq"].executed and rerun.commands["map"].skipped
    changed = inputs["reads_2"] if paired else inputs["reads_1"]
    changed.write_text("@changed\nTGCA\n+\nIIII\n")
    assert workflow.run().commands["map"].executed
    inputs["host_reference"].write_text(">artificial_host\nTGCAACGT\n")
    rerun = workflow.run()
    assert rerun.commands["index"].executed and rerun.commands["map"].executed


@pytest.mark.parametrize(
    "options",
    [
        {"map": {"--no-mixed": True}},
        {"map": {"--no-unal": True}},
        {"select_unmapped": {"paired": False}},
        {"index": {"--large-index": False}},
    ],
)
def test_host_recipe_cannot_override_filtering_contracts(tmp_path, options):
    with pytest.raises(ValueError, match="only support"):
        build_workflow(
            "host_removal",
            inputs={"host_reference": "h.fa", "reads_1": "r1"},
            output_dir=tmp_path,
            options=options,
        )


@pytest.mark.parametrize(
    "options", [{"mode": "typo"}, {"sensitivity": "typo"}, {"threads": 0}, {"threads": True}]
)
def test_host_alignment_rejects_invalid_settings(options):
    with pytest.raises(ValueError):
        Bowtie2Runner(dry_run=True).build_host_filter_command(
            "index", "reads", "out.sam", **options
        )


def test_host_alignment_allows_explicit_end_to_end_preset():
    argv = Bowtie2Runner(dry_run=True).build_host_filter_command(
        "index", "reads", "out.sam", mode="end-to-end", sensitivity="very-sensitive"
    )
    assert "--very-sensitive" in argv and "--sensitive-local" not in argv


def test_fastq_builder_requires_complete_distinct_paired_outputs():
    runner = SamtoolsRunner(dry_run=True)
    with pytest.raises(ValueError, match="requires"):
        runner.build_fastq_command("in.bam", "r1.fq", output_2="r2.fq")
    with pytest.raises(ValueError, match="distinct"):
        runner.build_fastq_command(
            "in.bam", "r1.fq", output_2="r1.fq", other="other.fq", singletons="single.fq"
        )


@pytest.mark.skipif(shutil.which("samtools") is None, reason="real samtools is not installed")
@pytest.mark.parametrize("paired", [False, True])
def test_real_samtools_selects_and_exports_artificial_records(tmp_path, paired):
    sam, selected, grouped = (
        tmp_path / name for name in ("input.sam", "selected.bam", "grouped.bam")
    )
    sam.write_text(_sam(paired))
    runner = SamtoolsRunner(executable=shutil.which("samtools"), resume=False)
    runner.run(
        runner.build_unmapped_command(sam, selected, paired=paired),
        inputs=[sam],
        outputs=[selected],
    )
    runner.run(
        runner.build_name_sort_command(selected, grouped), inputs=[selected], outputs=[grouped]
    )
    first = tmp_path / "r1.fastq"
    options = (
        {
            "output_2": tmp_path / "r2.fastq",
            "other": tmp_path / "other.fastq",
            "singletons": tmp_path / "single.fastq",
        }
        if paired
        else {}
    )
    runner.run(
        runner.build_fastq_command(grouped, first, **options),
        inputs=[grouped],
        outputs=[first, *options.values()],
    )
    assert first.read_text() == "@keep\nACGT\n+\nIIII\n"
    if paired:
        assert options["output_2"].read_bytes() == first.read_bytes()
        assert options["singletons"].read_text() == "@orphan\nACGT\n+\nIIII\n"
