"""Execution evidence uses real Python subprocesses, not installed biological tools."""

from __future__ import annotations

import hashlib
import io
import json
import sys

import pytest

from thetaverse.core.exceptions import ExternalToolError, ValidationError
from thetaverse.external import MegahitRunner, MmseqsRunner, ToolRunner, fetch_reference
from thetaverse.workflow import get_reference_profile, reference_readiness
from thetaverse.workflows import RECIPES, Step, Workflow, build_workflow


def copy_step(name, source, output, *, parents=(), suffix=""):
    code = "from pathlib import Path; import sys; Path(sys.argv[2]).write_text(Path(sys.argv[1]).read_text()+sys.argv[3])"
    return Step(
        name,
        (sys.executable, "-c", code, str(source), str(output), suffix),
        (source,),
        (output,),
        parents,
    )


def test_reference_b_declares_unimplemented_p1a_stages_without_changing_dag():
    profile = get_reference_profile("B")
    stage_names = [stage["name"] for stage in profile["stages"]]
    assert stage_names == [
        "qc",
        "host_removal",
        "assembly",
        "coverage",
        "binning",
        "refinement",
        "quality",
        "taxonomy",
        "genes",
        "annotation",
        "relations",
        "bundle",
    ]
    assert profile["not_implemented_stages"] == [
        "dereplication/dRep",
        "abundance/CoverM",
        "multi-sample coassembly",
    ]
    tools = {tool for stage in profile["stages"] for tool in stage["tools"]}
    assert not {"dRep", "CoverM"} & tools
    assert not {"dereplication", "abundance"} & set(stage_names)

    unresolved = "\n".join(profile["unresolved"])
    readiness = reference_readiness("B", {})
    remaining_gates = "\n".join(readiness["remaining_gates"])
    for declaration in profile["not_implemented_stages"]:
        assert declaration in unresolved
        assert declaration in remaining_gates
    assert not readiness["ready_for_scientific_execution"]


def test_resume_checks_inputs_outputs_commands_and_provenance(tmp_path):
    source, a, b = (tmp_path / n for n in ("input", "a", "b"))
    source.write_text("one")
    workflow = Workflow(
        [copy_step("a", source, a), copy_step("b", a, b, parents=("a",))], work_dir=tmp_path / "run"
    )
    first = workflow.run(max_workers=2)
    assert first.verified and b.read_text() == "one"
    resumed = workflow.run()
    assert all(r.skipped and r.manifest_verified for r in resumed.commands.values())
    source.write_text("two")
    assert all(r.executed for r in workflow.run().commands.values())
    assert b.read_text() == "two"
    b.write_text("tampered")
    repaired = workflow.run()
    assert repaired.commands["a"].skipped and repaired.commands["b"].executed
    changed = Workflow(
        [copy_step("a", source, a, suffix="!"), copy_step("b", a, b, parents=("a",))],
        work_dir=workflow.work_dir,
    )
    assert changed.run().verified and b.read_text() == "two!"
    from thetaverse.datasets import toy_taxonomy

    data = toy_taxonomy()
    first.attach_provenance(data)
    assert "workflow.b" in data.provenance.operations()
    assert json.loads((workflow.work_dir / "result.json").read_text())["verified"]


def test_dry_run_is_side_effect_free_and_not_execution_evidence(tmp_path):
    workflow = Workflow(
        [copy_step("copy", tmp_path / "absent", tmp_path / "out")], work_dir=tmp_path / "run"
    )
    result = workflow.run(dry_run=True)
    assert not result.verified
    assert result.commands["copy"].dry_run
    assert not list(tmp_path.iterdir())
    json.dumps(workflow.plan())


def test_failure_stops_descendants_and_preserves_completed_resume(tmp_path):
    source, a, b, c = (tmp_path / n for n in ("input", "a", "b", "c"))
    source.write_text("data")
    first = copy_step("a", source, a)
    failed = Step("b", (sys.executable, "-c", "raise SystemExit(2)"), (a,), (b,), ("a",))
    workflow = Workflow(
        [first, failed, copy_step("c", b, c, parents=("b",))], work_dir=tmp_path / "run"
    )
    with pytest.raises(ExternalToolError):
        workflow.run()
    assert a.exists() and not c.exists()
    assert not (workflow.work_dir / ".running").exists()
    repaired = Workflow([first, copy_step("b", a, b, parents=("a",))], work_dir=workflow.work_dir)
    assert repaired.run().commands["a"].skipped


def test_independent_steps_actually_run_concurrently(tmp_path):
    # Each process waits for the other to start. Serial execution would time out.
    code = """import sys,time
from pathlib import Path
mine, other, output = map(Path, sys.argv[1:])
mine.write_text('ready')
deadline = time.monotonic() + 8
while not other.exists():
    if time.monotonic() > deadline: raise RuntimeError('not concurrent')
    time.sleep(.01)
output.write_text('done')
"""
    steps = [
        Step(
            str(i),
            (
                sys.executable,
                "-c",
                code,
                str(tmp_path / f"{i}.ready"),
                str(tmp_path / f"{1 - i}.ready"),
                str(tmp_path / f"{i}.out"),
            ),
            outputs=(tmp_path / f"{i}.out",),
        )
        for i in range(2)
    ]
    assert Workflow(steps, work_dir=tmp_path / "run").run(max_workers=2, timeout=10).verified


def test_no_output_is_not_success_and_lock_excludes_concurrent_runs(tmp_path):
    step = Step("missing", (sys.executable, "-c", "pass"), outputs=(tmp_path / "output",))
    flow = Workflow([step], work_dir=tmp_path / "run")
    with pytest.raises(ValidationError, match="no declared outputs"):
        flow.run()
    (flow.work_dir / ".running").write_text("another invocation")
    with pytest.raises(ValidationError, match="already running"):
        flow.run()
    assert (flow.work_dir / ".running").read_text() == "another invocation"


@pytest.mark.parametrize(
    "failure",
    [
        "duplicate",
        "cycle",
        "unknown",
        "overlap",
        "implicit_dependency",
        "self_input",
        "state_in_output",
    ],
)
def test_invalid_graphs_fail_before_execution(tmp_path, failure):
    a, b = tmp_path / "a", tmp_path / "b"
    first = Step("a", ("echo", "a"), outputs=(a,))
    second = Step("b", ("echo", "b"), outputs=(b,))
    work = tmp_path / "run"
    if failure == "duplicate":
        second = first
    elif failure == "cycle":
        first = Step("a", ("echo",), outputs=(a,), depends_on=("b",))
        second = Step("b", ("echo",), outputs=(b,), depends_on=("a",))
    elif failure == "unknown":
        first = Step("a", ("echo",), outputs=(a,), depends_on=("absent",))
    elif failure == "overlap":
        second = Step("b", ("echo",), outputs=(a / "child",))
    elif failure == "implicit_dependency":
        second = Step("b", ("echo",), inputs=(a,), outputs=(b,))
    elif failure == "self_input":
        first = Step("a", ("echo",), inputs=(a,), outputs=(a,))
    else:
        work = a / "state"
    with pytest.raises(ValueError):
        Workflow([first, second], work_dir=work)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("name", sorted(RECIPES))
def test_every_recipe_can_be_planned_without_tools_or_databases(tmp_path, monkeypatch, name):
    monkeypatch.setenv("PATH", "")
    inputs = {
        key: "SRR000001" if key == "accession" else tmp_path / "inputs" / key
        for key in RECIPES[name]
    }
    flow = build_workflow(name, inputs=inputs, output_dir=tmp_path / "output", threads=2)
    assert flow.steps and not flow.run(dry_run=True).verified
    assert not list(tmp_path.iterdir())
    assert all(s.tool for s in flow.steps)
    json.dumps(flow.plan())


def test_recipe_read_mapping_declares_complete_index_and_options(tmp_path):
    flow = build_workflow(
        "read_mapping",
        inputs={"contigs": tmp_path / "c.fa", "reads_1": tmp_path / "r.fq"},
        output_dir=tmp_path / "out",
    )
    index, mapping, sorting, indexing = flow.steps
    assert len(index.outputs) == 6 and "--large-index" in index.argv
    assert set(index.outputs).issubset(mapping.inputs)
    assert indexing.inputs == sorting.outputs
    with pytest.raises(ValueError, match="unknown recipe step"):
        build_workflow(
            "phylogeny",
            inputs={"alignment": "x"},
            output_dir=tmp_path / "out",
            options={"typo": {}},
        )


def test_relative_paths_follow_child_cwd_and_failed_rerun_invalidates_manifest(tmp_path):
    work = tmp_path / "work"
    work.mkdir()
    (work / "in").write_text("a")
    runner = ToolRunner(executable=sys.executable, manifest_dir=tmp_path / "manifests", resume=True)
    runner.version_args = ()
    command = (
        sys.executable,
        "-c",
        "from pathlib import Path; Path('out').write_text(Path('in').read_text())",
    )
    result = runner.run(command, cwd=work, inputs=["in"], outputs=["out"])
    assert result.outputs == [work / "out"]
    assert runner.run(command, cwd=work, inputs=["in"], outputs=["out"]).manifest_verified
    runner.resume = False
    with pytest.raises(ExternalToolError):
        runner.run(
            (sys.executable, "-c", "raise SystemExit(3)"), cwd=work, inputs=["in"], outputs=["out"]
        )
    assert not result.manifest_path.exists()
    assert runner.provenance[-1].parameters["returncode"] == 3


def test_megahit_receives_an_absent_output_directory(tmp_path, monkeypatch):
    exe = tmp_path / "megahit"
    exe.write_text(
        f"#!{sys.executable}\nimport sys\nfrom pathlib import Path\nif '--version' in sys.argv: print('test 1'); raise SystemExit\nout=Path(sys.argv[sys.argv.index('--out-dir')+1])\nassert not out.exists()\nout.mkdir()\n(out/'final.contigs.fa').write_text('>toy\\nACGT\\n')\n"
    )
    exe.chmod(0o755)
    reads = tmp_path / "reads"
    reads.write_text("fixture")
    # Launch the Python fixture explicitly; a POSIX shebang is not a Windows
    # executable. Keep the real builder/assemble path and child assertion.
    runner = MegahitRunner(executable=sys.executable)
    original_build = runner.build_command
    monkeypatch.setattr(
        runner,
        "build_command",
        lambda *args, **kwargs: [
            sys.executable,
            str(exe),
            *original_build(*args, **kwargs)[1:],
        ],
    )
    result = runner.assemble(reads, tmp_path / "nested" / "out")
    assert result.real_success


def test_mmseqs_reference_search_is_separate_from_clustering(tmp_path):
    runner = MmseqsRunner(dry_run=True)
    query = tmp_path / "query; still a path.faa"
    result = runner.search(query, "reference.faa", "hits.tsv", "scratch")
    assert result.argv[1] == "easy-search" and result.argv[2] == str(query)
    assert result.dry_run and not result.real_success


def test_reference_download_is_atomic_and_checks_digest(tmp_path, monkeypatch):
    from thetaverse.external import _download

    url = "https://example.invalid/reference"

    class Response(io.BytesIO):
        def geturl(self):
            return url

    monkeypatch.setattr(
        _download.urllib.request, "urlopen", lambda *a, **kw: Response(b"reference bytes")
    )
    dest = tmp_path / "db.fa"
    checksum = hashlib.sha256(b"reference bytes").hexdigest()
    assert fetch_reference(url, dest, sha256=checksum) == dest
    monkeypatch.setattr(
        _download.urllib.request, "urlopen", lambda *a, **kw: pytest.fail("cached download")
    )
    assert fetch_reference(url, dest, sha256=checksum) == dest
    monkeypatch.setattr(_download.urllib.request, "urlopen", lambda *a, **kw: Response(b"wrong"))
    with pytest.raises(ValueError, match="mismatch"):
        fetch_reference(url, dest, sha256="0" * 64, overwrite=True)
    assert dest.read_bytes() == b"reference bytes" and list(tmp_path.iterdir()) == [dest]
    with pytest.raises(ValueError, match="HTTPS"):
        fetch_reference("http://remote.invalid/file", dest, sha256=checksum)


def test_verification_requires_fresh_outputs_and_successful_execution(tmp_path, monkeypatch):
    from thetaverse.external import RUNNERS, SmokeSpec, verify_runner

    class PythonRunner(ToolRunner):
        exe_name = sys.executable

    monkeypatch.setitem(RUNNERS, "python_fixture", PythonRunner)
    assert not verify_runner("python_fixture").verified
    output = tmp_path / "evidence"
    code = "from pathlib import Path; import sys; Path(sys.argv[1]).write_text('produced')"
    spec = SmokeSpec(argv=("-c", code, str(output)), outputs=(output,))
    assert verify_runner("python_fixture", smoke=spec).verified
    stale = verify_runner("python_fixture", smoke=spec)
    assert not stale.verified and "already exists" in stale.reason
    with pytest.raises(ValueError, match="zero exit"):
        SmokeSpec(argv=("--version",), stdout_contains=("Python",), expected_returncode=1)


def test_timed_out_command_records_failure_and_log(tmp_path):
    runner = ToolRunner(log_dir=tmp_path)
    runner.version_args = ()
    with pytest.raises(ExternalToolError, match="Timed out"):
        runner.run((sys.executable, "-c", "import time; time.sleep(10)"), timeout=0.05)
    assert runner.provenance[-1].parameters["returncode"] == -1
    assert "Timed out" in next(tmp_path.glob("*.stderr")).read_text()
