"""E7-E8 fault-recovery campaign against the workflow execution contract.

Criteria come from the framework plan
(``docs/design/ThetaVerse_Framework_Complete_Plan_CN.md`` section 4.8):
interruption at 25/50/75% progress, corrupted-cache detection at 100%, stale
cache never reused, valid completed steps resumable, database change producing
new lineage, deterministic steps hashing identically, and every result
traceable to tool, parameters and fingerprints. Execution uses real Python
subprocesses, not installed biological tools, so the campaign runs anywhere.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

from thetaverse.core.exceptions import ExternalToolError, ValidationError
from thetaverse.workflows import Step, Workflow

_COPY = (
    "from pathlib import Path; import sys; "
    "Path(sys.argv[2]).write_text(Path(sys.argv[1]).read_text()+sys.argv[3])"
)


def copy_step(name, source, output, *, parents=(), suffix=""):
    return Step(
        name,
        (sys.executable, "-c", _COPY, str(source), str(output), suffix),
        (source,),
        (output,),
        parents,
    )


def failing_step(name, source, output, *, parents=()):
    """A step that dies before producing anything."""
    return Step(name, (sys.executable, "-c", "raise SystemExit(2)"), (source,), (output,), parents)


def partial_step(name, source, output, *, parents=()):
    """A step that leaves a truncated output and then fails."""
    code = (
        "from pathlib import Path; import sys; "
        "Path(sys.argv[2]).write_text('partial'); raise SystemExit(3)"
    )
    return Step(
        name, (sys.executable, "-c", code, str(source), str(output)), (source,), (output,), parents
    )


def chain(tmp_path, count):
    """A linear chain of copy steps: ``count`` stages over one seed input."""
    source = tmp_path / "input"
    source.write_text("seed")
    steps = []
    previous, upstream = None, source
    for index in range(count):
        output = tmp_path / f"stage{index}"
        steps.append(
            copy_step(f"s{index}", upstream, output, parents=(previous,) if previous else ())
        )
        previous, upstream = f"s{index}", output
    return source, steps


def _set(field, value):
    def corrupt(payload):
        payload[field] = value
        return payload

    return corrupt


def _set_nested(outer, inner, value):
    def corrupt(payload):
        payload[outer][inner] = value
        return payload

    return corrupt


# Every field the strict resume comparison reads. One parametrized case each,
# so the detection guarantee is the whole suite passing, not a sampled check.
MANIFEST_CORRUPTIONS = {
    "schema_string": _set("schema", "thetaverse.external.run/v0"),
    "operation": _set("operation", "workflow.somebody_else"),
    "tool": _set("tool", "other-tool"),
    "argv": _set("argv", ["python", "-c", "pass"]),
    "cwd": _set("cwd", str(Path.cwd().anchor or "/")),
    "inputs": _set("inputs", []),
    "outputs": _set("outputs", []),
    "env_overrides": _set("env_overrides", {"INJECTED": "1"}),
    "tool_version": _set("tool_version", "0.0.0"),
    "execution_identity_executable": _set_nested(
        "execution_identity", "executable", "/usr/bin/evil"
    ),
    "execution_identity_schema": _set_nested("execution_identity", "schema_version", "0.0-draft.0"),
    "dependencies_complete": _set("dependencies_complete", False),
    "returncode": _set("returncode", 1),
    "input_fingerprints": _set("input_fingerprints", []),
    "output_fingerprints": _set("output_fingerprints", []),
}


@pytest.mark.parametrize("interrupted_after", [1, 2, 3], ids=lambda point: f"{point * 25}%")
def test_interruption_at_each_progress_point_resumes_completed_steps(tmp_path, interrupted_after):
    """Kill the run after 25/50/75% of a four-stage chain, then resume.

    The completed prefix must resume from verified manifests; the interrupted
    stage and everything after it must run again. Nothing silently reuses a
    result the interrupted stage never finished.
    """
    _, steps = chain(tmp_path, count=4)
    upstream = steps[interrupted_after - 1].outputs[0]
    broken = [
        *steps[:interrupted_after],
        failing_step(
            f"s{interrupted_after}",
            upstream,
            tmp_path / f"stage{interrupted_after}",
            parents=(f"s{interrupted_after - 1}",),
        ),
    ]
    workflow = Workflow(broken, work_dir=tmp_path / "run")
    with pytest.raises(ExternalToolError):
        workflow.run()
    # The lock is always released, including on the failure path.
    assert not (workflow.work_dir / ".running").exists()

    repaired = Workflow(steps, work_dir=workflow.work_dir)
    result = repaired.run()
    assert result.verified
    for index in range(interrupted_after):
        assert result.commands[f"s{index}"].skipped, f"stage {index} must resume, not rerun"
    assert result.commands[f"s{interrupted_after}"].executed
    for index in range(interrupted_after + 1, 4):
        assert result.commands[f"s{index}"].executed


@pytest.mark.parametrize("corruption", sorted(MANIFEST_CORRUPTIONS))
def test_corrupted_manifest_field_is_never_trusted(tmp_path, corruption):
    """Each manifest field the resume comparison reads, corrupted one at a time.

    A single trusted corruption would silently mix results from two different
    executions, so every field must force re-execution.
    """
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([copy_step("a", source, output)], work_dir=tmp_path / "run")
    first = workflow.run()
    manifest = first.commands["a"].manifest_path
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    manifest.write_text(json.dumps(MANIFEST_CORRUPTIONS[corruption](payload)), encoding="utf-8")

    second = workflow.run()
    assert second.commands["a"].executed, f"corrupted field {corruption} was trusted"
    assert output.read_text() == "seed"


def test_unreadable_manifest_is_never_trusted(tmp_path):
    """Truncated or non-JSON manifests fail safe into re-execution."""
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([copy_step("a", source, output)], work_dir=tmp_path / "run")
    manifest = workflow.run().commands["a"].manifest_path
    for hostile in ("{not json", "", "null"):
        manifest.write_text(hostile, encoding="utf-8")
        assert workflow.run().commands["a"].executed, f"manifest {hostile!r} was trusted"
    assert output.read_text() == "seed"


def test_tampered_or_missing_output_forces_re_execution(tmp_path):
    """Cache state on disk, not just the manifest, is fingerprinted."""
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([copy_step("a", source, output)], work_dir=tmp_path / "run")
    workflow.run()

    output.write_text("tampered")
    assert workflow.run().commands["a"].executed
    assert output.read_text() == "seed"

    output.unlink()
    assert workflow.run().commands["a"].executed
    assert output.read_text() == "seed"


def test_missing_input_fails_loudly_instead_of_reusing(tmp_path):
    """A vanished input is a refusal, never a silent resume."""
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([copy_step("a", source, output)], work_dir=tmp_path / "run")
    workflow.run()
    source.unlink()
    with pytest.raises(ValidationError, match="missing inputs"):
        workflow.run()


def test_stale_lock_refuses_rather_than_recovering_silently(tmp_path):
    """A leftover lock blocks the run with an explicit message, then clears."""
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([copy_step("a", source, output)], work_dir=tmp_path / "run")
    workflow.work_dir.mkdir(parents=True)
    (workflow.work_dir / ".running").write_text("left by a killed invocation")
    with pytest.raises(ValidationError, match="already running or stale lock"):
        workflow.run()
    (workflow.work_dir / ".running").unlink()
    assert workflow.run().verified


def test_partial_output_from_a_failed_step_is_not_trusted(tmp_path):
    """A step that dies mid-write leaves no evidence behind."""
    source, output = tmp_path / "input", tmp_path / "out"
    source.write_text("seed")
    workflow = Workflow([partial_step("a", source, output)], work_dir=tmp_path / "run")
    with pytest.raises(ExternalToolError):
        workflow.run()
    assert output.read_text() == "partial"

    repaired = Workflow([copy_step("a", source, output)], work_dir=workflow.work_dir)
    result = repaired.run()
    assert result.commands["a"].executed
    assert output.read_text() == "seed"


def test_database_change_produces_new_lineage(tmp_path):
    """A version bump in a declared database input is never a silent reuse."""
    database, output = tmp_path / "database.tsv", tmp_path / "out"
    database.write_text("release-1")
    code = "from pathlib import Path; import sys; Path(sys.argv[2]).write_text(Path(sys.argv[1]).read_text())"
    step = Step(
        "annotate",
        (sys.executable, "-c", code, str(database), str(output)),
        (database,),
        (output,),
    )
    workflow = Workflow([step], work_dir=tmp_path / "run")
    first = workflow.run()
    assert first.verified and output.read_text() == "release-1"

    database.write_text("release-2")
    second = workflow.run()
    assert second.commands["annotate"].executed
    assert output.read_text() == "release-2"

    from thetaverse.datasets import toy_taxonomy

    study = toy_taxonomy()
    first.attach_provenance(study)
    second.attach_provenance(study)
    assert study.provenance.operations().count("workflow.annotate") == 2


def test_deterministic_step_manifests_hash_identically(tmp_path):
    """Same command, inputs and fingerprints across fresh runs."""
    source = tmp_path / "input"
    source.write_text("seed")
    stable_fields = (
        "schema",
        "operation",
        "tool",
        "argv",
        "inputs",
        "outputs",
        "env_overrides",
        "tool_version",
        "execution_identity",
        "input_fingerprints",
        "output_fingerprints",
    )
    manifests = []
    for index in range(2):
        output = tmp_path / "out"
        work_dir = tmp_path / f"run{index}"
        result = Workflow([copy_step("a", source, output)], work_dir=work_dir).run()
        payload = json.loads(result.commands["a"].manifest_path.read_text(encoding="utf-8"))
        manifests.append({field: payload[field] for field in stable_fields})
    assert manifests[0] == manifests[1]


def test_every_result_traces_to_tool_parameters_and_fingerprints(tmp_path):
    """The result file and per-step manifests are the audit trail."""
    _, steps = chain(tmp_path, count=3)
    workflow = Workflow(steps, work_dir=tmp_path / "run")
    result = workflow.run()
    summary = json.loads((workflow.work_dir / "result.json").read_text(encoding="utf-8"))
    assert summary["verified"] is True
    for name, command in result.commands.items():
        manifest_path = Path(command.manifest_path)
        assert manifest_path.is_file()
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        assert payload["operation"] == f"workflow.{name}"
        assert payload["tool"] and payload["argv"] and payload["returncode"] == 0
        assert payload["input_fingerprints"] and payload["output_fingerprints"]
        assert summary["steps"][name]["manifest"] == str(manifest_path)
