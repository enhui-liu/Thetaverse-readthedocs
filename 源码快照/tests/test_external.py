"""Tests for :mod:`thetaverse.external` — the ToolRunner execution layer and adapters.

None of these tests require a bioinformatics executable to be installed. Where a
real child process is needed, ``sys.executable -c ...`` is used, which is
present by definition.
"""

from __future__ import annotations

import ast
import json
import os
import shutil
import subprocess
import sys
import tokenize
from pathlib import Path
from typing import Any

import pytest

from thetaverse.core.config import settings
from thetaverse.core.exceptions import ExecutableNotFoundError, ExternalToolError
from thetaverse.external import (
    EXTERNAL_RUN_MANIFEST_SCHEMA,
    RUNNERS,
    BridgeResult,
    CommandResult,
    ToolRunner,
    which,
)
from thetaverse.external import _runner as runner_module
from thetaverse.external import _tools as tools_module

# A name that cannot plausibly exist on PATH.
MISSING = "thetaverse-definitely-no-such-executable-zzz"

# Shell metacharacters that would be catastrophic if a shell ever saw them.
# Chosen to survive a Path() round-trip (no slashes, no trailing separator).
EVIL = "evil name; rm -rf . $(whoami) `id` | cat & > out"


def _py(*code: str) -> list[str]:
    """Build an argv running ``code`` under the current interpreter."""
    return [sys.executable, "-c", *code]


class _Silent(ToolRunner):
    """A runner that never shells out for a version string."""

    exe_name = "silent-tool"
    version_args = ()


# ---------------------------------------------------------------------------
# build_args
# ---------------------------------------------------------------------------


def test_build_args_positional_and_flags() -> None:
    """Positional values come first, then flag/value pairs in insertion order."""
    assert ToolRunner.build_args("in.fa", flags={"--db": "/db", "--threads": 4}) == [
        "in.fa",
        "--db",
        "/db",
        "--threads",
        "4",
    ]


def test_build_args_drops_none_and_false_flags() -> None:
    """A flag whose value is None or False contributes nothing at all."""
    assert ToolRunner.build_args(flags={"--a": None, "--b": False, "--c": "keep"}) == [
        "--c",
        "keep",
    ]


def test_build_args_true_becomes_bare_switch() -> None:
    """A True flag value emits the flag alone, with no accompanying value."""
    assert ToolRunner.build_args(flags={"--force": True, "--skip": None}) == ["--force"]


@pytest.mark.parametrize("container", [list, tuple])
def test_build_args_sequence_repeats_the_flag(container: type) -> None:
    """A list/tuple value repeats the flag once per element, preserving order."""
    assert ToolRunner.build_args(flags={"-i": container(["a.fa", "b.fa"])}) == [
        "-i",
        "a.fa",
        "-i",
        "b.fa",
    ]


def test_build_args_single_element_set_repeats_the_flag() -> None:
    """A set value is also expanded per element (order-independent for one item)."""
    assert ToolRunner.build_args(flags={"-i": {"only.fa"}}) == ["-i", "only.fa"]


def test_build_args_empty_sequence_contributes_nothing() -> None:
    """An empty sequence value emits neither the flag nor a value."""
    assert ToolRunner.build_args(flags={"-i": [], "--keep": 1}) == ["--keep", "1"]


def test_build_args_sequence_skips_none_elements() -> None:
    """None elements inside a sequence value are dropped, not stringified."""
    assert ToolRunner.build_args(flags={"-i": ["a", None, "b"]}) == [
        "-i",
        "a",
        "-i",
        "b",
    ]


def test_build_args_everything_is_stringified() -> None:
    """Paths, ints and floats are converted with str(), never quoted."""
    args = ToolRunner.build_args(
        Path("/data/in.fa"),
        flags={"--evalue": 1e-05, "--n": 12, "--out": Path("/tmp/out dir")},
    )
    assert args == [
        str(Path("/data/in.fa")),
        "--evalue",
        "1e-05",
        "--n",
        "12",
        "--out",
        str(Path("/tmp/out dir")),
    ]
    assert all(isinstance(a, str) for a in args)


@pytest.mark.parametrize("falsy", [0, 0.0, ""])
def test_build_args_keeps_falsy_non_boolean_values(falsy: Any) -> None:
    """Dropping is an identity check on None/False, so 0 and '' survive as values."""
    assert ToolRunner.build_args(flags={"--x": falsy}) == ["--x", str(falsy)]


def test_build_args_drops_none_positionals_but_keeps_false() -> None:
    """Only None is filtered from positionals; False stringifies to 'False'."""
    assert ToolRunner.build_args("a", None, False, "b") == ["a", "False", "b"]


def test_build_args_switches_are_appended_last() -> None:
    """switches= are emitted verbatim after positionals and flags."""
    assert ToolRunner.build_args(
        "in.fa", flags={"--db": "/db"}, switches=["--verbose", "--force"]
    ) == ["in.fa", "--db", "/db", "--verbose", "--force"]


def test_build_args_switches_are_stringified() -> None:
    """Non-string switches are coerced rather than rejected."""
    assert ToolRunner.build_args(switches=[Path("/a/b"), 7]) == [str(Path("/a/b")), "7"]


def test_build_args_no_arguments_yields_empty_list() -> None:
    """With nothing supplied the result is an empty list, not None."""
    assert ToolRunner.build_args() == []


def test_build_args_does_not_quote_metacharacters() -> None:
    """Values are passed through raw — there is no shell, so nothing is escaped."""
    args = ToolRunner.build_args(EVIL, flags={"--out": EVIL}, switches=[EVIL])
    assert args == [EVIL, "--out", EVIL, EVIL]


# ---------------------------------------------------------------------------
# which()
# ---------------------------------------------------------------------------


def test_which_returns_none_for_nonsense_name() -> None:
    """An executable that is not on PATH resolves to None, not an exception."""
    assert which(MISSING) is None


def test_which_finds_a_real_executable() -> None:
    """A name that is genuinely on PATH resolves to an executable file."""
    found = which("echo")
    assert found is not None
    assert os.access(found, os.X_OK)


def test_which_env_var_override_absolute_path_wins(monkeypatch: pytest.MonkeyPatch) -> None:
    """An env var holding an absolute executable path overrides the name lookup."""
    echo = shutil.which("echo")
    assert echo is not None, "echo must exist for this test"
    monkeypatch.setenv("THETAVERSE_TEST_EXE", echo)
    resolved = which(MISSING, env_var="THETAVERSE_TEST_EXE")
    assert resolved == str(Path(echo).resolve())


def test_which_env_var_override_bare_name_is_searched_on_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An env var holding a bare command name is resolved through PATH."""
    monkeypatch.setenv("THETAVERSE_TEST_EXE", "echo")
    assert which(MISSING, env_var="THETAVERSE_TEST_EXE") == shutil.which("echo")


def test_which_falls_back_when_env_var_points_at_nothing(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A dangling env-var override does not shadow a working name on PATH."""
    monkeypatch.setenv("THETAVERSE_TEST_EXE", str(tmp_path / "not-here"))
    assert which("echo", env_var="THETAVERSE_TEST_EXE") == shutil.which("echo")


def test_which_ignores_env_var_pointing_at_a_non_executable(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A readable but non-executable override file is rejected, not returned."""
    plain = tmp_path / "data.txt"
    plain.write_text("not a program", encoding="utf-8")
    monkeypatch.setenv("THETAVERSE_TEST_EXE", str(plain))
    assert which(MISSING, env_var="THETAVERSE_TEST_EXE") is None


def test_which_uses_extra_candidates(monkeypatch: pytest.MonkeyPatch) -> None:
    """extra_candidates are tried, in order, after the primary name fails."""
    assert which(MISSING, extra_candidates=(MISSING + "2", "echo")) == shutil.which("echo")


def test_which_empty_env_var_is_ignored(monkeypatch: pytest.MonkeyPatch) -> None:
    """An env var set to the empty string is treated as unset."""
    monkeypatch.setenv("THETAVERSE_TEST_EXE", "")
    assert which("echo", env_var="THETAVERSE_TEST_EXE") == shutil.which("echo")


# ---------------------------------------------------------------------------
# find_executable / is_available
# ---------------------------------------------------------------------------


class _Missing(ToolRunner):
    """A runner whose executable can never be found."""

    exe_name = MISSING
    exe_aliases = (MISSING + "-alias",)
    exe_env_var = "THETAVERSE_MISSING_EXE"
    version_args = ()


def test_find_executable_raises_with_env_var_in_message(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A missing tool raises ExecutableNotFoundError naming its env var."""
    monkeypatch.delenv("THETAVERSE_MISSING_EXE", raising=False)
    with pytest.raises(ExecutableNotFoundError, match=r"THETAVERSE_MISSING_EXE"):
        _Missing().find_executable()


def test_find_executable_error_lists_candidates(monkeypatch: pytest.MonkeyPatch) -> None:
    """The error names every candidate that was tried, and the tool itself."""
    monkeypatch.delenv("THETAVERSE_MISSING_EXE", raising=False)
    with pytest.raises(ExecutableNotFoundError) as excinfo:
        _Missing().find_executable()
    message = str(excinfo.value)
    assert MISSING in message
    assert MISSING + "-alias" in message
    assert excinfo.value.env_var == "THETAVERSE_MISSING_EXE"
    assert excinfo.value.candidates == [MISSING, MISSING + "-alias"]


def test_find_executable_not_required_returns_none(monkeypatch: pytest.MonkeyPatch) -> None:
    """required=False turns absence into None instead of an exception."""
    monkeypatch.delenv("THETAVERSE_MISSING_EXE", raising=False)
    assert _Missing().find_executable(required=False) is None


def test_is_available_is_false_for_missing_tool(monkeypatch: pytest.MonkeyPatch) -> None:
    """is_available() reports False rather than raising for an absent tool."""
    monkeypatch.delenv("THETAVERSE_MISSING_EXE", raising=False)
    assert _Missing().is_available() is False


def test_is_available_is_true_for_explicit_executable() -> None:
    """An explicitly supplied executable short-circuits discovery entirely."""
    runner = _Missing(executable=sys.executable)
    assert runner.is_available() is True
    assert runner.find_executable() == sys.executable


def test_require_executable_returns_the_path_when_present() -> None:
    """require_executable() returns a plain str for a locatable tool."""
    runner = _Missing(executable=sys.executable)
    found = runner.require_executable()
    assert found == sys.executable
    assert isinstance(found, str)


def test_require_executable_raises_when_absent(monkeypatch: pytest.MonkeyPatch) -> None:
    """require_executable() is the non-optional counterpart and raises when missing."""
    monkeypatch.delenv("THETAVERSE_MISSING_EXE", raising=False)
    with pytest.raises(ExecutableNotFoundError, match=r"THETAVERSE_MISSING_EXE"):
        _Missing().require_executable()


def test_find_executable_honours_env_var(monkeypatch: pytest.MonkeyPatch) -> None:
    """The runner's exe_env_var is consulted during discovery."""
    monkeypatch.setenv("THETAVERSE_MISSING_EXE", sys.executable)
    assert _Missing().find_executable() == str(Path(sys.executable).resolve())


# ---------------------------------------------------------------------------
# CommandResult
# ---------------------------------------------------------------------------


def test_command_result_command_is_shell_quoted_for_display() -> None:
    """.command renders argv as a copy-pasteable string, quoting metacharacters."""
    result = CommandResult(argv=["mytool", "a b", "x;y", "plain"])
    assert result.command == "mytool 'a b' 'x;y' plain"


def test_command_result_command_round_trips_through_shlex() -> None:
    """The display string parses back to exactly the original argv."""
    import shlex

    argv = ["tool", EVIL, "--out", "with space"]
    assert shlex.split(CommandResult(argv=argv).command) == argv


@pytest.mark.parametrize(
    ("returncode", "expected"),
    [(0, True), (1, False), (3, False), (-9, False), (127, False)],
)
def test_command_result_ok_tracks_returncode(returncode: int, expected: bool) -> None:
    """.ok is true exactly when the exit status is zero."""
    assert CommandResult(argv=["x"], returncode=returncode).ok is expected


def test_command_result_defaults() -> None:
    """A bare CommandResult is a successful, non-skipped, non-dry run."""
    result = CommandResult(argv=["x"])
    assert (result.returncode, result.stdout, result.stderr) == (0, "", "")
    assert result.skipped is False and result.dry_run is False
    assert result.outputs == [] and result.duration_s == 0.0
    assert result.manifest_path is None and result.manifest_verified is False
    assert result.executed is True and result.real_success is True


def test_command_result_evidence_properties_exclude_plans_and_include_resume() -> None:
    """Planning results are not evidence, while a successful resume is."""
    planned = CommandResult(argv=["x"], dry_run=True)
    assert planned.ok is True
    assert planned.executed is False
    assert planned.real_success is False

    resumed = CommandResult(argv=["x"], skipped=True, manifest_verified=True)
    assert resumed.executed is False
    assert resumed.real_success is True

    unverified_resume = CommandResult(argv=["x"], skipped=True)
    assert unverified_resume.real_success is False


def test_bridge_result_evidence_properties_exclude_plans() -> None:
    """Python bridge planning records never count as completed evidence."""
    planned = BridgeResult(package="example", operation="inspect", dry_run=True)
    assert planned.ok is True
    assert planned.executed is False
    assert planned.real_success is False

    completed = BridgeResult(package="example", operation="inspect")
    assert completed.executed is True
    assert completed.real_success is True


@pytest.mark.parametrize(
    ("kwargs", "fragment"),
    [
        ({"dry_run": True}, "dry-run"),
        ({"skipped": True}, "skipped"),
        ({"returncode": 2}, "rc=2"),
    ],
)
def test_command_result_repr_states(kwargs: dict, fragment: str) -> None:
    """repr() distinguishes dry-run, skipped and executed results."""
    assert fragment in repr(CommandResult(argv=["mytool"], **kwargs))


# ---------------------------------------------------------------------------
# run(): dry run
# ---------------------------------------------------------------------------


def test_run_dry_run_does_not_execute_or_create_outputs(tmp_path: Path) -> None:
    """A dry run logs the command, records provenance, and touches no filesystem."""
    target = tmp_path / "nested" / "out.txt"
    runner = _Silent(executable=sys.executable, dry_run=True, resume=False)

    result = runner.run(_py(f"open({str(target)!r}, 'w').write('x')"), outputs=[target])

    assert result.dry_run is True
    assert result.returncode == 0
    assert result.ok is True
    assert result.skipped is False
    assert not target.exists(), "dry run must not create the declared output"
    assert not target.parent.exists(), "dry run must not create output parent dirs"
    assert len(runner.provenance) == 1


def test_run_dry_run_provenance_record_contents(tmp_path: Path) -> None:
    """The dry-run provenance record is labelled and carries argv and paths."""
    target = tmp_path / "out.txt"
    source = tmp_path / "in.fa"
    runner = _Silent(executable=sys.executable, dry_run=True, resume=False)

    argv = _py("pass")
    runner.run(argv, inputs=[source], outputs=[target])

    record = runner.provenance[0]
    assert record.operation == "external.silent-tool"
    assert record.notes == "dry-run"
    assert record.tool_version is None
    assert record.outputs == [str(target)]
    assert record.inputs == [str(source)]
    assert record.parameters["argv"] == argv
    assert record.parameters["returncode"] == 0


def test_run_dry_run_custom_operation_label(tmp_path: Path) -> None:
    """operation= overrides the default 'external.<tool>' provenance label."""
    runner = _Silent(executable=sys.executable, dry_run=True)
    runner.run(_py("pass"), operation="annotate.bakta")
    assert runner.provenance[0].operation == "annotate.bakta"


def test_run_rejects_empty_argv() -> None:
    """An empty argv is a programming error and is rejected up front."""
    with pytest.raises(ValueError, match="argv must not be empty"):
        _Silent(executable=sys.executable, dry_run=True).run([])


# ---------------------------------------------------------------------------
# run(): real execution
# ---------------------------------------------------------------------------


def test_run_executes_and_captures_stdout() -> None:
    """A successful command returns rc=0 with its stdout captured verbatim."""
    runner = _Silent(executable=sys.executable, dry_run=False, resume=False)
    result = runner.run(_py("print('hello from child')"))

    assert result.returncode == 0
    assert result.ok is True
    assert result.dry_run is False and result.skipped is False
    assert result.stdout.strip() == "hello from child"
    assert result.stderr == ""
    assert result.duration_s >= 0.0
    assert len(runner.provenance) == 1


def test_run_captures_stderr_separately() -> None:
    """stdout and stderr are captured into distinct fields."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    result = runner.run(_py("import sys; sys.stdout.write('OUT'); sys.stderr.write('ERR')"))
    assert result.stdout == "OUT"
    assert result.stderr == "ERR"


def test_run_does_not_interpret_shell_metacharacters() -> None:
    """Arguments reach the child verbatim — proof that no shell is involved."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    result = runner.run(_py("import sys; sys.stdout.write(sys.argv[1])", EVIL))
    assert result.stdout == EVIL


def test_run_passes_cwd_to_the_child(tmp_path: Path) -> None:
    """cwd= sets the child's working directory."""
    workdir = tmp_path / "work"
    workdir.mkdir()
    runner = _Silent(executable=sys.executable, dry_run=False)
    result = runner.run(_py("import os; print(os.getcwd())"), cwd=workdir)
    assert Path(result.stdout.strip()).resolve() == workdir.resolve()


def test_run_layers_env_overrides_over_os_environ() -> None:
    """env= is layered over os.environ rather than replacing it."""
    runner = _Silent(
        executable=sys.executable, dry_run=False, env={"THETAVERSE_TEST_VAR": "sentinel"}
    )
    result = runner.run(
        _py("import os; print(os.environ['THETAVERSE_TEST_VAR'], 'PATH' in os.environ)")
    )
    assert result.stdout.strip() == "sentinel True"


def test_run_creates_parent_directories_of_declared_outputs(tmp_path: Path) -> None:
    """Missing parent directories for declared outputs are created before running."""
    target = tmp_path / "a" / "b" / "out.txt"
    runner = _Silent(executable=sys.executable, dry_run=False, resume=False)
    runner.run(_py("pass"), outputs=[target])
    assert target.parent.is_dir()


def test_run_records_provenance_for_a_real_execution(tmp_path: Path) -> None:
    """A real run records rc, duration and declared paths, with no dry-run note."""
    target = tmp_path / "out.txt"
    runner = _Silent(executable=sys.executable, dry_run=False, resume=False)
    runner.run(_py(f"open({str(target)!r},'w').write('x')"), outputs=[target])

    record = runner.provenance[0]
    assert record.notes is None
    assert record.parameters["returncode"] == 0
    assert record.outputs == [str(target)]
    assert target.read_text(encoding="utf-8") == "x"


# ---------------------------------------------------------------------------
# run(): failure handling
# ---------------------------------------------------------------------------


_FAILING = "import sys\nfor i in range(1, 26): sys.stderr.write('ERR%03d\\n' % i)\nsys.exit(3)\n"


def test_run_raises_external_tool_error_on_nonzero_exit() -> None:
    """A non-zero exit raises ExternalToolError carrying the status and argv."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    with pytest.raises(ExternalToolError) as excinfo:
        runner.run(_py(_FAILING))
    error = excinfo.value
    assert error.returncode == 3
    assert error.tool == "silent-tool"
    assert error.argv[0] == sys.executable


def test_run_error_message_includes_the_stderr_tail() -> None:
    """The error message carries the last 20 stderr lines, dropping earlier ones."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    with pytest.raises(ExternalToolError) as excinfo:
        runner.run(_py(_FAILING))
    message = str(excinfo.value)
    assert "exited with status 3" in message
    assert "ERR025" in message, "the final stderr line must be shown"
    assert "ERR006" in message
    assert "ERR001" not in message, "only the last 20 lines are kept"


def test_run_check_false_returns_instead_of_raising() -> None:
    """check=False surfaces the failure as a result rather than an exception."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    result = runner.run(_py(_FAILING), check=False)

    assert result.returncode == 3
    assert result.ok is False
    assert "ERR025" in result.stderr
    assert len(runner.provenance) == 1, "a failed-but-tolerated run is still recorded"


def test_run_raising_path_records_failed_provenance() -> None:
    """A checked process failure remains auditable even when it raises."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    with pytest.raises(ExternalToolError):
        runner.run(_py(_FAILING))
    assert len(runner.provenance) == 1
    assert runner.provenance[0].parameters["returncode"] == 3


def test_run_missing_executable_raises_executable_not_found() -> None:
    """A FileNotFoundError from exec is translated into ExecutableNotFoundError."""
    runner = _Silent(executable=MISSING, dry_run=False)
    with pytest.raises(ExecutableNotFoundError, match=MISSING):
        runner.run([MISSING, "--help"])


def test_run_timeout_raises_external_tool_error() -> None:
    """A child exceeding timeout= is reported as an ExternalToolError."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    with pytest.raises(ExternalToolError, match="Timed out"):
        runner.run(_py("import time; time.sleep(30)"), timeout=0.5)


# ---------------------------------------------------------------------------
# run(): resume
# ---------------------------------------------------------------------------


def test_resume_skips_when_declared_output_exists(tmp_path: Path) -> None:
    """With resume=True an existing declared output means nothing is executed."""
    target = tmp_path / "out.txt"
    target.write_text("original", encoding="utf-8")
    runner = _Silent(executable=sys.executable, dry_run=False, resume=True)

    result = runner.run(_py(f"open({str(target)!r},'w').write('OVERWRITTEN')"), outputs=[target])

    assert result.skipped is True
    assert result.ok is True
    assert result.returncode == 0
    assert result.duration_s == 0.0
    assert target.read_text(encoding="utf-8") == "original", "the command must not have run"
    assert runner.provenance[0].notes == "skipped (resume)"


def test_resume_does_not_skip_when_output_missing(tmp_path: Path) -> None:
    """With resume=True a missing declared output still runs the command."""
    target = tmp_path / "out.txt"
    runner = _Silent(executable=sys.executable, dry_run=False, resume=True)

    result = runner.run(_py(f"open({str(target)!r},'w').write('produced')"), outputs=[target])

    assert result.skipped is False
    assert target.read_text(encoding="utf-8") == "produced"


def test_resume_requires_all_outputs_to_exist(tmp_path: Path) -> None:
    """A partially complete output set does not count as done."""
    present, absent = tmp_path / "a.txt", tmp_path / "b.txt"
    present.write_text("a", encoding="utf-8")
    runner = _Silent(executable=sys.executable, dry_run=False, resume=True)

    result = runner.run(_py(f"open({str(absent)!r},'w').write('b')"), outputs=[present, absent])

    assert result.skipped is False
    assert absent.exists()


def test_resume_with_no_declared_outputs_always_runs(tmp_path: Path) -> None:
    """Resume cannot skip a command that declares no outputs."""
    marker = tmp_path / "ran.txt"
    runner = _Silent(executable=sys.executable, dry_run=False, resume=True)
    runner.run(_py(f"open({str(marker)!r},'w').write('ran')"))
    assert marker.exists()


def test_resume_takes_precedence_over_dry_run(tmp_path: Path) -> None:
    """The resume check runs before the dry-run check, so skipped wins."""
    target = tmp_path / "out.txt"
    target.write_text("x", encoding="utf-8")
    runner = _Silent(executable=sys.executable, dry_run=True, resume=True)

    result = runner.run(_py("pass"), outputs=[target])

    assert result.skipped is True
    assert result.dry_run is False


def test_manifest_resume_requires_matching_command_and_file_contents(tmp_path: Path) -> None:
    """Manifest mode reruns when argv or declared input/output bytes change."""
    output = tmp_path / "out.txt"
    counter = tmp_path / "counter.txt"
    manifest_dir = tmp_path / "manifests"
    code = (
        "from pathlib import Path\n"
        f"counter = Path({str(counter)!r})\n"
        "counter.write_text(str(int(counter.read_text()) + 1) if counter.exists() else '1')\n"
        f"Path({str(output)!r}).write_text('original')\n"
    )

    first = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    )
    initial = first.run(_py(code), outputs=[output])
    assert initial.skipped is False
    assert initial.manifest_path is not None and initial.manifest_path.is_file()
    assert initial.manifest_verified is False
    payload = json.loads(initial.manifest_path.read_text(encoding="utf-8"))
    assert payload["schema"] == EXTERNAL_RUN_MANIFEST_SCHEMA
    assert payload["output_fingerprints"][0]["sha256"]

    second = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    )
    resumed = second.run(_py(code), outputs=[output])
    assert resumed.skipped is True
    assert resumed.manifest_verified is True
    assert counter.read_text(encoding="utf-8") == "1"
    assert second.provenance[0].parameters["manifest_verified"] is True

    output.write_text("tampered", encoding="utf-8")
    changed_output = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    ).run(_py(code), outputs=[output])
    assert changed_output.skipped is False
    assert counter.read_text(encoding="utf-8") == "2"

    changed_command = code.replace("original", "changed")
    changed_argv = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    ).run(_py(changed_command), outputs=[output])
    assert changed_argv.skipped is False
    assert counter.read_text(encoding="utf-8") == "3"
    assert output.read_text(encoding="utf-8") == "changed"


def test_manifest_resume_detects_changed_inputs_and_malformed_manifest(tmp_path: Path) -> None:
    """Input fingerprints and malformed manifests fail closed by rerunning."""
    source = tmp_path / "input.txt"
    output = tmp_path / "out.txt"
    source.write_text("one", encoding="utf-8")
    code = (
        "from pathlib import Path\n"
        f"Path({str(output)!r}).write_text(Path({str(source)!r}).read_text())\n"
    )
    manifest_dir = tmp_path / "manifests"

    first = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    )
    first_result = first.run(_py(code), inputs=[source], outputs=[output])
    assert first_result.manifest_path is not None

    source.write_text("two", encoding="utf-8")
    second_result = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    ).run(_py(code), inputs=[source], outputs=[output])
    assert second_result.skipped is False
    assert output.read_text(encoding="utf-8") == "two"

    assert first_result.manifest_path is not None
    first_result.manifest_path.write_text("not-json", encoding="utf-8")
    third_result = _Silent(
        executable=sys.executable,
        dry_run=False,
        resume=True,
        manifest_dir=manifest_dir,
    ).run(_py(code), inputs=[source], outputs=[output])
    assert third_result.skipped is False


def test_manifest_mode_dry_run_does_not_write_manifest(tmp_path: Path) -> None:
    """Planning mode never creates manifest directories or files."""
    manifest_dir = tmp_path / "manifests"
    output = tmp_path / "out.txt"
    result = _Silent(
        executable=sys.executable,
        dry_run=True,
        resume=False,
        manifest_dir=manifest_dir,
    ).run(_py("pass"), outputs=[output])
    assert result.dry_run is True
    assert result.manifest_path is not None
    assert not manifest_dir.exists()


def test_manifest_path_cannot_be_inside_declared_output(tmp_path: Path) -> None:
    """A manifest must not become part of the output it fingerprints."""
    output = tmp_path / "out"
    runner = _Silent(executable=sys.executable, dry_run=True, manifest_dir=tmp_path / "manifests")
    with pytest.raises(ValueError, match="must not be inside declared output"):
        runner.run(
            _py("pass"),
            outputs=[output],
            manifest_path=output / "run.json",
        )


def test_runner_defaults_come_from_global_settings(monkeypatch: pytest.MonkeyPatch) -> None:
    """dry_run/resume default to the process-wide settings when not passed."""
    monkeypatch.setattr(settings, "dry_run", True)
    monkeypatch.setattr(settings, "resume", True)
    runner = _Silent()
    assert runner.dry_run is True and runner.resume is True
    assert _Silent(dry_run=False, resume=False).dry_run is False


# ---------------------------------------------------------------------------
# run(): logging
# ---------------------------------------------------------------------------


def test_log_dir_writes_stdout_and_stderr_files(tmp_path: Path) -> None:
    """log_dir captures each stream into <log_name>.stdout / .stderr."""
    log_dir = tmp_path / "logs"
    runner = _Silent(executable=sys.executable, dry_run=False, log_dir=log_dir)

    runner.run(
        _py("import sys; sys.stdout.write('OUT\\n'); sys.stderr.write('ERR\\n')"),
        log_name="mystep",
    )

    assert (log_dir / "mystep.stdout").read_text(encoding="utf-8") == "OUT\n"
    assert (log_dir / "mystep.stderr").read_text(encoding="utf-8") == "ERR\n"


def test_log_dir_is_created_on_demand(tmp_path: Path) -> None:
    """A nested, non-existent log directory is created before writing."""
    log_dir = tmp_path / "deep" / "logs"
    runner = _Silent(executable=sys.executable, dry_run=False, log_dir=log_dir)
    runner.run(_py("print('x')"), log_name="step")
    assert (log_dir / "step.stdout").is_file()


def test_log_dir_defaults_the_stem_to_the_tool_name(tmp_path: Path) -> None:
    """Without log_name the files are named after the tool."""
    log_dir = tmp_path / "logs"
    runner = _Silent(executable=sys.executable, dry_run=False, log_dir=log_dir)
    runner.run(_py("print('x')"))
    assert (log_dir / "silent-tool.stdout").is_file()


def test_log_dir_omits_files_for_empty_streams(tmp_path: Path) -> None:
    """No .stderr file is written when the tool wrote nothing to stderr."""
    log_dir = tmp_path / "logs"
    runner = _Silent(executable=sys.executable, dry_run=False, log_dir=log_dir)
    runner.run(_py("print('only stdout')"), log_name="step")
    assert (log_dir / "step.stdout").is_file()
    assert not (log_dir / "step.stderr").exists()


def test_logs_are_written_even_when_the_command_fails(tmp_path: Path) -> None:
    """Failure logs are flushed to disk before the exception propagates."""
    log_dir = tmp_path / "logs"
    runner = _Silent(executable=sys.executable, dry_run=False, log_dir=log_dir)
    with pytest.raises(ExternalToolError):
        runner.run(_py(_FAILING), log_name="boom")
    assert "ERR025" in (log_dir / "boom.stderr").read_text(encoding="utf-8")


def test_no_logs_written_without_a_log_dir(tmp_path: Path) -> None:
    """With log_dir unset nothing is written next to the working directory."""
    runner = _Silent(executable=sys.executable, dry_run=False)
    runner.run(_py("print('x')"), log_name="step")
    assert list(tmp_path.iterdir()) == []


# ---------------------------------------------------------------------------
# Adapters
# ---------------------------------------------------------------------------

#: Positional arguments each adapter's build_command requires, beyond self.
_BUILD_ARGS: dict[str, tuple[str, ...]] = {
    "bakta": (f"{EVIL}.fa", f"{EVIL}-out"),
    "rgi": (f"{EVIL}.faa", f"{EVIL}-prefix"),
    "dbcan": (f"{EVIL}.faa", f"{EVIL}-out"),
    "emapper": (f"{EVIL}.faa", f"{EVIL}-out"),
    "gtdbtk": (f"{EVIL}-genomes", f"{EVIL}-out"),
    "plasmidfinder": (f"{EVIL}.fa", f"{EVIL}-out"),
    "diamond": (f"{EVIL}.faa", f"{EVIL}-db", f"{EVIL}.tsv"),
    "blastp": (f"{EVIL}.faa", f"{EVIL}-db", f"{EVIL}.tsv"),
    "makeblastdb": (f"{EVIL}.faa", f"{EVIL}-db"),
    "hmmsearch": (f"{EVIL}.hmm", f"{EVIL}.faa", f"{EVIL}.tbl"),
    # Upstream assembly, binning and MAG-quality adapters.
    "megahit": (f"{EVIL}_R1.fq.gz", f"{EVIL}-out"),
    "spades": (f"{EVIL}_R1.fq.gz", f"{EVIL}-out"),
    "bowtie2": (f"{EVIL}-index", f"{EVIL}_R1.fq.gz", f"{EVIL}.sam"),
    "samtools": (f"{EVIL}.sam", f"{EVIL}.bam"),
    "metabat2": (f"{EVIL}.fa", f"{EVIL}-bin"),
    "maxbin": (f"{EVIL}.fa", f"{EVIL}-out"),
    "checkm": (f"{EVIL}-bins", f"{EVIL}-out"),
    # Gene and ORF callers.
    "pyrodigal": (f"{EVIL}.fa", f"{EVIL}-out"),
    "prodigal": (f"{EVIL}.fa", f"{EVIL}-out"),
    "prokka": (f"{EVIL}.fa", f"{EVIL}-dir"),
    # ARG detection and harmonization. hamronize and argnorm take a tool NAME
    # as their first argument, which must be a real one, so only the remaining
    # positions carry the metacharacter path.
    "abricate": (f"{EVIL}.fa",),
    "amrfinderplus": (f"{EVIL}.faa",),
    "deeparg": (f"{EVIL}.faa", f"{EVIL}-out"),
    "fargene": (f"{EVIL}.faa", f"{EVIL}-dir"),
    "hamronize": ("abricate", f"{EVIL}.tsv"),
    "argnorm": ("abricate", f"{EVIL}.tsv", f"{EVIL}-out"),
    # KEGG, mobile elements and clustering.
    "humann": (f"{EVIL}.fastq.gz", f"{EVIL}-out"),
    "kofamscan": (f"{EVIL}.faa", f"{EVIL}.tsv"),
    "genomad": (f"{EVIL}.fa", f"{EVIL}-dir"),
    "mmseqs": (f"{EVIL}.faa", f"{EVIL}-out", f"{EVIL}-tmp"),
    # Strain-level profiling.
    "instrain": (f"{EVIL}.bam", f"{EVIL}.fa", f"{EVIL}-out"),
    "strainscan": (f"{EVIL}.fq", f"{EVIL}-db", f"{EVIL}-out"),
    "metaphlan": (f"{EVIL}.fq", f"{EVIL}.tsv"),
    # MAG downstream: quality, dereplication, coverage, ANI.
    "checkm2": (f"{EVIL}-bins", f"{EVIL}-out"),
    "drep": (f"{EVIL}-genomes.txt", f"{EVIL}-out"),
    "coverm": (f"{EVIL}.fa", f"{EVIL}.tsv"),
    "quast": (f"{EVIL}.fa", f"{EVIL}-out"),
    "busco": (f"{EVIL}.fa", f"{EVIL}-out"),
    "gunc": (f"{EVIL}-bins", f"{EVIL}-out"),
    "skani": (f"{EVIL}_q.fa", f"{EVIL}_r.fa", f"{EVIL}.tsv"),
    # Expression / phylogeny.
    "salmon": (f"{EVIL}-index", f"{EVIL}-quant"),
    "iqtree": (f"{EVIL}.fasta",),
    # Read QC / rRNA depletion.
    "fastp": (f"{EVIL}_R1.fq.gz", f"{EVIL}_R1.clean.fq.gz"),
    "sortmerna": (f"{EVIL}_R1.fq.gz", f"{EVIL}-sortmerna"),
    "prefetch": ("SRR000001", f"{EVIL}-sra"),
    "fasterq_dump": (f"{EVIL}-sra/SRR000001", f"{EVIL}-fastq"),
}


def _prepare_databases(monkeypatch, tmp_path: Path) -> None:
    """Point every database lookup at a populated scratch directory.

    Most adapters treat a missing database as optional and simply omit the
    flag. geNomad cannot: it takes the database as a positional argument, so
    build_command genuinely fails without one. Giving every adapter a resolvable
    database keeps the registry-wide tests uniform.
    """
    root = tmp_path / "dbs"
    for name in (
        "genomad",
        "kofam",
        "bakta",
        "card",
        "dbcan",
        "eggnog",
        "gtdbtk",
        "plasmidfinder",
        "vfdb",
        "amrfinderplus",
        "deeparg",
        "abricate",
        "checkm2",
        "busco",
        "gunc",
    ):
        directory = root / name
        directory.mkdir(parents=True, exist_ok=True)
        # One file per marker pattern the specs look for.
        for marker in (
            "names.dmp",
            "ko_list",
            "bakta.db",
            "card.json",
            "CAZy.dmnd",
            "eggnog.db",
            "AMR.LIB",
            "version.txt",
            "config",
            "genomad_db.info",
            "sequences.fsa",
            "uniref100.KO.1.dmnd",
            "gunc_db.dmnd",
        ):
            if name == "checkm2" and marker.endswith(".dmnd") and marker != "uniref100.KO.1.dmnd":
                continue
            (directory / marker).write_text("", encoding="utf-8")
        (directory / "profiles").mkdir(exist_ok=True)
        (directory / "taxonomy").mkdir(exist_ok=True)
        (directory / "model").mkdir(exist_ok=True)
        (directory / "hmms").mkdir(exist_ok=True)
        (directory / "info").mkdir(exist_ok=True)
    monkeypatch.setenv("THETAVERSE_DB_DIR", str(root))


def test_build_args_table_covers_every_registered_runner() -> None:
    """The adapter test table stays in sync with the RUNNERS registry."""
    assert set(_BUILD_ARGS) == set(RUNNERS)


@pytest.mark.parametrize("name", sorted(RUNNERS))
def test_adapter_class_attributes_are_declared(name: str) -> None:
    """Every adapter names its executable, and any database it declares is known."""
    from thetaverse.core.config import DATABASES

    cls = RUNNERS[name]
    assert issubclass(cls, ToolRunner)
    assert isinstance(cls.exe_name, str) and cls.exe_name, f"{name} has no exe_name"
    assert isinstance(cls.exe_env_var, str) and cls.exe_env_var
    assert isinstance(cls.version_args, tuple) and cls.version_args
    assert cls.database is None or cls.database in DATABASES


@pytest.mark.parametrize("name", sorted(n for n, c in RUNNERS.items() if c.database is not None))
def test_database_backed_adapters_declare_a_known_database(name: str) -> None:
    """Adapters needing reference data name a database registered in DATABASES."""
    from thetaverse.core.config import DATABASES

    assert RUNNERS[name].database in DATABASES


@pytest.mark.parametrize("name", sorted(RUNNERS))
def test_adapter_build_command_returns_plain_strings(
    name: str, tmp_path: Path, monkeypatch
) -> None:
    """build_command yields a list[str] whose first element is the executable."""
    _prepare_databases(monkeypatch, tmp_path)
    fake_exe = tmp_path / f"fake-{name}"
    fake_exe.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")

    argv = RUNNERS[name](executable=fake_exe, dry_run=True).build_command(*_BUILD_ARGS[name])

    assert isinstance(argv, list)
    assert argv, "build_command must not return an empty argv"
    assert all(isinstance(part, str) for part in argv), (
        f"{name} emitted non-str argv elements: {[p for p in argv if not isinstance(p, str)]}"
    )
    assert argv[0] == str(fake_exe)


@pytest.mark.parametrize("name", sorted(RUNNERS))
def test_adapter_build_command_keeps_metacharacters_intact(
    name: str, tmp_path: Path, monkeypatch
) -> None:
    """Metacharacter-laden paths survive as single, unsplit, unquoted argv entries."""
    _prepare_databases(monkeypatch, tmp_path)
    fake_exe = tmp_path / f"fake-{name}"
    fake_exe.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")

    argv = RUNNERS[name](executable=fake_exe, dry_run=True).build_command(*_BUILD_ARGS[name])

    for supplied in _BUILD_ARGS[name]:
        # An output *prefix* is legitimately turned into derived paths
        # ("<prefix>.faa", "<prefix>_all.txt"), so the guarantee is that the
        # supplied text — verbatim or OS-rendered — survives intact inside a
        # single argv element, never split, quoted or truncated.
        forms = {supplied, str(Path(supplied))}
        carriers = [part for part in argv if any(form in part for form in forms)]
        assert carriers, f"{name} mangled, split or dropped the argument {supplied!r}"
    # Nothing was shell-escaped: no quoting characters were introduced.
    assert not any(part.startswith(("'", '"')) for part in argv)


@pytest.mark.parametrize("name", sorted(RUNNERS))
def test_adapter_build_command_needs_no_installed_tool(name: str, tmp_path: Path) -> None:
    """Injecting an executable makes command construction fully offline."""
    fake_exe = tmp_path / "exe"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    runner = RUNNERS[name](executable=fake_exe, dry_run=True)
    assert runner.is_available() is True
    assert runner.find_executable() == str(fake_exe)


def test_adapter_threads_default_to_settings_n_jobs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Thread counts fall back to settings.n_jobs when not passed explicitly."""
    monkeypatch.setattr(settings, "n_jobs", 7)
    fake_exe = tmp_path / "bakta"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")

    argv = RUNNERS["bakta"](executable=fake_exe, dry_run=True).build_command(
        "g.fa", tmp_path / "out"
    )

    assert argv[argv.index("--threads") + 1] == "7"


def test_adapter_explicit_threads_override_settings(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """An explicit threads= argument beats the global default."""
    monkeypatch.setattr(settings, "n_jobs", 7)
    fake_exe = tmp_path / "bakta"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")

    argv = RUNNERS["bakta"](executable=fake_exe, dry_run=True).build_command(
        "g.fa", tmp_path / "out", threads=2
    )

    assert argv[argv.index("--threads") + 1] == "2"


def test_bakta_places_the_genome_last(tmp_path: Path) -> None:
    """Bakta takes the genome as a trailing positional, after all flags."""
    fake_exe = tmp_path / "bakta"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["bakta"](executable=fake_exe, dry_run=True).build_command(
        "genome.fa", tmp_path / "out"
    )
    assert argv[-1] == "genome.fa"
    assert "--force" not in argv, "force defaults to False and must be dropped"


def test_bakta_force_becomes_a_bare_switch(tmp_path: Path) -> None:
    """force=True emits --force with no value, not '--force True'."""
    fake_exe = tmp_path / "bakta"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["bakta"](executable=fake_exe, dry_run=True).build_command(
        "genome.fa", tmp_path / "out", force=True
    )
    assert "--force" in argv
    assert argv[argv.index("--force") + 1 :] == ["genome.fa"]


def test_rgi_uses_the_main_subcommand(tmp_path: Path) -> None:
    """RGI's subcommand is the first argument after the executable."""
    fake_exe = tmp_path / "rgi"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["rgi"](executable=fake_exe, dry_run=True).build_command(
        "p.faa", tmp_path / "out"
    )
    assert argv[1] == "main"


def test_gtdbtk_uses_the_classify_wf_subcommand(tmp_path: Path) -> None:
    """GTDB-Tk's subcommand is the first argument after the executable."""
    fake_exe = tmp_path / "gtdbtk"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["gtdbtk"](executable=fake_exe, dry_run=True).build_command(
        tmp_path, tmp_path / "out"
    )
    assert argv[1] == "classify_wf"


def test_diamond_mode_precedes_its_flags(tmp_path: Path) -> None:
    """DIAMOND's alignment mode is positional and comes before every flag."""
    fake_exe = tmp_path / "diamond"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["diamond"](executable=fake_exe, dry_run=True).build_command(
        "q.faa", "db", "out.tsv", mode="blastx"
    )
    assert argv[1] == "blastx"
    assert argv.index("blastx") < argv.index("--query")


def test_hmmsearch_places_hmm_and_sequences_last(tmp_path: Path) -> None:
    """hmmsearch takes the profile then the sequence file as trailing positionals."""
    fake_exe = tmp_path / "hmmsearch"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    argv = RUNNERS["hmmsearch"](executable=fake_exe, dry_run=True).build_command(
        "p.hmm", "s.faa", "o.txt"
    )
    assert argv[-2:] == ["p.hmm", "s.faa"]
    assert "--domtblout" not in argv, "an unset optional flag must be dropped"


def test_makeblastdb_dbtype_selects_the_index_suffix(tmp_path: Path) -> None:
    """build() declares .pin for protein databases and .nin for nucleotide ones."""
    fake_exe = tmp_path / "makeblastdb"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    runner = RUNNERS["makeblastdb"](executable=fake_exe, dry_run=True)

    prot = runner.build(tmp_path / "in.faa", tmp_path / "db", dbtype="prot")
    nucl = runner.build(tmp_path / "in.fna", tmp_path / "db", dbtype="nucl")

    assert prot.outputs == [tmp_path / "db.pin"]
    assert nucl.outputs == [tmp_path / "db.nin"]


def test_emapper_output_prefix_defaults_to_the_query_stem(tmp_path: Path) -> None:
    """Without prefix=, emapper names its output after the input FASTA stem."""
    fake_exe = tmp_path / "emapper.py"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    runner = RUNNERS["emapper"](executable=fake_exe, dry_run=True)

    result = runner.annotate(tmp_path / "sample1.faa", tmp_path / "out")

    assert result.outputs == [tmp_path / "out" / "sample1.emapper.annotations"]


def test_gtdbtk_environment_is_empty_without_a_database(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """environment() yields no GTDBTK_DATA_PATH when the database is unresolvable."""
    monkeypatch.delenv("GTDBTK_DATA_PATH", raising=False)
    monkeypatch.delenv("THETAVERSE_DB_DIR", raising=False)
    monkeypatch.setattr(settings, "database_overrides", {})
    fake_exe = tmp_path / "gtdbtk"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    assert RUNNERS["gtdbtk"](executable=fake_exe).environment() == {}


def test_gtdbtk_environment_exports_the_resolved_database(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """environment() exports GTDBTK_DATA_PATH once the database is registered."""
    db = tmp_path / "gtdb"
    (db / "taxonomy").mkdir(parents=True)
    monkeypatch.setattr(settings, "database_overrides", {"gtdbtk": db})
    fake_exe = tmp_path / "gtdbtk"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")

    env = RUNNERS["gtdbtk"](executable=fake_exe).environment()

    assert env == {"GTDBTK_DATA_PATH": str(db.resolve())}


def test_runner_without_a_database_resolves_to_none(tmp_path: Path) -> None:
    """A tool declaring no database returns None rather than raising."""
    fake_exe = tmp_path / "diamond"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    assert RUNNERS["diamond"](executable=fake_exe).resolve_database() is None


def test_adapter_dry_run_high_level_method_creates_nothing(tmp_path: Path) -> None:
    """A dry-run adapter call records provenance without touching the filesystem."""
    fake_exe = tmp_path / "bakta"
    fake_exe.write_text("#!/bin/sh\n", encoding="utf-8")
    runner = RUNNERS["bakta"](executable=fake_exe, dry_run=True, resume=False)

    result = runner.annotate(tmp_path / "g.fa", tmp_path / "out")

    assert result.dry_run is True
    assert not (tmp_path / "out").exists()
    assert runner.provenance[0].operation == "external.bakta"


# ---------------------------------------------------------------------------
# The no-shell invariant, enforced against the source itself
# ---------------------------------------------------------------------------

_SOURCE_MODULES = [runner_module, tools_module]


def _executable_code(path: Path) -> str:
    """Return the module's source with all comments and string literals removed."""
    kept: list[str] = []
    with path.open("rb") as handle:
        for token in tokenize.tokenize(handle.readline):
            if token.type in {
                tokenize.COMMENT,
                tokenize.STRING,
                getattr(tokenize, "FSTRING_MIDDLE", -1),
            }:
                continue
            kept.append(token.string)
    return " ".join(kept)


@pytest.mark.parametrize("module", _SOURCE_MODULES, ids=lambda m: m.__name__)
def test_no_shell_keyword_anywhere_in_executable_source(module: Any) -> None:
    """'shell' never appears in real code — only in prose explaining its absence."""
    code = _executable_code(Path(module.__file__))
    # Tokens are space-joined, so collapse whitespace before substring checks.
    compact = "".join(code.split())
    assert "shell" not in compact, (
        f"{module.__name__} mentions 'shell' outside of comments/docstrings"
    )
    assert "shell=True" not in compact
    assert "os.system(" not in compact
    assert "subprocess.Popen(" not in compact


@pytest.mark.parametrize("module", _SOURCE_MODULES, ids=lambda m: m.__name__)
def test_every_subprocess_call_site_passes_a_list(module: Any) -> None:
    """Each subprocess invocation receives an argv list, never a shell string."""
    tree = ast.parse(Path(module.__file__).read_text(encoding="utf-8"))
    call_sites = 0

    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if not (
            isinstance(func, ast.Attribute)
            and isinstance(func.value, ast.Name)
            and func.value.id == "subprocess"
            and func.attr in {"run", "call", "check_call", "check_output", "Popen"}
        ):
            continue
        call_sites += 1
        where = f"{module.__name__}:{node.lineno}"

        shell_kwargs = [k for k in node.keywords if k.arg == "shell"]
        assert not shell_kwargs, f"{where} passes shell= to subprocess"

        assert node.args, f"{where} calls subprocess with no positional argv"
        first = node.args[0]
        assert not isinstance(first, ast.JoinedStr), f"{where} passes an f-string as argv"
        assert not (isinstance(first, ast.Constant) and isinstance(first.value, str)), (
            f"{where} passes a string literal as argv"
        )
        assert isinstance(first, (ast.List, ast.Name)), (
            f"{where} passes {type(first).__name__} as argv; expected a list"
        )

    if module is runner_module:
        assert call_sites >= 2, "expected the version and run call sites to be found"


def test_subprocess_run_is_never_wrapped_by_a_shell_at_runtime(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Observed at runtime: run() hands subprocess a list and no shell kwarg."""
    seen: dict[str, Any] = {}
    real_run = subprocess.run

    def spy(argv, **kwargs):
        seen["argv"] = argv
        seen["kwargs"] = kwargs
        return real_run(argv, **kwargs)

    monkeypatch.setattr(runner_module.subprocess, "run", spy)
    _Silent(executable=sys.executable, dry_run=False).run(_py("pass"))

    assert isinstance(seen["argv"], list)
    assert all(isinstance(part, str) for part in seen["argv"])
    assert "shell" not in seen["kwargs"]


def test_runner_module_documents_the_no_shell_invariant() -> None:
    """The invariant is stated in the module docstring, so it survives refactors."""
    assert "shell=True" in (runner_module.__doc__ or "")
