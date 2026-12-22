"""A small dependency scheduler around the external execution contract."""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..core.exceptions import ValidationError
from ..core.provenance import ProvenanceRecord
from ..external import CommandResult, ToolRunner, get_runner
from ..external._runner import _atomic_write_json


@dataclass(frozen=True)
class Step:
    """One shell-free command and its explicit file dependencies.

    Paths are absolute to make a saved plan independent of the launch directory.
    ``depends_on`` names predecessor steps. Inputs supplied by another step
    must have that producer among their ancestors.
    """

    name: str
    argv: tuple[str, ...]
    inputs: tuple[Path, ...] = ()
    outputs: tuple[Path, ...] = ()
    depends_on: tuple[str, ...] = ()
    tool: str | None = None
    create_output_parents: bool = True
    env: tuple[tuple[str, str], ...] = ()
    prepare_dirs: tuple[Path, ...] = ()

    def __post_init__(self) -> None:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", self.name):
            raise ValueError("step names must be filesystem-safe identifiers")
        if not self.argv or any(not isinstance(x, str) or "\0" in x for x in self.argv):
            raise ValueError("argv must contain strings without NUL characters")
        if not self.outputs:
            raise ValueError("every workflow step must declare outputs")
        object.__setattr__(self, "argv", tuple(self.argv))
        object.__setattr__(self, "depends_on", tuple(self.depends_on))
        for attr in ("inputs", "outputs", "prepare_dirs"):
            object.__setattr__(
                self, attr, tuple(Path(p).expanduser().absolute() for p in getattr(self, attr))
            )

    @classmethod
    def from_runner(
        cls,
        name: str,
        tool: str,
        *args: Any,
        inputs: Sequence[str | Path],
        outputs: Sequence[str | Path],
        depends_on: Sequence[str] = (),
        builder: str = "build_command",
        create_output_parents: bool = True,
        **kwargs: Any,
    ) -> Step:
        """Build a command without executing it; tool-specific options go to its builder."""
        if not builder.startswith("build_"):
            raise ValueError("builder must name a build_* command method")
        runner = get_runner(tool, dry_run=True)
        argv = getattr(runner, builder)(*args, **kwargs)
        return cls(
            name,
            tuple(argv),
            tuple(Path(p) for p in inputs),
            tuple(Path(p) for p in outputs),
            tuple(depends_on),
            tool,
            create_output_parents,
        )

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible plan entry."""
        return {
            "name": self.name,
            "argv": list(self.argv),
            "tool": self.tool,
            "inputs": [str(p) for p in self.inputs],
            "outputs": [str(p) for p in self.outputs],
            "depends_on": list(self.depends_on),
            "create_output_parents": self.create_output_parents,
            "env": dict(self.env),
            "prepare_dirs": [str(p) for p in self.prepare_dirs],
        }


@dataclass
class WorkflowResult:
    """Results in plan order, with provenance attachable to a study object."""

    commands: dict[str, CommandResult]
    provenance: list[ProvenanceRecord] = field(default_factory=list)

    @property
    def verified(self) -> bool:
        """Whether all commands ran successfully or resumed from verified manifests."""
        return bool(self.commands) and all(r.real_success for r in self.commands.values())

    def attach_provenance(self, target: Any) -> None:
        """Append command history to a ThetaData or MuThetaData."""
        for record in self.provenance:
            target.provenance.append(record)


class Workflow:
    """Validated DAG with bounded concurrency and per-step execution manifests.

    ``max_workers`` limits simultaneous programs, independently of each tool's
    thread count. On failure no further descendants start; already running
    independent programs finish. Completed manifests remain resumable.
    One work directory must not be shared by concurrent workflow invocations.
    """

    def __init__(self, steps: Sequence[Step], *, work_dir: str | Path):
        self.steps = tuple(steps)
        self.work_dir = Path(work_dir).expanduser().absolute()
        if not self.steps or len({s.name for s in self.steps}) != len(self.steps):
            raise ValueError("a workflow needs uniquely named steps")
        by_name = {s.name: s for s in self.steps}
        ancestors: dict[str, set[str]] = {}

        def visit(name: str, visiting: set[str]) -> set[str]:
            if name in ancestors:
                return ancestors[name]
            if name not in by_name:
                raise ValueError(f"unknown dependency {name!r}")
            if name in visiting:
                raise ValueError(f"dependency cycle involving {name!r}")
            parents = set(by_name[name].depends_on)
            result = set(parents)
            for parent in parents:
                result.update(visit(parent, visiting | {name}))
            ancestors[name] = result
            return result

        for step in self.steps:
            visit(step.name, set())
        outputs: list[tuple[Path, str]] = []
        for step in self.steps:
            for output in step.outputs:
                if self.work_dir == output or output in self.work_dir.parents:
                    raise ValueError("workflow state cannot live inside a declared output")
                for previous, owner in outputs:
                    if (
                        output == previous
                        or output in previous.parents
                        or previous in output.parents
                    ):
                        raise ValueError(f"overlapping outputs: {owner} and {step.name}")
                outputs.append((output, step.name))
        for step in self.steps:
            for source in step.inputs:
                for output, producer in outputs:
                    if (source == output or output in source.parents) and producer not in ancestors[
                        step.name
                    ]:
                        raise ValueError(
                            f"{step.name} consumes {producer} output without a dependency"
                        )

    def plan(self) -> dict[str, Any]:
        """Return the complete reviewable plan without executing or writing anything."""
        return {
            "schema": "thetaverse.workflow/v1",
            "work_dir": str(self.work_dir),
            "steps": [s.to_dict() for s in self.steps],
        }

    def run(
        self,
        *,
        resume: bool = True,
        dry_run: bool = False,
        max_workers: int = 1,
        timeout: float | None = None,
        env: Mapping[str, str] | None = None,
    ) -> WorkflowResult:
        """Execute the plan, checking input existence and declared output production.

        Resume compares command, working directory, environment overrides,
        tool version and SHA256 fingerprints of all declared inputs/outputs.
        Include reference databases among inputs when their changes must
        invalidate cached results. No external data are downloaded implicitly.
        """
        if isinstance(max_workers, bool) or not isinstance(max_workers, int) or max_workers < 1:
            raise ValueError("max_workers must be a positive integer")
        if timeout is not None and timeout <= 0:
            raise ValueError("timeout must be positive")
        if not dry_run:
            self.work_dir.mkdir(parents=True, exist_ok=True)
        lock = self.work_dir / ".running"
        if not dry_run:
            try:
                with lock.open("x") as handle:
                    handle.write(
                        "Remove only after confirming the previous invocation has stopped.\n"
                    )
            except FileExistsError as exc:
                raise ValidationError(f"workflow already running or stale lock: {lock}") from exc

        def execute(step: Step) -> tuple[CommandResult, list[ProvenanceRecord]]:
            if not dry_run:
                missing = [str(p) for p in step.inputs if not p.exists()]
                if missing:
                    raise ValidationError(f"{step.name}: missing inputs: {missing}")
                for directory in step.prepare_dirs:
                    directory.mkdir(parents=True, exist_ok=True)
            options: dict[str, Any] = {
                "dry_run": dry_run,
                "resume": resume and not dry_run,
                "manifest_dir": self.work_dir / "manifests",
                "log_dir": self.work_dir / "logs",
                "env": {**(env or {}), **dict(step.env)},
            }
            runner = get_runner(step.tool, **options) if step.tool else ToolRunner(**options)
            if step.tool is None:
                runner.version_args = ()
            command = runner.run(
                step.argv,
                inputs=step.inputs,
                outputs=step.outputs,
                cwd=self.work_dir,
                timeout=timeout,
                operation=f"workflow.{step.name}",
                log_name=step.name,
                create_output_parents=step.create_output_parents,
            )
            if not dry_run:
                missing = [str(p) for p in step.outputs if not p.exists()]
                if missing:
                    raise ValidationError(
                        f"{step.name}: command produced no declared outputs: {missing}"
                    )
                try:
                    if len(step.outputs) == 1 and step.tool in {
                        "drep",
                        "gtdbtk",
                        "busco",
                        "gunc",
                        "skani",
                        "prefetch",
                        "fasterq_dump",
                    }:
                        validator = getattr(runner, "_validate_output", None)
                        if callable(validator):
                            validator(step.outputs[0])
                    for output in step.outputs:
                        if output.is_dir() and not any(output.rglob("*")):
                            raise ValidationError(f"{step.name}: empty output directory: {output}")
                except Exception:
                    if command.manifest_path is not None:
                        command.manifest_path.unlink(missing_ok=True)
                    raise
                if command.manifest_path is None or not command.manifest_path.is_file():
                    raise ValidationError(f"{step.name}: execution manifest could not be persisted")
            return command, runner.provenance

        completed: dict[str, tuple[CommandResult, list[ProvenanceRecord]]] = {}
        pending = {s.name: s for s in self.steps}
        try:
            if not dry_run:
                (self.work_dir / "result.json").unlink(missing_ok=True)
                _atomic_write_json(self.work_dir / "plan.json", self.plan())
            with ThreadPoolExecutor(max_workers=max_workers) as pool:
                running: dict[Future[tuple[CommandResult, list[ProvenanceRecord]]], str] = {}
                while pending or running:
                    for name, step in list(pending.items()):
                        if len(running) >= max_workers:
                            break
                        if set(step.depends_on).issubset(completed):
                            running[pool.submit(execute, step)] = name
                            del pending[name]
                    done, _ = wait(running, return_when=FIRST_COMPLETED)
                    for future in done:
                        completed[running.pop(future)] = future.result()
            result = WorkflowResult(
                {s.name: completed[s.name][0] for s in self.steps},
                [r for s in self.steps for r in completed[s.name][1]],
            )
            if not dry_run:
                _atomic_write_json(
                    self.work_dir / "result.json",
                    {
                        "schema": "thetaverse.workflow-result/v1",
                        "verified": result.verified,
                        "steps": {
                            name: {
                                "argv": r.argv,
                                "returncode": r.returncode,
                                "skipped": r.skipped,
                                "manifest": str(r.manifest_path),
                            }
                            for name, r in result.commands.items()
                        },
                    },
                )
            return result
        finally:
            if not dry_run:
                lock.unlink(missing_ok=True)
