"""Unified execution layer for external bioinformatics tools.

Every external program ThetaVerse drives goes through :class:`ToolRunner`, so
that executable discovery, version capture, argument construction, dry runs,
resume, logging, error reporting and provenance behave identically no matter
which tool is involved.

Commands are always built as an argument list and executed without a shell.
``shell=True`` is never used: it would make every path containing a space or a
shell metacharacter a correctness bug and an injection risk.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..core.config import settings
from ..core.exceptions import ExecutableNotFoundError, ExternalToolError
from ..core.logging import get_logger
from ..core.provenance import ProvenanceRecord

__all__ = ["CommandResult", "ToolRunner", "EXTERNAL_RUN_MANIFEST_SCHEMA", "which"]

_logger = get_logger("external")
EXTERNAL_RUN_MANIFEST_SCHEMA = "thetaverse.external.run/v1"


def _is_executable_file(path: Path) -> bool:
    """Existence plus an executability check that also holds on Windows.

    POSIX distinguishes X_OK; Windows os.access treats every readable file as
    executable, so a data file named by an env override would pass. There, an
    executable is a file whose suffix is a launchable one (PATHEXT). POSIX
    keeps the plain access check.
    """
    if not path.is_file() or not os.access(path, os.X_OK):
        return False
    if os.name != "nt":
        return True
    pathext = os.environ.get("PATHEXT", ".COM;.EXE;.BAT;.CMD").split(";")
    return path.suffix.casefold() in {ext.casefold() for ext in pathext}


def which(
    name: str, *, extra_candidates: Sequence[str] = (), env_var: str | None = None
) -> str | None:
    """Locate an executable, honouring an environment-variable override.

    Parameters
    ----------
    name
        Primary executable name, e.g. ``"bakta"``.
    extra_candidates
        Alternative names to try, e.g. ``("plasmidfinder.py",)``.
    env_var
        Environment variable that may hold an explicit path to the executable.

    Returns
    -------
    str or None
        Absolute path to the executable, or ``None`` if not found.
    """
    if env_var:
        override = os.environ.get(env_var)
        if override:
            override_path = Path(override).expanduser()
            # An override names a concrete file: it is honoured only when the
            # file is launchable. A bare command name is resolved through
            # PATH below. shutil.which must NOT re-admit a concrete file
            # path — on Windows it accepts any readable file regardless of
            # executability, which would defeat the check above.
            if _is_executable_file(override_path):
                return str(override_path.resolve())
            looks_like_path = (os.sep in override) or ("/" in override)
            if not looks_like_path:
                found = shutil.which(override)
                if found:
                    return found

    for candidate in (name, *extra_candidates):
        found = shutil.which(candidate)
        if found:
            return found
    return None


def _normalise_cwd(cwd: str | os.PathLike[str] | None) -> Path:
    """Resolve the working directory identity without requiring it to exist."""
    path = Path(cwd).expanduser() if cwd is not None else Path.cwd()
    if not path.is_absolute():
        path = Path.cwd() / path
    return path.resolve(strict=False)


def _canonical_json_bytes(value: Any) -> bytes:
    """Encode a manifest identity deterministically and without NaN values."""
    try:
        payload = json.dumps(
            value,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        )
    except (TypeError, ValueError) as exc:
        raise ValueError(f"external run manifest is not canonical JSON: {exc}") from exc
    return payload.encode("utf-8")


def _path_identity(path: Path, *, cwd: Path) -> str:
    """Return a stable absolute identity for a path supplied to a command."""
    candidate = path.expanduser()
    if not candidate.is_absolute():
        candidate = cwd / candidate
    return str(candidate.resolve(strict=False))


def _sha256_file(path: Path) -> tuple[int, str]:
    """Hash one regular file in bounded memory."""
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            size += len(chunk)
            digest.update(chunk)
    return size, digest.hexdigest()


def _fingerprint_path(path: Path) -> dict[str, Any]:
    """Return a content fingerprint for a file or directory.

    Symlinks and special files are rejected rather than followed. External
    tool outputs are long-lived evidence, so a manifest must never silently
    attest to a different target through a symlink.
    """
    if path.is_symlink():
        raise ValueError(f"path is a symlink: {path}")
    if not path.exists():
        return {"kind": "missing"}
    if path.is_file():
        size, digest = _sha256_file(path)
        return {"kind": "file", "bytes": size, "sha256": digest}
    if not path.is_dir():
        raise ValueError(f"unsupported path type: {path}")

    files: dict[str, dict[str, Any]] = {}
    directories: list[str] = []
    for raw_root, raw_dirs, raw_files in os.walk(path, topdown=True, followlinks=False):
        root = Path(raw_root)
        relative_root = root.relative_to(path).as_posix()
        if relative_root != ".":
            directories.append(relative_root)
        safe_dirs: list[str] = []
        for name in sorted(raw_dirs):
            child = root / name
            if child.is_symlink():
                raise ValueError(f"directory contains a symlink: {child}")
            safe_dirs.append(name)
        raw_dirs[:] = safe_dirs
        for name in sorted(raw_files):
            child = root / name
            if child.is_symlink() or not child.is_file():
                raise ValueError(f"directory contains an unsafe file: {child}")
            size, digest = _sha256_file(child)
            relative = child.relative_to(path).as_posix()
            files[relative] = {"bytes": size, "sha256": digest}
    return {
        "kind": "directory",
        "directories": sorted(directories),
        "files": {name: files[name] for name in sorted(files)},
    }


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    """Write one manifest atomically, refusing symlink destinations."""
    parent = path.parent
    if parent.exists() and (parent.is_symlink() or not parent.is_dir()):
        raise ValueError(f"manifest parent is not a directory: {parent}")
    parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():
        raise ValueError(f"manifest path is a symlink: {path}")
    temporary: Path | None = None
    try:
        descriptor, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.tmp-", dir=parent)
        temporary = Path(temporary_name)
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(json.dumps(dict(payload), indent=2, sort_keys=True) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        temporary.replace(path)
    except (OSError, TypeError, ValueError):
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        raise


@dataclass
class CommandResult:
    """Outcome of one external command.

    Attributes
    ----------
    argv
        The exact argument list that was executed.
    returncode
        Process exit status. ``0`` for a dry run or a skipped resume.
    stdout, stderr
        Captured streams, or empty strings when not captured.
    duration_s
        Wall-clock seconds the process ran. ``0.0`` when skipped.
    skipped
        True when resume detected existing outputs and nothing ran.
    dry_run
        True when the command was logged but not executed.
    outputs
        Paths the caller declared this command produces.
    manifest_path
        Optional persisted execution manifest used for strict resume.
    manifest_verified
        True only when a resume skip matched a complete manifest and all
        declared input/output fingerprints.
    """

    argv: list[str]
    returncode: int = 0
    stdout: str = ""
    stderr: str = ""
    duration_s: float = 0.0
    skipped: bool = False
    dry_run: bool = False
    outputs: list[Path] = field(default_factory=list)
    manifest_path: Path | None = None
    manifest_verified: bool = False

    @property
    def ok(self) -> bool:
        """Whether the command succeeded, was skipped, or was a dry run."""
        return self.returncode == 0

    @property
    def executed(self) -> bool:
        """Whether this invocation actually started the child process.

        A resume hit and a dry-run are both non-executing outcomes.  The
        distinction is useful in audit code that must count real tool starts
        rather than planned commands or reused outputs.
        """
        return not self.dry_run and not self.skipped

    @property
    def real_success(self) -> bool:
        """Whether this is a non-dry successful or trusted-resume result.

        ``ok`` intentionally retains its historical meaning (a dry-run has
        return code zero).  Use ``real_success`` when a workflow must not
        promote planning output to scientific evidence; a matching resume
        result is considered successful because its prior output manifest was
        validated before the skip.
        """
        return (
            not self.dry_run
            and self.returncode == 0
            and (not self.skipped or self.manifest_verified)
        )

    @property
    def command(self) -> str:
        """The command rendered as a copy-pasteable shell string.

        For display only — execution never goes through a shell.
        """
        import shlex

        return shlex.join(self.argv)

    def __repr__(self) -> str:
        if self.dry_run:
            state = "dry-run"
        elif self.skipped:
            state = "skipped"
        else:
            state = f"rc={self.returncode} in {self.duration_s:.1f}s"
        return f"CommandResult({self.argv[0] if self.argv else '?'}, {state})"


class ToolRunner:
    """Runs one external tool, with discovery, versioning and provenance.

    Subclasses in :mod:`thetaverse.external` set the class attributes and
    implement argument construction; this base class owns everything about
    *how* a command reaches the operating system.

    Parameters
    ----------
    executable
        Explicit path to the program. When ``None``, it is discovered from
        :attr:`exe_name`, :attr:`exe_aliases` and :attr:`exe_env_var`.
    dry_run
        Log commands without running them. Defaults to ``settings.dry_run``.
    resume
        Skip a command whose declared outputs already exist. Defaults to
        ``settings.resume``.
    log_dir
        Directory to write per-command ``.stdout``/``.stderr`` logs into.
    manifest_dir
        Optional directory for content-addressed execution manifests. When
        set, ``resume=True`` requires a matching manifest instead of trusting
        output-path existence alone.
    env
        Extra environment variables layered over ``os.environ``.

    Attributes
    ----------
    provenance : list[ProvenanceRecord]
        One record per command this runner executed.

    Examples
    --------
    >>> runner = ToolRunner(dry_run=True)                  # doctest: +SKIP
    >>> runner.run(["echo", "hello"])                      # doctest: +SKIP
    CommandResult(echo, dry-run)
    """

    #: Primary executable name. Subclasses override.
    exe_name: str = ""
    #: Alternative executable names to try during discovery.
    exe_aliases: tuple[str, ...] = ()
    #: Environment variable that may point directly at the executable.
    exe_env_var: str | None = None
    #: Arguments that make the tool print its version, e.g. ``("--version",)``.
    version_args: tuple[str, ...] = ("--version",)
    #: Key in :data:`thetaverse.core.config.DATABASES` for this tool's database.
    database: str | None = None

    def __init__(
        self,
        executable: str | os.PathLike[str] | None = None,
        *,
        dry_run: bool | None = None,
        resume: bool | None = None,
        log_dir: str | os.PathLike[str] | None = None,
        manifest_dir: str | os.PathLike[str] | None = None,
        env: Mapping[str, str] | None = None,
    ):
        self._executable = str(executable) if executable is not None else None
        self.dry_run = settings.dry_run if dry_run is None else dry_run
        self.resume = settings.resume if resume is None else resume
        self.log_dir = Path(log_dir).expanduser() if log_dir is not None else None
        self.manifest_dir = Path(manifest_dir).expanduser() if manifest_dir is not None else None
        self.env_overrides = dict(env or {})
        self.provenance: list[ProvenanceRecord] = []
        self._version_cache: str | None = None
        self._resolved_database_paths: set[Path] = set()
        self._cache_dependencies_complete = True
        self._last_execution_identity: dict[str, Any] | None = None
        self._logger = get_logger(f"external.{self.exe_name or type(self).__name__.lower()}")

    # -- discovery ------------------------------------------------------------

    @property
    def name(self) -> str:
        """Display name for this tool."""
        return self.exe_name or type(self).__name__

    def require_executable(self) -> str:
        """Locate the executable, raising if it is absent.

        The non-optional counterpart of :meth:`find_executable`, for the common
        case of building a command line where a missing tool is fatal anyway.

        Under ``dry_run`` a missing executable is **not** fatal: the bare tool
        name is returned instead. The purpose of a dry run is to review a
        pipeline before committing compute to it, which is exactly the moment
        the tools are least likely to be installed — on a laptop, or before the
        cluster environment is loaded. Raising here would make dry-run useful
        only where it is least needed.

        Raises
        ------
        ExecutableNotFoundError
            If the executable cannot be located and this is not a dry run.
        """
        if self.dry_run:
            return self.find_executable(required=False) or self.exe_name or self.name
        found = self.find_executable(required=True)
        assert found is not None  # find_executable(required=True) raises instead
        return found

    def find_executable(self, *, required: bool = True) -> str | None:
        """Locate the executable, caching the result.

        Parameters
        ----------
        required
            Raise if not found, rather than returning ``None``.

        Raises
        ------
        ExecutableNotFoundError
            If not found and ``required`` is true.
        """
        if self._executable is not None:
            return self._executable
        found = which(self.exe_name, extra_candidates=self.exe_aliases, env_var=self.exe_env_var)
        if found is not None:
            self._executable = found
            return found
        if not required:
            return None
        raise ExecutableNotFoundError(
            self.name,
            candidates=[self.exe_name, *self.exe_aliases],
            env_var=self.exe_env_var,
        )

    def is_available(self) -> bool:
        """Return whether the executable can be located."""
        return self.find_executable(required=False) is not None

    def resolve_database(
        self, path: str | os.PathLike[str] | None = None, *, required: bool = True
    ):
        """Locate this tool's reference database.

        Delegates to :func:`thetaverse.core.config.resolve_database` using
        :attr:`database`. Returns ``None`` if the tool declares no database.
        """
        if self.database is None:
            return None
        if self.dry_run and path is not None:
            return Path(path).expanduser().absolute()
        from ..core.config import resolve_database as _resolve

        resolved = _resolve(self.database, path, required=required)
        if resolved is not None:
            self._resolved_database_paths.add(Path(resolved).expanduser().resolve())
        return resolved

    # -- version --------------------------------------------------------------

    def version(self) -> str | None:
        """Return the tool's reported version string, or ``None``.

        The tool is invoked once and the result cached. A tool that is missing,
        that fails, or that is slow to respond yields ``None`` rather than
        raising — a missing version must never block an analysis.
        """
        if self._version_cache is not None:
            return self._version_cache
        executable = self.find_executable(required=False)
        if executable is None or not self.version_args:
            return None
        try:
            completed = subprocess.run(
                [executable, *self.version_args],
                env={**os.environ, **self.env_overrides},
                capture_output=True,
                text=True,
                timeout=60,
                check=False,
            )
        except (OSError, subprocess.SubprocessError):  # pragma: no cover - environment dependent
            return None
        output = (completed.stdout or completed.stderr or "").strip()
        if completed.returncode != 0 or not output:
            return None
        self._version_cache = output.splitlines()[0].strip()
        return self._version_cache

    def check_version(self, minimum: str | None = None) -> str | None:
        """Return the version, warning if it is below ``minimum``.

        The comparison is a lenient dotted-numeric one; an unparseable version
        logs a warning and is accepted, since tools vary wildly in how they
        report themselves.
        """
        reported = self.version()
        if reported is None or minimum is None:
            return reported
        found = _numeric_version(reported)
        wanted = _numeric_version(minimum)
        if found and wanted and found < wanted:
            self._logger.warning(
                "%s reports version %s, which is older than the recommended %s",
                self.name,
                reported,
                minimum,
            )
        return reported

    # -- execution ------------------------------------------------------------

    @staticmethod
    def build_args(
        *positional: Any,
        flags: Mapping[str, Any] | None = None,
        switches: Iterable[str] = (),
    ) -> list[str]:
        """Assemble an argument list from values, flags and switches.

        ``None`` and ``False`` flag values are dropped; ``True`` becomes a bare
        switch; a sequence value repeats the flag once per element. Everything
        is stringified, never quoted — there is no shell to quote for.

        Examples
        --------
        >>> ToolRunner.build_args("in.fa", flags={"--db": "/db", "--threads": 4})
        ['in.fa', '--db', '/db', '--threads', '4']
        >>> ToolRunner.build_args(flags={"--force": True, "--skip": None})
        ['--force']
        >>> ToolRunner.build_args(flags={"-i": ["a.fa", "b.fa"]})
        ['-i', 'a.fa', '-i', 'b.fa']
        """
        args: list[str] = [str(value) for value in positional if value is not None]
        for flag, value in (flags or {}).items():
            if value is None or value is False:
                continue
            if value is True:
                args.append(str(flag))
            elif isinstance(value, (list, tuple, set)):
                for item in value:
                    if item is not None:
                        args.extend([str(flag), str(item)])
            else:
                args.extend([str(flag), str(value)])
        args.extend(str(switch) for switch in switches)
        return args

    def run(
        self,
        argv: Sequence[str],
        *,
        outputs: Sequence[str | os.PathLike[str]] = (),
        inputs: Sequence[str | os.PathLike[str]] = (),
        cwd: str | os.PathLike[str] | None = None,
        capture: bool = True,
        check: bool = True,
        timeout: float | None = None,
        log_name: str | None = None,
        operation: str | None = None,
        manifest_path: str | os.PathLike[str] | None = None,
        create_output_parents: bool = True,
        database_inputs: Sequence[str | os.PathLike[str]] = (),
        cache_dependencies_complete: bool = True,
    ) -> CommandResult:
        """Execute one command and record what happened.

        Parameters
        ----------
        argv
            Full argument list including the program itself. Never passed to a
            shell.
        outputs
            Paths this command is expected to produce. Drives ``resume``, and
            their parent directories are created before the command runs.
        inputs
            Paths this command consumes, recorded in provenance.
        database_inputs
            Additional database files or directories whose content must be
            fingerprinted for verified resume. Databases obtained through
            ``resolve_database`` are also included automatically. Tool-internal
            databases that have not been identified cannot give verified hits.
        cwd
            Working directory for the child process.
        capture
            Capture stdout/stderr. When false the child inherits the parent's
            streams, which is what you want for a tool with a progress bar.
        check
            Raise :class:`~thetaverse.core.exceptions.ExternalToolError` on a
            non-zero exit status.
        timeout
            Seconds before the child is killed.
        log_name
            Basename for the ``.stdout``/``.stderr`` files written into
            :attr:`log_dir`. Defaults to the tool name.
        operation
            Provenance operation label. Defaults to ``external.<tool>``.
        manifest_path
            Optional explicit path for a content-addressed execution
            manifest. When omitted, :attr:`manifest_dir` derives a stable
            filename from the operation and declared outputs.
        create_output_parents
            Create output parent directories. Disable for tools such as
            MEGAHIT that require their own output directory to be absent.

        Returns
        -------
        CommandResult

        Raises
        ------
        ExternalToolError
            If the command failed and ``check`` is true.
        """
        argv = [str(a) for a in argv]
        self._cache_dependencies_complete = bool(cache_dependencies_complete)
        if not argv:
            raise ValueError("argv must not be empty")
        if not self.dry_run:
            current_identity = self._execution_identity(argv, cwd)
            if (
                self._last_execution_identity is not None
                and self._last_execution_identity != current_identity
            ):
                self._version_cache = None
            self._last_execution_identity = current_identity
        for dependency in database_inputs:
            path = Path(dependency).expanduser()
            self._resolved_database_paths.add(
                (path if path.is_absolute() else _normalise_cwd(cwd) / path).resolve()
            )
        # Include databases resolved by adapters, plus explicitly declared assets.
        # A reused runner conservatively retains earlier database dependencies.
        inputs = list(
            dict.fromkeys(
                [
                    *(str(p) for p in inputs),
                    *(str(p) for p in sorted(self._resolved_database_paths)),
                    *(str(p) for p in database_inputs),
                ]
            )
        )
        output_paths = [Path(p).expanduser() for p in outputs]
        if cwd is not None:
            command_cwd = _normalise_cwd(cwd)
            output_paths = [p if p.is_absolute() else command_cwd / p for p in output_paths]
            inputs = [
                Path(p).expanduser()
                if Path(p).expanduser().is_absolute()
                else command_cwd / Path(p).expanduser()
                for p in inputs
            ]
        label = operation or f"external.{self.name}"
        manifest = self._resolve_manifest_path(
            label,
            output_paths,
            cwd=cwd,
            explicit=manifest_path,
        )

        if self.resume and output_paths and all(p.exists() for p in output_paths):
            verified = manifest is not None and self._manifest_matches(
                manifest,
                label=label,
                argv=argv,
                inputs=inputs,
                outputs=output_paths,
                cwd=cwd,
            )
            if manifest is None or verified:
                if manifest is None:
                    self._logger.warning(
                        "%s: legacy existence-only resume is unverified; use manifest_dir for content validation",
                        self.name,
                    )
                self._logger.info(
                    "%s: outputs already present, skipping (resume). Outputs: %s",
                    self.name,
                    ", ".join(str(p) for p in output_paths),
                )
                result = CommandResult(
                    argv=argv,
                    skipped=True,
                    outputs=output_paths,
                    manifest_path=manifest,
                    manifest_verified=verified,
                )
                self._record(label, result, inputs)
                return result
            self._logger.info(
                "%s: outputs exist but execution manifest is absent or stale; rerunning",
                self.name,
            )

        if self.dry_run:
            self._logger.info("%s: [dry-run] %s", self.name, _render(argv))
            result = CommandResult(
                argv=argv,
                dry_run=True,
                outputs=output_paths,
                manifest_path=manifest,
            )
            self._record(label, result, inputs)
            return result

        input_fingerprints: list[dict[str, Any]] = []
        if manifest is not None:
            input_fingerprints = [_fingerprint_path(Path(path).expanduser()) for path in inputs]
            execution_identity = self._execution_identity(argv, cwd)

        if manifest is not None:
            # A failed rerun must never retain evidence from an older run.
            if manifest.is_symlink():
                raise ValueError(f"manifest path is a symlink: {manifest}")
            manifest.unlink(missing_ok=True)
        if create_output_parents:
            for path in output_paths:
                parent = path.parent
                if parent and not parent.exists():
                    parent.mkdir(parents=True, exist_ok=True)

        environment = {**os.environ, **self.env_overrides} if self.env_overrides else None

        self._logger.info("%s: %s", self.name, _render(argv))
        started = time.monotonic()
        try:
            completed = subprocess.run(
                argv,
                cwd=str(cwd) if cwd is not None else None,
                env=environment,
                capture_output=capture,
                text=True,
                timeout=timeout,
                check=False,
            )
        except FileNotFoundError as exc:
            raise ExecutableNotFoundError(argv[0]) from exc
        except subprocess.TimeoutExpired as exc:
            failed = CommandResult(
                argv=argv,
                returncode=-1,
                stderr=f"Timed out after {timeout}s",
                duration_s=time.monotonic() - started,
                outputs=output_paths,
                manifest_path=manifest,
            )
            self._record(label, failed, inputs)
            if self.log_dir is not None:
                self._write_logs(log_name or self.name, failed)
            raise ExternalToolError(
                self.name, returncode=-1, argv=argv, stderr=f"Timed out after {timeout}s"
            ) from exc
        duration = time.monotonic() - started

        result = CommandResult(
            argv=argv,
            returncode=completed.returncode,
            stdout=completed.stdout or "",
            stderr=completed.stderr or "",
            duration_s=duration,
            outputs=output_paths,
            manifest_path=manifest,
        )

        if capture and self.log_dir is not None:
            self._write_logs(log_name or self.name, result)

        if completed.returncode != 0:
            self._logger.error(
                "%s failed with status %d after %.1fs", self.name, completed.returncode, duration
            )
            if check:
                self._record(label, result, inputs)
                raise ExternalToolError(
                    self.name,
                    returncode=completed.returncode,
                    argv=argv,
                    stderr=result.stderr,
                )
        else:
            self._logger.debug("%s finished in %.1fs", self.name, duration)

        if (
            manifest is not None
            and result.returncode == 0
            and output_paths
            and all(path.exists() and not path.is_symlink() for path in output_paths)
        ):
            try:
                if input_fingerprints != [
                    _fingerprint_path(Path(path).expanduser()) for path in inputs
                ]:
                    raise ValueError(
                        "declared inputs changed during execution; result is not cacheable"
                    )
                if execution_identity != self._execution_identity(argv, cwd):
                    raise ValueError(
                        "execution identity changed during execution; result is not cacheable"
                    )
                output_fingerprints = [_fingerprint_path(path) for path in output_paths]
                payload = self._manifest_payload(
                    label,
                    argv,
                    inputs,
                    output_paths,
                    cwd=cwd,
                    input_fingerprints=input_fingerprints,
                    output_fingerprints=output_fingerprints,
                    returncode=result.returncode,
                    duration_s=result.duration_s,
                )
                _atomic_write_json(manifest, payload)
            except (OSError, TypeError, ValueError) as exc:
                self._logger.warning("could not write external run manifest %s: %s", manifest, exc)

        self._record(label, result, inputs)
        return result

    # -- internals ------------------------------------------------------------

    def _resolve_manifest_path(
        self,
        operation: str,
        outputs: Sequence[Path],
        *,
        cwd: str | os.PathLike[str] | None,
        explicit: str | os.PathLike[str] | None,
    ) -> Path | None:
        """Resolve an explicit or derived manifest path.

        Derived names are stable for one operation/output declaration, so a
        changed command or input is compared against the same manifest and
        causes a safe rerun instead of creating an unbounded set of files.
        """
        if explicit is None and self.manifest_dir is None:
            return None
        if explicit is None and not outputs:
            # A manifest directory cannot identify a command with no declared
            # outputs and such a command can never be skipped by resume.
            return None
        if explicit is not None:
            manifest = Path(explicit).expanduser()
            if not manifest.is_absolute():
                manifest = Path.cwd() / manifest
            manifest = manifest.resolve(strict=False)
        else:
            manifest_root = self.manifest_dir
            assert manifest_root is not None
            if not manifest_root.is_absolute():
                manifest_root = Path.cwd() / manifest_root
            manifest_root = manifest_root.resolve(strict=False)
            identity = {
                "schema": EXTERNAL_RUN_MANIFEST_SCHEMA,
                "operation": operation,
                "outputs": sorted(
                    _path_identity(path, cwd=Path.cwd().resolve()) for path in outputs
                ),
            }
            digest = hashlib.sha256(_canonical_json_bytes(identity)).hexdigest()
            manifest = manifest_root / f"{digest}.json"

        caller_cwd = Path.cwd().resolve()
        for output in outputs:
            output_identity = Path(_path_identity(output, cwd=caller_cwd))
            try:
                manifest.relative_to(output_identity)
            except ValueError:
                continue
            raise ValueError(
                f"external run manifest {manifest} must not be inside declared output {output}"
            )
        return manifest

    def _manifest_payload(
        self,
        operation: str,
        argv: Sequence[str],
        inputs: Sequence[str | os.PathLike[str]],
        outputs: Sequence[Path],
        *,
        cwd: str | os.PathLike[str] | None,
        input_fingerprints: Sequence[Mapping[str, Any]],
        output_fingerprints: Sequence[Mapping[str, Any]],
        returncode: int,
        duration_s: float,
    ) -> dict[str, Any]:
        """Build the JSON-safe payload written after a successful command."""
        command_cwd = _normalise_cwd(cwd)
        caller_cwd = Path.cwd().resolve()
        return {
            "schema": EXTERNAL_RUN_MANIFEST_SCHEMA,
            "operation": operation,
            "tool": self.name,
            "argv": [str(value) for value in argv],
            "cwd": str(command_cwd),
            "inputs": [_path_identity(Path(path), cwd=caller_cwd) for path in inputs],
            "outputs": [_path_identity(path, cwd=caller_cwd) for path in outputs],
            "input_fingerprints": [dict(value) for value in input_fingerprints],
            "output_fingerprints": [dict(value) for value in output_fingerprints],
            "env_overrides": {str(key): str(value) for key, value in self.env_overrides.items()},
            "tool_version": self.version(),
            "execution_identity": self._execution_identity(argv, cwd),
            "dependencies_complete": self._cache_dependencies_complete,
            "returncode": int(returncode),
            "duration_s": round(float(duration_s), 6),
            "created_at": time.time(),
        }

    def _manifest_matches(
        self,
        manifest: Path,
        *,
        label: str,
        argv: Sequence[str],
        inputs: Sequence[str | os.PathLike[str]],
        outputs: Sequence[Path],
        cwd: str | os.PathLike[str] | None,
    ) -> bool:
        """Return true only when command and current file contents match."""
        if manifest.is_symlink() or not manifest.is_file():
            return False
        if not self._cache_dependencies_complete:
            self._logger.warning(
                "%s: incomplete dependency declaration; refusing verified resume", self.name
            )
            return False
        if self.database is not None and not self._resolved_database_paths:
            self._logger.warning(
                "%s: database identity is unresolved; refusing verified resume", self.name
            )
            return False
        try:
            payload = json.loads(manifest.read_text(encoding="utf-8"))
            if not isinstance(payload, dict):
                return False
            command_cwd = _normalise_cwd(cwd)
            caller_cwd = Path.cwd().resolve()
            expected = {
                "schema": EXTERNAL_RUN_MANIFEST_SCHEMA,
                "operation": label,
                "tool": self.name,
                "argv": [str(value) for value in argv],
                "cwd": str(command_cwd),
                "inputs": [_path_identity(Path(path), cwd=caller_cwd) for path in inputs],
                "outputs": [_path_identity(path, cwd=caller_cwd) for path in outputs],
                "env_overrides": {
                    str(key): str(value) for key, value in self.env_overrides.items()
                },
                "tool_version": self.version(),
                "execution_identity": self._execution_identity(argv, cwd),
                "dependencies_complete": self._cache_dependencies_complete,
                "returncode": 0,
            }
            if any(payload.get(field) != value for field, value in expected.items()):
                return False
            input_fingerprints = [_fingerprint_path(Path(path).expanduser()) for path in inputs]
            if any(value.get("kind") == "missing" for value in input_fingerprints):
                return False
            output_fingerprints = [_fingerprint_path(path) for path in outputs]
            return (
                payload.get("input_fingerprints") == input_fingerprints
                and payload.get("output_fingerprints") == output_fingerprints
            )
        except (OSError, UnicodeError, TypeError, ValueError, json.JSONDecodeError):
            return False

    def _execution_identity(self, argv, cwd):
        """Fingerprint the launched executable and the active semantic schema.

        This does not attest to the complete interpreter environment or to
        container images. Those remain explicit dependency declarations.
        """
        from ..core.spec import THETASPEC_VERSION

        directory = _normalise_cwd(cwd)
        executable = Path(argv[0]).expanduser()
        if not executable.is_absolute():
            located = shutil.which(str(executable), path=self.env_overrides.get("PATH"))
            executable = Path(located) if located else directory / executable
        # OS installations commonly expose the executable through a symlink.
        executable = executable.resolve()
        return {
            "schema_version": THETASPEC_VERSION,
            "executable": str(executable),
            "fingerprint": _fingerprint_path(executable),
        }

    def _write_logs(self, stem: str, result: CommandResult) -> None:
        assert self.log_dir is not None
        self.log_dir.mkdir(parents=True, exist_ok=True)
        if result.stdout:
            (self.log_dir / f"{stem}.stdout").write_text(result.stdout, encoding="utf-8")
        if result.stderr:
            (self.log_dir / f"{stem}.stderr").write_text(result.stderr, encoding="utf-8")

    def _record(
        self, operation: str, result: CommandResult, inputs: Sequence[str | os.PathLike[str]]
    ) -> ProvenanceRecord:
        parameters: dict[str, Any] = {
            "argv": result.argv,
            "returncode": result.returncode,
            "duration_s": round(result.duration_s, 3),
            "inputs": [str(p) for p in inputs],
            "outputs": [str(p) for p in result.outputs],
            "tool_version": self.version() if not result.dry_run else None,
            "notes": "dry-run"
            if result.dry_run
            else ("skipped (resume)" if result.skipped else None),
        }
        if result.manifest_path is not None:
            parameters["manifest_path"] = str(result.manifest_path)
            parameters["manifest_verified"] = result.manifest_verified
        record = ProvenanceRecord.create(operation, **parameters)
        self.provenance.append(record)
        return record

    def attach_provenance(self, target: Any) -> None:
        """Copy this runner's provenance records onto a ThetaData or mtdata.

        Appends even when ``settings.track_provenance`` is false so external
        tool history is not lost after a workflow finishes.
        """
        log = getattr(target, "provenance", None)
        if log is None:
            raise TypeError(f"target {type(target).__name__!r} has no provenance attribute")
        for record in self.provenance:
            log.append(record)

    def __repr__(self) -> str:
        location = self.find_executable(required=False) or "not found"
        modes = [m for m, on in (("dry_run", self.dry_run), ("resume", self.resume)) if on]
        suffix = f", {'+'.join(modes)}" if modes else ""
        return f"{type(self).__name__}({self.name!r} at {location}{suffix})"


def _render(argv: Sequence[str]) -> str:
    """Render argv for a log line, without implying it went through a shell."""
    import shlex

    return shlex.join(str(a) for a in argv)


def _numeric_version(text: str) -> tuple[int, ...] | None:
    """Extract a dotted-numeric version tuple from arbitrary tool output."""
    import re

    match = re.search(r"(\d+(?:\.\d+)+)", text)
    if not match:
        return None
    try:
        return tuple(int(part) for part in match.group(1).split("."))
    except ValueError:  # pragma: no cover - defensive
        return None
