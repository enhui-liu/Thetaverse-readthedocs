"""Symlink-safe output writes for evidence reports."""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any


def _reject_symlink(path: Path) -> None:
    if path.is_symlink():
        raise ValueError(f"refusing symlink output: {path}")


def _reject_input_collision(path: Path, input_paths: tuple[Path, ...]) -> None:
    resolved = path.resolve(strict=False)
    for input_path in input_paths:
        if resolved == input_path.resolve(strict=False):
            raise ValueError(f"output must not overwrite input: {path}")


def write_text_output(
    path: str | Path,
    content: str,
    *,
    input_paths: tuple[str | Path, ...] = (),
    force: bool = False,
) -> Path:
    """Write one text output atomically, refusing existing files by default."""

    destination = Path(path)
    _reject_symlink(destination)
    _reject_input_collision(destination, tuple(Path(item) for item in input_paths))
    if destination.exists() and not force:
        raise FileExistsError(f"refusing to overwrite existing output: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.tmp-", dir=destination.parent
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        if destination.exists() and not force:
            raise FileExistsError(f"refusing to overwrite existing output: {destination}")
        temporary.replace(destination)
    finally:
        if temporary.exists():
            temporary.unlink()
    return destination


def write_json_output(
    path: str | Path,
    payload: Any,
    *,
    input_paths: tuple[str | Path, ...] = (),
    force: bool = False,
) -> Path:
    return write_text_output(
        path,
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n",
        input_paths=input_paths,
        force=force,
    )
