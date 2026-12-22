"""Assemble a whole :class:`MuThetaData` from one annotation results directory.

A study directory is the natural unit of a ThetaVerse run: the CARD, dbcan,
eggNOG-mapper, VFDB, PlasmidFinder, GTDB-Tk and Bakta workflows each drop their
tables into it, and :func:`read_mtdata` picks up whichever of them are there.
Readers may yield either sample × feature assays or canonical project tables;
the registry records which shape is expected.

Tool detection is driven by the public :mod:`thetaverse.io.registry` so
third-party readers can plug in without editing this module.
"""

from __future__ import annotations

import os
from collections.abc import Iterable, Sequence
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.muthetadata import MuThetaData
from ..core.thetadata import SparseThetaData, ThetaData
from .registry import (
    READERS,
    ReaderCandidate,
    ReaderSpec,
    ensure_builtin_readers,
    list_readers,
)

__all__ = ["read_mtdata", "TOOL_TDATA_NAMES", "available_tools"]

_logger = get_logger("io")


def available_tools() -> list[str]:
    """Return the tool keys :func:`read_mtdata` understands, in read order."""
    ensure_builtin_readers()
    _refresh_tool_tdata_names()
    return list_readers()


def tool_tdata_names() -> dict[str, str]:
    """Return ``{tool_key: project_tdata_name}`` for every registered reader."""
    ensure_builtin_readers()
    return {name: READERS.require(name).tdata for name in READERS.names()}


# Eager snapshot for back-compat; re-run :func:`tool_tdata_names` after plugins.
TOOL_TDATA_NAMES: dict[str, str] = {}


def _refresh_tool_tdata_names() -> dict[str, str]:
    TOOL_TDATA_NAMES.clear()
    TOOL_TDATA_NAMES.update(tool_tdata_names())
    return TOOL_TDATA_NAMES


def _glob_first(directory: Path, pattern: str) -> Path | None:
    """Return the first file matching ``pattern`` in ``directory`` or a child."""
    searches = [pattern]
    if not pattern.startswith("**"):
        searches.append(f"*/{pattern}")

    for search in searches:
        matches = sorted(p for p in directory.glob(search) if p.is_file())
        if not matches:
            continue
        if len(matches) > 1:
            _logger.info(
                "read_mtdata: %d files match %r under %s, using %s",
                len(matches),
                pattern,
                directory,
                matches[0].name,
            )
        return matches[0]
    return None


def _locate(directory: Path, spec: ReaderSpec) -> tuple[Path, ReaderCandidate] | None:
    """Return the input to hand the reader, or ``None`` if the tool did not run."""
    for candidate in spec.candidates:
        found = _glob_first(directory, candidate.pattern)
        if found is None:
            continue
        return (directory if candidate.directory else found), candidate
    return None


def _resolve_tools(tools: Iterable[str] | None) -> list[str]:
    """Validate and order a ``tools=`` selection."""
    ensure_builtin_readers()
    _refresh_tool_tdata_names()
    known = list_readers()
    if tools is None:
        return known
    if isinstance(tools, str):
        raise ValidationError(
            f"tools must be a sequence of tool names, not the string {tools!r}; "
            f"pass [{tools!r}] for a single tool"
        )
    selected = list(dict.fromkeys(str(t) for t in tools))
    unknown = [t for t in selected if t not in READERS]
    if unknown:
        raise ValidationError(f"unknown tool(s) {unknown}; available tools are {known}")
    return [key for key in known if key in selected]


def _as_sparse(tdata: ThetaData) -> SparseThetaData:
    """Copy one reader result into the native CSR-backed representation."""
    if isinstance(tdata, SparseThetaData):
        return tdata
    return SparseThetaData(
        tdata.X,
        obs=tdata.obs,
        var=tdata.var,
        layers=dict(tdata.layers),
        obsm=dict(tdata.obsm),
        varm=dict(tdata.varm),
        obsp=dict(tdata.obsp),
        uns=tdata.uns,
        assay_type=tdata.assay_type,
        name=tdata.name,
        provenance=tdata.provenance,
    )


def read_mtdata(
    directory: str | os.PathLike[str],
    *,
    name: str | None = None,
    sample_metadata: pd.DataFrame | str | os.PathLike[str] | None = None,
    tools: Sequence[str] | None = None,
    strict: bool = False,
    sparse: bool = False,
) -> MuThetaData:
    """Read a whole annotation results directory into a :class:`MuThetaData`.

    Every registered reader is looked for in ``directory`` and in its immediate
    subdirectories. Assay readers register samples × features objects under
    ``mtdata.assays``; project-table readers keep their canonical DataFrame in
    ``mtdata.tables`` without fabricating a dummy sample axis. See
    :func:`thetaverse.io.list_readers` for the current set (built-ins plus any
    plugins).

    Parameters
    ----------
    directory
        Results directory to scan.
    name
        Project label. Defaults to the directory's own name.
    sample_metadata
        Study-level sample table (DataFrame or path).
    tools
        Restrict the scan to these tool keys. ``None`` tries all registered
        readers.
    strict
        When true, a missing tool raises :class:`FileNotFoundError`.
    sparse
        Convert each discovered assay to :class:`~thetaverse.core.SparseThetaData`
        before registering it in the project. Tool readers still parse their
        source formats normally; this option makes the shared downstream
        object CSR-backed.

    Returns
    -------
    MuThetaData
        One assay or project-level table per tool that was found. Empty
        projects are valid when ``strict=False``.
    """
    root = Path(directory).expanduser()
    if not root.exists():
        raise FileNotFoundError(f"read_mtdata: no such directory: {root}")
    if not root.is_dir():
        raise FileNotFoundError(
            f"read_mtdata: expected a results directory, but {root} is a file. "
            "Use the per-tool reader for a single file."
        )

    selected = _resolve_tools(tools)
    mtdata = MuThetaData(name=name if name is not None else root.name)

    found: dict[str, str] = {}
    found_assays: dict[str, str] = {}
    found_tables: dict[str, str] = {}
    missing: list[str] = []
    for key in selected:
        spec = READERS.require(key)
        located = _locate(root, spec)
        if located is None:
            if strict:
                raise FileNotFoundError(
                    f"read_mtdata: {key} produced no output in {root} "
                    f"(strict=True). Looked for "
                    f"{[c.pattern for c in spec.candidates]}."
                )
            _logger.info("read_mtdata: no %s output in %s, skipping %r", key, root, spec.tdata)
            missing.append(key)
            continue

        source, candidate = located
        result = spec.reader(source, **dict(candidate.kwargs))
        if spec.output_kind == "table":
            if not isinstance(result, pd.DataFrame):
                raise ValidationError(
                    f"reader {key!r} is registered as output_kind='table' but returned "
                    f"{type(result).__name__}; expected a pandas DataFrame"
                )
            mtdata.add_table(spec.tdata, result)
            found_tables[key] = str(source)
            _logger.info(
                "read_mtdata: %s -> project table %r (%d x %d) from %s",
                key,
                spec.tdata,
                result.shape[0],
                result.shape[1],
                source,
            )
        else:
            if not isinstance(result, ThetaData):
                raise ValidationError(
                    f"reader {key!r} is registered as output_kind='assay' but returned "
                    f"{type(result).__name__}; expected a ThetaData"
                )
            if sparse:
                result = _as_sparse(result)
            mtdata.add_tdata(spec.tdata, result)
            found_assays[key] = str(source)
            _logger.info(
                "read_mtdata: %s -> tdata %r (%d x %d) from %s",
                key,
                spec.tdata,
                result.n_obs,
                result.n_vars,
                source,
            )
        found[key] = str(source)

    if not found:
        _logger.warning(
            "read_mtdata: no recognised tool output under %s; "
            "returning an empty MuThetaData. Tools tried: %s",
            root,
            selected,
        )

    if sample_metadata is not None:
        if isinstance(sample_metadata, pd.DataFrame):
            mtdata.sample_metadata = sample_metadata
        else:
            from ._tables import read_sample_metadata

            mtdata.sample_metadata = read_sample_metadata(sample_metadata)
    mtdata.sync_sample_metadata()

    mtdata.record(
        "io.read_mtdata",
        directory=str(root),
        tools_requested=selected,
        tools_found=sorted(found),
        tools_missing=missing,
        assays=[READERS.require(k).tdata for k in found_assays],
        tables=[READERS.require(k).tdata for k in found_tables],
        inputs=[found[k] for k in found],
        strict=strict,
        storage="csr" if sparse else "dense",
        n_samples=len(mtdata.samples),
        notes=(
            f"{len(found)} of {len(selected)} tool(s) found under {root}: "
            f"{', '.join(sorted(found)) or 'none'}"
        ),
    )
    return mtdata
