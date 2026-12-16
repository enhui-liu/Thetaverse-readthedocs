"""Resistome & virulence — the task home for ARG and virulence-factor work.

Everything an antibiotic-resistance-gene (ARG) or virulence-factor workflow
needs in one place: readers for the annotation tools (CARD/RGI, ABRicate,
AMRFinderPlus, DeepARG, FARGene, VFDB), cross-tool harmonisation and
agreement analysis on a shared hit schema, and tool-specific result plots.

The readers and the harmonisation tools live here physically: this package is
the single home of ``read_card``, ``read_vfdb``, the per-sample ARG screening
readers, :func:`harmonize_arg`, :func:`arg_tdata` and
:func:`arg_tool_agreement`. The canonical path continues through
``thetaverse.pp`` (filtering / transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting); only the
tool-specific plots (``card``, ``vfdb``) are still curated lazily from the
plotting layer so an ARG workflow reads top-to-bottom without browsing the
full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ._arg import ARG_TOOLS, arg_tdata, arg_tool_agreement, harmonize_arg
from ._argtools import (
    read_abricate,
    read_amrfinderplus,
    read_arg_reports,
    read_deeparg,
    read_fargene,
)
from ._card import read_card
from ._ontology import arg_locus_counts, resolve_arg_ontology
from ._vfdb import read_vfdb

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — tool-specific result plots
    "card": "pl",
    "vfdb": "pl",
}

__all__ = [
    "ARG_TOOLS",
    "arg_locus_counts",
    "arg_tdata",
    "arg_tool_agreement",
    "card",
    "harmonize_arg",
    "read_abricate",
    "read_amrfinderplus",
    "read_arg_reports",
    "read_card",
    "read_deeparg",
    "read_fargene",
    "read_vfdb",
    "resolve_arg_ontology",
    "vfdb",
]


def __getattr__(name: str) -> Any:
    """Resolve curated cross-layer names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
