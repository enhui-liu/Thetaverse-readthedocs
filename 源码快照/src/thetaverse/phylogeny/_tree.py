"""Newick tree I/O helpers."""

from __future__ import annotations

import os
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import pandas as pd

from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger

__all__ = ["read_newick", "write_itol_annotation", "write_newick"]

_logger = get_logger(__name__)

#: Fixed qualitative palette for iTOL colour strips (matplotlib tab10).
_ITOL_PALETTE = (
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
)

_HEX_COLOR = re.compile(r"^#[0-9a-fA-F]{6}$")


def read_newick(path: str | os.PathLike[str] | Any) -> Any:
    """Read a Newick tree (requires ``scikit-bio`` / ``thetaverse[ordination]``)."""
    from ._phylo import load_tree

    return load_tree(path)


def write_newick(tree: Any, path: str | os.PathLike[str]) -> Path:
    """Write a scikit-bio TreeNode (or Newick string) to ``path``."""
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(tree, str):
        destination.write_text(tree if tree.endswith("\n") else tree + "\n", encoding="utf-8")
    else:
        require("skbio", purpose="to write Newick trees")
        with destination.open("w", encoding="utf-8") as handle:
            tree.write(handle, format="newick")
    _logger.info("wrote Newick tree %s", destination)
    return destination


def write_itol_annotation(
    tip_groups: Mapping[str, str] | pd.Series,
    path: str | os.PathLike[str],
    *,
    label: str = "Group",
    colors: Mapping[str, str] | None = None,
    sep: str = "\t",
) -> Path:
    """Write an iTOL ``DATASET_COLORSTRIP`` annotation colouring tree tips by group.

    ``tip_groups`` maps tree tip names to a group label (e.g. phylum). Each
    group gets one colour, taken from ``colors`` when given or from a fixed
    qualitative palette otherwise (deterministic in sorted group order), and
    tips are written in sorted order so identical input gives identical bytes.

    Examples
    --------
    >>> import thetaverse as tv
    >>> tv.phylogeny.write_itol_annotation({"tip1": "Firmicutes"}, "itol_colors.txt")  # doctest: +SKIP
    """
    mapping = dict(tip_groups.to_dict() if isinstance(tip_groups, pd.Series) else tip_groups)
    if not mapping:
        raise ValidationError("tip_groups must map at least one tip to a group")
    bad_keys = [key for key in mapping if not isinstance(key, str)]
    if bad_keys:
        raise ValidationError(f"tip_groups keys must be strings, got {bad_keys[:3]!r}")

    groups = sorted(set(mapping.values()))
    color_map = {group: _ITOL_PALETTE[i % len(_ITOL_PALETTE)] for i, group in enumerate(groups)}
    if colors is not None:
        for group, color in colors.items():
            if not isinstance(color, str) or not _HEX_COLOR.match(color):
                raise ValidationError(
                    f"color for group {group!r} must be a '#rrggbb' hex string, got {color!r}"
                )
        color_map.update(colors)

    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "DATASET_COLORSTRIP",
        f"SEPARATOR {'TAB' if sep == '\t' else 'SPACE'}",
        f"DATASET_LABEL{sep}{label}",
        f"COLOR{sep}#ff0000",
        "DATA",
    ]
    lines.extend(f"{tip}{sep}{color_map[group]}" for tip, group in sorted(mapping.items()))
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _logger.info("wrote iTOL annotation %s", destination)
    return destination
