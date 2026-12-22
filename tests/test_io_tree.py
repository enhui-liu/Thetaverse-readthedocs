"""Tree I/O tests: Newick round-trips and iTOL colour-strip annotation."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core import ValidationError
from thetaverse.phylogeny import read_newick, write_itol_annotation, write_newick


def test_newick_string_roundtrip(tmp_path: Path) -> None:
    """A Newick string writes verbatim and reads back as a tree."""
    pytest.importorskip("skbio")
    destination = write_newick("(a:1,(b:1,c:1):1);", tmp_path / "tree.nwk")
    tree = read_newick(destination)
    assert {tip.name for tip in tree.tips()} == {"a", "b", "c"}


def test_write_itol_annotation_layout_and_colors(tmp_path: Path) -> None:
    """The file is a valid DATASET_COLORSTRIP with one coloured line per tip."""
    tip_groups = {"tip2": "Firmicutes", "tip1": "Bacteroidetes", "tip3": "Firmicutes"}
    destination = write_itol_annotation(tip_groups, tmp_path / "itol.txt", label="Phylum")

    lines = destination.read_text(encoding="utf-8").splitlines()
    assert lines[:5] == [
        "DATASET_COLORSTRIP",
        "SEPARATOR TAB",
        "DATASET_LABEL\tPhylum",
        "COLOR\t#ff0000",
        "DATA",
    ]
    # Default palette in sorted group order: Bacteroidetes first, Firmicutes second.
    assert lines[5:] == [
        "tip1\t#1f77b4",
        "tip2\t#ff7f0e",
        "tip3\t#ff7f0e",
    ]


def test_write_itol_annotation_accepts_series_and_custom_colors(tmp_path: Path) -> None:
    """A pandas Series works, and custom colours override the palette."""
    tip_groups = pd.Series({"tip1": "Bacteroidetes", "tip2": "Firmicutes"})
    destination = write_itol_annotation(
        tip_groups,
        tmp_path / "nested" / "itol.txt",
        colors={"Firmicutes": "#a1B2c3"},
    )
    lines = destination.read_text(encoding="utf-8").splitlines()
    assert "tip1\t#1f77b4" in lines  # untouched group keeps the palette colour
    assert "tip2\t#a1B2c3" in lines


def test_write_itol_annotation_space_separator(tmp_path: Path) -> None:
    """A non-tab separator is declared as SPACE and used on every data line."""
    destination = write_itol_annotation({"tip1": "Firmicutes"}, tmp_path / "itol.txt", sep=" ")
    lines = destination.read_text(encoding="utf-8").splitlines()
    assert lines[1] == "SEPARATOR SPACE"
    assert lines[-1] == "tip1 #1f77b4"


def test_write_itol_annotation_is_deterministic(tmp_path: Path) -> None:
    """The same mapping writes byte-identical files, regardless of entry order."""
    first = {"tip2": "Firmicutes", "tip1": "Bacteroidetes"}
    second = {"tip1": "Bacteroidetes", "tip2": "Firmicutes"}
    a = write_itol_annotation(first, tmp_path / "a.txt")
    b = write_itol_annotation(second, tmp_path / "b.txt")
    assert a.read_bytes() == b.read_bytes()


def test_write_itol_annotation_rejects_empty_input(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match="at least one tip"):
        write_itol_annotation({}, tmp_path / "itol.txt")


def test_write_itol_annotation_rejects_non_string_keys(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match="keys must be strings"):
        write_itol_annotation({1: "Firmicutes"}, tmp_path / "itol.txt")  # type: ignore[dict-item]


def test_write_itol_annotation_rejects_malformed_colors(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match="#rrggbb"):
        write_itol_annotation(
            {"tip1": "Firmicutes"}, tmp_path / "itol.txt", colors={"Firmicutes": "red"}
        )
