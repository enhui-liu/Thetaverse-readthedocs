"""Named palettes, notebook/nature themes, and colour helpers."""

from __future__ import annotations

import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


def test_named_palettes_are_public() -> None:
    names = tv.pl.list_palettes()
    assert "sc" in names
    assert "okabe" in names
    assert "tol" in names
    sc = tv.pl.get_palette("sc")
    assert len(sc) == 28
    assert all(colour.startswith("#") and len(colour) == 7 for colour in sc)
    assert tv.pl.get_palette("sc", n=12) == sc[:12]
    assert len(tv.pl.get_palette("okabe", n=10)) == 10
    with pytest.raises(ValueError, match="Unknown palette"):
        tv.pl.get_palette("not-a-palette")


def test_notebook_and_nature_themes_are_richer() -> None:
    publication = tv.pl.get_theme("publication")
    notebook = tv.pl.get_theme("notebook")
    nature = tv.pl.get_theme("nature")
    assert publication.dpi == 300
    assert len(publication.categorical) == 8
    assert len(notebook.categorical) == 28
    assert notebook.grid is True
    assert len(nature.categorical) >= 8
    assert nature.name == "nature"


def test_resolve_colors_accepts_named_palette() -> None:
    labels = ["a", "b", "c", "a"]
    colours = tv.pl.resolve_colors(labels, palette="sc")
    assert colours[0] == colours[3]
    assert colours[0] != colours[1]
    assert colours[0] == tv.pl.get_palette("sc")[0]


def test_phylum_colors_are_stable() -> None:
    mapped = tv.pl.phylum_colors(["Bacillota", "Firmicutes", "Mystery", "Other"])
    assert mapped[0] == mapped[1]
    assert mapped[3] == "#BDBDBD"
    assert mapped[2].startswith("#")


def test_palplot_returns_axes() -> None:
    pytest.importorskip("matplotlib")
    ax = tv.pl.palplot("sc", n=8)
    assert ax is not None
    import matplotlib.pyplot as plt

    plt.close("all")


def test_style_sets_notebook_theme() -> None:
    pytest.importorskip("matplotlib")
    previous = tv.pl.get_theme().name
    try:
        theme = tv.pl.style("notebook")
        assert theme.name == "notebook"
        assert tv.pl.get_theme().name == "notebook"
    finally:
        tv.pl.set_theme(previous)


def test_composition_accepts_sc_palette() -> None:
    pytest.importorskip("matplotlib")
    tdata = tv.datasets.toy_taxonomy()
    ax = tv.pl.plot_composition(tdata, palette="sc", top_n=6)
    assert ax is not None
    import matplotlib.pyplot as plt

    plt.close("all")


def test_sample_proportion_keeps_one_bar_per_sample_ordered_by_group() -> None:
    pytest.importorskip("matplotlib")
    tdata = tv.datasets.toy_taxonomy()
    grouped = tv.pl.plot_composition(tdata, group_key="group", top_n=4)
    group_labels = [tick.get_text() for tick in grouped.get_xticklabels()]
    assert len(group_labels) == tdata.obs["group"].nunique()

    sampled = tv.pl.plot_sample_proportion(tdata, group_key="group", top_n=4)
    sample_labels = [tick.get_text() for tick in sampled.get_xticklabels()]
    expected = tdata.obs["group"].sort_values(kind="stable").index.astype(str).tolist()
    assert sample_labels == expected
    alias = tv.pl.sample_proportion(tdata, group_key="group", top_n=4)
    assert [tick.get_text() for tick in alias.get_xticklabels()] == expected
    with pytest.raises(ValidationError, match="layout"):
        tv.pl.plot_composition(tdata, group_key="group", layout="wide")
    with pytest.raises(ValidationError, match="group_key"):
        tv.pl.plot_composition(tdata, layout="sample")
    import matplotlib.pyplot as plt

    plt.close("all")


def test_taxa_barplot_phylum_palette_and_sample_layout() -> None:
    pytest.importorskip("matplotlib")
    tdata = tv.datasets.toy_taxonomy()
    tdata.var["phylum"] = [
        "Bacillota" if index % 2 == 0 else "Pseudomonadota" for index in range(tdata.n_vars)
    ]
    ax = tv.pl.plot_taxa_barplot(
        tdata,
        rank="phylum",
        group_key="group",
        layout="sample",
        palette="phylum",
        top_n=4,
    )
    labels = [tick.get_text() for tick in ax.get_xticklabels()]
    expected = tdata.obs["group"].sort_values(kind="stable").index.astype(str).tolist()
    assert labels == expected
    import matplotlib.pyplot as plt

    plt.close("all")
