"""Reader plugin registry."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from thetaverse.core.thetadata import ThetaData
from thetaverse.io import (
    list_readers,
    read_mtdata,
    register_reader,
    unregister_reader,
)
from thetaverse.io.registry import ReaderCandidate, ReaderSpec


def test_builtin_readers_listed() -> None:
    names = list_readers()
    assert "card" in names
    assert "gtdbtk" in names
    assert "bakta" in names


def test_register_custom_reader(tmp_path: Path) -> None:
    hits = tmp_path / "custom_hits.tsv"
    frame = pd.DataFrame(
        {
            "sample": ["s1", "s1", "s2"],
            "feature": ["f1", "f2", "f1"],
            "count": [1, 2, 3],
        }
    )
    frame.to_csv(hits, sep="\t", index=False)

    def read_custom(path, **kwargs):
        df = pd.read_csv(path, sep="\t")
        mat = df.pivot_table(index="sample", columns="feature", values="count", fill_value=0)
        return ThetaData(mat, assay_type="feature", name="custom")

    spec = ReaderSpec(
        name="custom_demo",
        tdata="custom",
        reader=read_custom,
        candidates=(ReaderCandidate("*custom_hits.tsv"),),
        description="test plugin",
    )
    register_reader(spec, overwrite=True)
    try:
        assert "custom_demo" in list_readers()
        mtdata = read_mtdata(tmp_path, tools=["custom_demo"])
        assert "custom" in mtdata.assays
        assert mtdata["custom"].shape[0] == 2
    finally:
        unregister_reader("custom_demo")


def test_register_custom_project_table_reader(tmp_path: Path) -> None:
    """Plugins can declare row-oriented project outputs without fake assays."""
    table_path = tmp_path / "custom_report.tsv"
    expected = pd.DataFrame({"entity": ["MAG1"], "score": [0.9]})
    expected.to_csv(table_path, sep="\t", index=False)

    def read_report(path, **kwargs):
        return pd.read_csv(path, sep="\t")

    spec = ReaderSpec(
        name="custom_table",
        tdata="custom_report",
        reader=read_report,
        candidates=(ReaderCandidate("*custom_report.tsv"),),
        output_kind="table",
        description="test project table plugin",
    )
    register_reader(spec, overwrite=True)
    try:
        mtdata = read_mtdata(tmp_path, tools=["custom_table"])
        assert mtdata.tdata_names == []
        assert mtdata.table_names == ["custom_report"]
        pd.testing.assert_frame_equal(mtdata.get_table("custom_report"), expected)
    finally:
        unregister_reader("custom_table")
