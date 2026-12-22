"""Strain-level ontology, readers, registry, and analysis."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse import diversity, ordination, pp
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.core.ontology import is_known_assay_type, normalize_assay_type
from thetaverse.datasets import toy_taxonomy
from thetaverse.io import (
    list_readers,
    read_mtdata,
)
from thetaverse.strain import (
    read_instrain,
    read_instrain_compare,
    read_instrain_profile,
    read_strainscan,
    strain_profile_analysis,
)
from thetaverse.strain._strain_io import (
    read_instrain_compare_chunked,
    read_instrain_profile_chunked,
    read_strainscan_chunked,
)
from thetaverse.taxonomy import read_metaphlan
from thetaverse.taxonomy._metaphlan import read_metaphlan_chunked

FIXTURES = Path(__file__).resolve().parent / "data" / "strain"


def test_strain_ontology() -> None:
    assert is_known_assay_type("strain")
    assert normalize_assay_type("instrain") == "strain"
    assert normalize_assay_type("StrainScan") == "strain"
    assert normalize_assay_type("sgb") == "taxonomy"
    assert normalize_assay_type("metaphlan") == "taxonomy"
    tdata = toy_taxonomy(n_samples=4, n_features=5, seed=0)
    # Construct explicit strain-typed tdata without warning
    from thetaverse.core import ThetaData

    s = ThetaData(tdata.X, assay_type="strain")
    assert s.assay_type == "strain"


def test_read_instrain_profile_fixture() -> None:
    path = FIXTURES / "genome_info.tsv"
    tdata = read_instrain_profile(path)
    assert tdata.assay_type == "strain"
    assert tdata.n_obs == 4
    assert tdata.n_vars == 3
    assert set(tdata.obs_names) == {"S01", "S02", "S03", "S04"}
    assert "MAG_A" in tdata.var_names
    assert float(tdata.X.loc["S01", "MAG_A"]) == pytest.approx(12.5)
    assert "io.read_instrain_profile" in tdata.provenance.operations()


def test_read_instrain_compare_and_analysis() -> None:
    path = FIXTURES / "comparisonsTable.tsv"
    tdata = read_instrain_compare(path)
    assert tdata.assay_type == "strain"
    assert tdata.n_obs == 4
    assert "popANI" in tdata.obsp or "popANI_distance" in tdata.obsp
    # Distance path: PCoA works on precomputed distances
    key = "popANI_distance" if "popANI_distance" in tdata.obsp else next(iter(tdata.obsp))
    coords = ordination.pcoa(tdata, distance_key=key, n_components=2, inplace=True)
    assert coords.shape[0] == 4
    assert "pcoa" in tdata.obsm

    # group metadata for PERMANOVA
    tdata.obs["group"] = ["A", "A", "B", "B"]
    result = diversity.permanova(
        tdata, group_key="group", distance_key=key, permutations=49, inplace=True
    )
    assert "pvalue" in result.index
    assert "permanova" in tdata.uns


def test_read_instrain_auto_and_strainscan_metaphlan() -> None:
    profile = read_instrain(FIXTURES / "genome_info.tsv")
    assert profile.assay_type == "strain"
    compare = read_instrain(FIXTURES / "comparisonsTable.tsv")
    assert "popANI" in compare.obsp or "popANI_distance" in compare.obsp

    ss = read_strainscan(FIXTURES / "strainscan_abundances.tsv")
    assert ss.assay_type == "strain"
    assert ss.n_obs == 3
    assert ss.n_vars == 2

    mp = read_metaphlan(FIXTURES / "metaphlan_profile.tsv", level="t")
    assert mp.assay_type == "strain"
    assert mp.n_obs == 3
    assert mp.n_vars == 2
    assert any("t__" in c or "SGB" in c for c in mp.var_names)


def test_metaphlan_chunked_reconstructs_level_filtered_profile() -> None:
    path = FIXTURES / "metaphlan_profile.tsv"
    blocks = list(read_metaphlan_chunked(path, chunksize=2, level="t"))

    assert [block.n_vars for block in blocks] == [1, 1]
    full = read_metaphlan(path, level="t")
    reconstructed = pd.concat([block.X for block in blocks], axis=1)
    pd.testing.assert_frame_equal(reconstructed, full.X)
    assert all(block.provenance[-1].operation == "io.read_metaphlan_chunked" for block in blocks)


def test_instrain_profile_chunked_streams_rows() -> None:
    blocks = list(read_instrain_profile_chunked(FIXTURES / "genome_info.tsv", chunksize=5))
    assert [len(block) for block in blocks] == [5, 5, 2]
    rows = pd.concat(blocks, ignore_index=True)
    assert {"sample", "genome", "value", "breadth"} <= set(rows.columns)
    assert rows.loc[(rows["sample"] == "S01") & (rows["genome"] == "MAG_A"), "value"].iloc[
        0
    ] == pytest.approx(12.5)
    assert blocks[0].attrs["value"] == "coverage"


def test_instrain_compare_chunked_streams_pairs_and_validates(tmp_path: Path) -> None:
    path = FIXTURES / "comparisonsTable.tsv"
    blocks = list(read_instrain_compare_chunked(path, chunksize=2))
    assert [len(block) for block in blocks] == [2, 2, 2]
    rows = pd.concat(blocks, ignore_index=True)
    assert {"name1", "name2", "metric", "distance"} <= set(rows.columns)
    assert rows.loc[0, "metric"] == pytest.approx(0.995)
    assert rows.loc[0, "distance"] == pytest.approx(0.005)
    assert blocks[0].attrs["metric"] == "popANI"

    malformed = tmp_path / "comparisons.tsv"
    malformed.write_text("name1\tname2\tpopANI\nA\tB\t1.2\n", encoding="utf-8")
    with pytest.raises(ParserError, match=r"\[0, 1\]"):
        list(read_instrain_compare_chunked(malformed))


def test_strainscan_chunked_reconstructs_wide_blocks_and_rejects_long(tmp_path: Path) -> None:
    wide = tmp_path / "strainscan-wide.tsv"
    wide.write_text("strain\tS01\tS02\nstrain_X\t0.4\t0.2\nstrain_Y\t0.1\t0.5\n", encoding="utf-8")
    blocks = list(read_strainscan_chunked(wide, chunksize=1))
    assert [block.shape for block in blocks] == [(2, 1), (2, 1)]
    rebuilt = pd.concat([block.X for block in blocks], axis=1)
    expected = pd.DataFrame(
        [[0.4, 0.1], [0.2, 0.5]],
        index=pd.Index(["S01", "S02"], name="sample"),
        columns=pd.Index(["strain_X", "strain_Y"], name="strain"),
    )
    pd.testing.assert_frame_equal(rebuilt, expected)

    long = tmp_path / "strainscan-long.tsv"
    long.write_text("sample\tstrain\tabundance\nS01\tstrain_X\t0.4\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="wide"):
        list(read_strainscan_chunked(long))


def test_read_mtdata_discovers_instrain(tmp_path: Path) -> None:
    results = tmp_path / "study"
    results.mkdir()
    # Copy profile under a recognizable name
    src = (FIXTURES / "genome_info.tsv").read_text(encoding="utf-8")
    (results / "cohort_genome_info.tsv").write_text(src, encoding="utf-8")
    mtdata = read_mtdata(results, tools=["instrain"])
    assert "instrain" in mtdata.assays
    tdata = mtdata["instrain"]
    assert tdata.assay_type == "strain"
    assert tdata.n_obs == 4


def test_strain_readers_registered() -> None:
    names = list_readers()
    assert "instrain" in names
    assert "strainscan" in names
    assert "metaphlan" in names


def test_strain_profile_analysis_helper() -> None:
    tdata = read_instrain_profile(FIXTURES / "genome_info.tsv")
    tdata.obs["group"] = ["case", "case", "ctrl", "ctrl"]
    # coverage matrix → jaccard beta path
    out = strain_profile_analysis(
        tdata, group_key="group", use_popani=False, permutations=49, inplace=True
    )
    assert "pcoa" in out
    assert "pcoa" in tdata.obsm

    compare = read_instrain_compare(FIXTURES / "comparisonsTable.tsv")
    compare.obs["group"] = ["A", "A", "B", "B"]
    out2 = strain_profile_analysis(
        compare, group_key="group", use_popani=True, permutations=49, inplace=True
    )
    assert out2["distance_key"] in {"popANI_distance", "popANI", "jaccard", "braycurtis"}


def test_pp_filter_on_strain_profile() -> None:
    tdata = read_instrain_profile(FIXTURES / "genome_info.tsv")
    filtered = pp.filter_features(tdata, min_prevalence=0.5)
    assert filtered.n_vars <= tdata.n_vars
    assert filtered.assay_type == "strain"
