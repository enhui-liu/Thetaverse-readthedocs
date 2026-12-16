"""CAMI/Bioboxes taxonomic profiling reader contracts."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError
from thetaverse.taxonomy import read_cami_profile
from thetaverse.taxonomy._cami import read_cami_profile_chunked

PROFILE = """\
# CAMI taxonomic profiling output
@Version:0.9.2
@SampleID:s1
@Ranks:genus|species
@TaxonomyID:ncbi-test
@__program__:profiler-a
@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE
10\tgenus\t2|10\tBacteria|Alpha\t60
11\tgenus\t2|11\tBacteria|Beta\t40
101\tspecies\t2|10|101\tBacteria|Alpha|A one\t20
101\tspecies\t2|10|101\tBacteria|Alpha|A one\t10
102\tspecies\t2|10|102\tBacteria|Alpha|A two\t0
@Version:0.9.2
@SampleID:s2
@Ranks:genus|species
@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE
10\tgenus\t2|10\tBacteria|Alpha\t30
11\tgenus\t2|11\tBacteria|Beta\t20
101\tspecies\t2|10|101\tBacteria|Alpha|A one\t25
103\tspecies\t2|11|103\tBacteria|Beta|B one\t25
"""


def _write(path: Path, content: str = PROFILE) -> Path:
    path.write_text(content, encoding="utf-8")
    return path


def test_read_cami_profile_preserves_reported_mass_and_metadata(tmp_path: Path) -> None:
    data = read_cami_profile(_write(tmp_path / "profile.tsv"))

    assert data.shape == (2, 4)
    assert list(data.obs_names) == ["s1", "s2"]
    assert list(data.var_names) == ["genus:10", "genus:11", "species:101", "species:103"]
    assert data.X.loc["s1", "species:101"] == pytest.approx(0.3)
    assert data.X.loc["s1", "species:103"] == 0
    assert data.X.loc["s2", ["genus:10", "genus:11"]].sum() == pytest.approx(0.5)
    assert data.var.loc["species:101", "taxid"] == "101"
    assert data.var.loc["species:101", "rank"] == "species"
    assert data.var.loc["species:101", "taxpath_name"].endswith("A one")
    assert data.obs.loc["s1", "cami_version"] == "0.9.2"
    assert data.obs.loc["s1", "cami_program"] == "profiler-a"
    assert data.obs.loc["s1", "cami_taxonomy_id"] == "ncbi-test"
    assert data.uns["cami_profile"]["scale"] == "fraction"
    assert data.provenance[-1].operation == "io.read_cami_profile"


def test_read_cami_profile_rank_filter_and_normalization(tmp_path: Path) -> None:
    data = read_cami_profile(_write(tmp_path / "profile.tsv"), rank="SPECIES", normalize=True)

    assert list(data.var_names) == ["species:101", "species:103"]
    np.testing.assert_allclose(data.X.sum(axis=1), [1.0, 1.0])
    assert data.X.loc["s1", "species:101"] == 1.0
    assert data.X.loc["s2", "species:103"] == 0.5
    assert data.uns["cami_profile"]["normalized_per_rank"] is True
    assert data.uns["cami_profile"]["rank_filter"] == "species"


def test_read_cami_profile_chunked_preserves_rows_and_normalizes(tmp_path: Path) -> None:
    path = _write(tmp_path / "profile.tsv", PROFILE)
    chunks = list(read_cami_profile_chunked(path, chunksize=2, rank="species", normalize=True))

    assert [len(chunk) for chunk in chunks] == [2, 2]
    rows = pd.concat(chunks, ignore_index=True)
    assert {"sample", "feature", "taxid", "rank", "percentage", "abundance"} <= set(rows.columns)
    assert rows["feature"].tolist() == ["species:101", "species:101", "species:101", "species:103"]
    assert rows.loc[rows["sample"] == "s1", "abundance"].tolist() == pytest.approx([2 / 3, 1 / 3])
    assert rows.loc[rows["sample"] == "s2", "abundance"].tolist() == pytest.approx([0.5, 0.5])
    assert chunks[0].attrs["normalize"] is True
    assert chunks[0].attrs["rank"] == "species"


def test_read_cami_profile_chunked_supports_gzip(tmp_path: Path) -> None:
    path = tmp_path / "profile.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(PROFILE)

    rows = pd.concat(list(read_cami_profile_chunked(path, chunksize=3)), ignore_index=True)
    assert len(rows) == 8
    assert rows["cami_version"].dropna().unique().tolist() == ["0.9.2"]


def test_read_cami_profile_accepts_gzip(tmp_path: Path) -> None:
    path = tmp_path / "profile.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(PROFILE)
    data = read_cami_profile(path)
    assert data.shape == (2, 4)


@pytest.mark.parametrize(
    ("content", "message"),
    [
        (
            "@SampleID:s\n@Ranks:species\n@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n1\tspecies\t1\t5\n",
            "missing metadata",
        ),
        (
            "@SampleID:s\n@Version:1\n@Ranks:species\n@@TAXID\tRANK\tPERCENTAGE\n1\tspecies\t5\n",
            "missing ['TAXPATH']",
        ),
        (
            "@SampleID:s\n@Version:1\n@Ranks:species\n@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n1\tspecies\t1\t-1\n",
            "finite and non-negative",
        ),
        (
            "@SampleID:s\n@Version:1\n@Ranks:species\n@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n1\tspecies\t1\tnan\n",
            "finite and non-negative",
        ),
        (
            "@SampleID:s\n@Version:1\n@Ranks:species\n@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n1\tspecies\t1\t0\n",
            "no positive taxon rows",
        ),
        (
            "@SampleID:s\n@Version:1\n@Ranks:species\n@@TAXID\tRANK\tTAXPATH\tPERCENTAGE\n1\tspecies\t1\t5\n@SampleID:s\n",
            "duplicate sample ID",
        ),
    ],
)
def test_read_cami_profile_rejects_malformed_input(
    tmp_path: Path, content: str, message: str
) -> None:
    with pytest.raises(ParserError, match=message.replace("[", r"\[").replace("]", r"\]")):
        read_cami_profile(_write(tmp_path / "bad.profile", content))


def test_read_cami_profile_rejects_missing_rank_and_non_file(tmp_path: Path) -> None:
    path = _write(tmp_path / "profile.tsv")
    with pytest.raises(ParserError, match="no positive taxon rows"):
        read_cami_profile(path, rank="family")
    with pytest.raises(ParserError, match="expected a file"):
        read_cami_profile(tmp_path)
    with pytest.raises(FileNotFoundError, match="CAMI profile not found"):
        read_cami_profile(tmp_path / "missing.profile")
