"""Tests for the strict HUMAnN functional-table reader."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.enzyme._humann import read_humann, read_humann_chunked


def _write(path: Path, header: str, rows: list[tuple[str, object, object]]) -> Path:
    frame = pd.DataFrame(rows, columns=[header, "s1", "s2"])
    frame.to_csv(path, sep="\t", index=False)
    return path


def test_merged_pathabundance_preserves_special_and_drops_stratified(tmp_path: Path) -> None:
    path = _write(
        tmp_path / "cohort_pathabundance.tsv",
        "# Pathway",
        [
            ("UNMAPPED", 2, 0),
            ("UNINTEGRATED", 1, 1),
            ("PWY-1", 3, 4),
            ("PWY-1|g__Bacteroides", 9, 10),
        ],
    )

    tdata = read_humann(path, samples=["s2", "s1", "s3"])

    assert list(tdata.obs_names) == ["s2", "s1", "s3"]
    assert list(tdata.var_names) == ["UNMAPPED", "UNINTEGRATED", "PWY-1"]
    assert tdata.X.loc["s1", "PWY-1"] == 3.0
    assert tdata.X.loc["s3"].sum() == 0.0
    assert tdata.assay_type == "pathway"
    assert "abundance" in tdata.layers
    assert tdata.var.loc["UNMAPPED", "is_special"]
    assert not tdata.var.loc["PWY-1", "is_stratified"]
    record = next(r for r in tdata.provenance if r.operation == "io.read_humann")
    assert record.parameters["dropped_stratified"] == 1


def test_biobakery_joined_sample_header_is_supported(tmp_path: Path) -> None:
    path = _write(
        tmp_path / "joined_pathabundance_relab.tsv",
        "Sample",
        [("PWY-1: glycolysis", 0.2, 0.4), ("PWY-2: acetate", 0.8, 0.6)],
    )

    tdata = read_humann(path, table="pathabundance")

    assert list(tdata.var_names) == ["PWY-1: glycolysis", "PWY-2: acetate"]
    assert tdata.X.loc["s2", "PWY-2: acetate"] == 0.6


def test_humann_policies_and_coverage_layer(tmp_path: Path) -> None:
    path = _write(
        tmp_path / "run_pathcoverage.tsv.gz",
        "# Pathway",
        [
            ("UNMAPPED", 0.2, 0.0),
            ("PWY-1", 0.5, 0.4),
            ("PWY-1|g__A", 0.1, 0.2),
        ],
    )
    tdata = read_humann(path, special="drop", stratified="all")
    assert tdata.assay_type == "pathway"
    assert "coverage" in tdata.layers
    assert "UNMAPPED" not in tdata.var_names
    assert "PWY-1|g__A" in tdata.var_names
    record = next(r for r in tdata.provenance if r.operation == "io.read_humann")
    assert record.parameters["dropped_special"] == 1


def test_per_sample_genefamilies_directory_and_zero_sample(tmp_path: Path) -> None:
    for sample, value in [("s1", 2), ("s2", 5)]:
        frame = pd.DataFrame({"# Gene Family": ["UniRef90_A", "UNMAPPED"], "Abundance": [value, 0]})
        frame.to_csv(tmp_path / f"{sample}_genefamilies.tsv", sep="\t", index=False)

    tdata = read_humann(tmp_path, table="genefamilies", samples=["s2", "s1", "s3"])

    assert tdata.assay_type == "gene"
    assert list(tdata.obs_names) == ["s2", "s1", "s3"]
    assert tdata.X.loc["s2", "UniRef90_A"] == 5.0
    assert tdata.X.loc["s3", "UniRef90_A"] == 0.0
    assert "abundance" in tdata.layers


def test_humann_rejects_ambiguous_pathway_file_and_bad_values(tmp_path: Path) -> None:
    ambiguous = _write(tmp_path / "results.tsv", "# Pathway", [("PWY-1", 1, 2)])
    with pytest.raises(ParserError, match="infer one HUMAnN table kind"):
        read_humann(ambiguous)

    bad = _write(tmp_path / "bad_pathabundance.tsv", "# Pathway", [("PWY-1", "oops", 2)])
    with pytest.raises(ParserError, match="non-numeric"):
        read_humann(bad)

    negative = _write(tmp_path / "negative_pathabundance.tsv", "# Pathway", [("PWY-1", -1, 2)])
    with pytest.raises(ParserError, match="negative"):
        read_humann(negative)


def test_humann_validates_policies(tmp_path: Path) -> None:
    path = _write(tmp_path / "x_genefamilies.tsv", "# Gene Family", [("A", 1, 2)])
    with pytest.raises(ValidationError, match="special"):
        read_humann(path, special="maybe")  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="stratified"):
        read_humann(path, stratified="maybe")  # type: ignore[arg-type]


def test_humann_chunked_streams_feature_blocks_and_matches_full_reader(tmp_path: Path) -> None:
    path = tmp_path / "cohort_pathabundance.tsv"
    frame = pd.DataFrame(
        {
            "# Pathway": ["PWY-1", "PWY-2", "PWY-3", "PWY-4", "PWY-5"],
            "s1": [1, 2, 3, 4, 5],
            "s2": [5, 4, 3, 2, 1],
        }
    )
    frame.to_csv(path, sep="\t", index=False)

    blocks = list(read_humann_chunked(path, chunksize=2))
    assert [block.n_vars for block in blocks] == [2, 2, 1]
    assert all(list(block.obs_names) == ["s1", "s2"] for block in blocks)
    assert [feature for block in blocks for feature in block.var_names] == [
        "PWY-1",
        "PWY-2",
        "PWY-3",
        "PWY-4",
        "PWY-5",
    ]
    assert all(block.provenance[-1].operation == "io.read_humann_chunked" for block in blocks)

    full = read_humann(path)
    reconstructed = pd.concat([block.X for block in blocks], axis=1)
    pd.testing.assert_frame_equal(reconstructed, full.X)


def test_humann_chunked_rejects_cross_chunk_duplicates_and_directories(tmp_path: Path) -> None:
    path = tmp_path / "run_pathabundance.tsv"
    frame = pd.DataFrame(
        {"# Pathway": ["PWY-1", "PWY-2", "PWY-1"], "s1": [1, 2, 3], "s2": [0, 1, 2]}
    )
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(ParserError, match="across chunks"):
        list(read_humann_chunked(path, chunksize=2))

    with pytest.raises(ValidationError, match="one merged HUMAnN file"):
        list(read_humann_chunked(tmp_path, chunksize=2))
