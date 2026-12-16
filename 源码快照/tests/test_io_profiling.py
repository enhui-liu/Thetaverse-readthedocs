"""Tests for MAG coverage readers (CoverM)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core import ParserError, ValidationError
from thetaverse.mag import read_coverm
from thetaverse.mag._profiling import read_coverm_chunked


def test_read_coverm_wide(tmp_path: Path) -> None:
    path = tmp_path / "coverm.tsv"
    pd.DataFrame(
        {
            "Contig": ["bin1", "bin2"],
            "S1": [0.4, 0.1],
            "S2": [0.2, 0.3],
        }
    ).to_csv(path, sep="\t", index=False)
    tdata = read_coverm(path)
    assert list(tdata.obs_names) == ["S1", "S2"]
    assert list(tdata.var_names) == ["bin1", "bin2"]
    assert tdata.assay_type == "coverage"


def test_read_coverm_chunked_reconstructs_wide_metric_table(tmp_path: Path) -> None:
    path = tmp_path / "coverm.tsv"
    pd.DataFrame(
        {
            "Genome": ["bin1", "bin2", "bin3", "bin4", "bin5"],
            "S1 TPM": [1, 2, 3, 4, 5],
            "S2 TPM": [5, 4, 3, 2, 1],
        }
    ).to_csv(path, sep="\t", index=False)

    blocks = list(read_coverm_chunked(path, chunksize=2, method="tpm"))

    assert [block.n_vars for block in blocks] == [2, 2, 1]
    assert [feature for block in blocks for feature in block.var_names] == [
        "bin1",
        "bin2",
        "bin3",
        "bin4",
        "bin5",
    ]
    reconstructed = pd.concat([block.X for block in blocks], axis=1)
    pd.testing.assert_frame_equal(reconstructed, read_coverm(path).X)


def test_read_coverm_long_selects_metric_without_mixing_units(tmp_path: Path) -> None:
    path = tmp_path / "long_multi.tsv"
    pd.DataFrame(
        {
            "sample": ["S1", "S1", "S2", "S2"],
            "Genome": ["bin1", "bin2", "bin1", "bin2"],
            "metric": ["TPM", "TPM", "Mean", "Mean"],
            "value": [10.0, 20.0, 0.1, 0.2],
        }
    ).to_csv(path, sep="\t", index=False)

    selected = read_coverm(path, method="tpm")

    assert selected.shape == (1, 2)
    assert selected.X.loc["S1"].tolist() == [10.0, 20.0]
    with pytest.raises(ParserError, match="no long-format CoverM rows matched"):
        read_coverm(path, method="rpkm")


def test_read_coverm_long_rejects_ambiguous_or_duplicate_values(tmp_path: Path) -> None:
    ambiguous = tmp_path / "ambiguous.tsv"
    pd.DataFrame({"sample": ["S1"], "Genome": ["bin1"], "TPM": [10.0], "Mean": [0.1]}).to_csv(
        ambiguous, sep="\t", index=False
    )
    selected = read_coverm(ambiguous, method="tpm")
    assert selected.X.loc["S1", "bin1"] == 10.0
    with pytest.raises(ParserError, match="multiple value metrics"):
        read_coverm(ambiguous, method="rpkm")

    duplicate = tmp_path / "duplicate_long.tsv"
    pd.DataFrame({"sample": ["S1", "S1"], "Genome": ["bin1", "bin1"], "TPM": [10.0, 12.0]}).to_csv(
        duplicate, sep="\t", index=False
    )
    assert read_coverm(duplicate).X.loc["S1", "bin1"] == 22.0
    with pytest.raises(ParserError, match="duplicate sample-feature"):
        read_coverm(duplicate, method="tpm")
    assert read_coverm(duplicate, method="tpm", duplicate_policy="sum").X.loc["S1", "bin1"] == 22.0


def test_read_coverm_long_legacy_priority_and_units(tmp_path: Path) -> None:
    path = tmp_path / "long_priority.tsv"
    pd.DataFrame(
        {
            "sample": ["S1", "S1"],
            "Genome": ["bin1", "bin1"],
            "TPM": [10.0, 12.0],
            "Relative Abundance (%)": [1.5, 1.8],
        }
    ).to_csv(path, sep="\t", index=False)
    legacy = read_coverm(path)
    assert legacy.X.loc["S1", "bin1"] == 3.3
    assert legacy.uns["thetaspec_measurement"]["unit"] == "percent"

    generic = tmp_path / "long_generic.tsv"
    pd.DataFrame({"sample": ["S1"], "Genome": ["bin1"], "metric": ["TPM"], "value": [10.0]}).to_csv(
        generic, sep="\t", index=False
    )
    assert read_coverm(generic, method="tpm").uns["thetaspec_measurement"]["unit"] == "TPM"


def test_read_coverm_chunked_rejects_ambiguous_or_duplicate_input(tmp_path: Path) -> None:
    long_path = tmp_path / "long.tsv"
    pd.DataFrame({"sample": ["S1"], "Genome": ["bin1"], "TPM": [1.0]}).to_csv(
        long_path, sep="\t", index=False
    )
    with pytest.raises(ValidationError, match="only supports wide"):
        list(read_coverm_chunked(long_path))

    duplicate_path = tmp_path / "duplicate.tsv"
    pd.DataFrame({"Genome": ["bin1", "bin2", "bin1"], "S1": [1.0, 2.0, 3.0]}).to_csv(
        duplicate_path, sep="\t", index=False
    )
    with pytest.raises(ParserError, match="across chunks"):
        list(read_coverm_chunked(duplicate_path, chunksize=2, method="missing"))
