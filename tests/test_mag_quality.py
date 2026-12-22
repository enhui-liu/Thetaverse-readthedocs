from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core import ValidationError
from thetaverse.mag import read_mimag_quality, summarize_mag_quality, summarize_mimag_quality


def _quality() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Name": ["a", "b", "c"],
            "Completeness": [95.0, 70.0, 40.0],
            "Contamination": [2.0, 6.0, 12.0],
            "Genome size": [2_000_000, 1_500_000, 900_000],
        }
    )


def test_summarize_mag_quality_normalizes_aliases_and_records_screen() -> None:
    result = summarize_mag_quality(_quality())

    assert result["genome"].tolist() == ["a", "b", "c"]
    assert result["quality_tier"].tolist() == [
        "high-screen",
        "medium-screen",
        "low-screen",
    ]
    assert result["passes_high_screen"].tolist() == [True, False, False]
    assert result["quality_score"].tolist() == pytest.approx([85.0, 40.0, -20.0])
    assert result.attrs["thetaverse_mag_quality"]["tier_counts"] == {
        "high-screen": 1,
        "medium-screen": 1,
        "low-screen": 1,
    }
    assert "not a full MIMAG" in result.attrs["thetaverse_mag_quality"]["interpretation"]


@pytest.mark.parametrize("column", ["Name", "Completeness", "Contamination"])
def test_summarize_mag_quality_rejects_missing_required_columns(column: str) -> None:
    table = _quality().drop(columns=column)
    with pytest.raises(ValidationError, match="missing"):
        summarize_mag_quality(table)


def test_summarize_mag_quality_rejects_duplicates_and_invalid_thresholds() -> None:
    table = _quality()
    table.loc[1, "Name"] = "a"
    with pytest.raises(ValidationError, match="unique"):
        summarize_mag_quality(table)
    with pytest.raises(ValidationError, match="high_completeness"):
        summarize_mag_quality(_quality(), high_completeness=40, medium_completeness=50)
    with pytest.raises(ValidationError, match="high_contamination"):
        summarize_mag_quality(_quality(), high_contamination=11, medium_contamination=10)


def test_summarize_mag_quality_accepts_missing_genome_size() -> None:
    result = summarize_mag_quality(_quality().drop(columns="Genome size"))
    assert result["genome_size"].isna().all()


def test_summarize_mag_quality_rejects_non_numeric_genome_size() -> None:
    table = _quality()
    table["Genome size"] = table["Genome size"].astype(object)
    table.loc[0, "Genome size"] = "unknown"
    with pytest.raises(ValidationError, match="must be numeric"):
        summarize_mag_quality(table)


def _mimag_quality() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "genome": ["hq", "medium", "missing"],
            "completeness": [95.0, 70.0, 95.0],
            "contamination": [2.0, 6.0, 4.0],
            "rrna_5s": [True, True, True],
            "rrna_16s": [True, True, pd.NA],
            "rrna_23s": [True, True, True],
            "trna_count": [22, 18, 20],
            "strain_heterogeneity": [4.0, 5.0, 5.0],
        }
    )


def test_summarize_mimag_quality_requires_explicit_marker_evidence() -> None:
    result = summarize_mimag_quality(_mimag_quality())

    assert result["mimag_high_evidence"].tolist() == [True, False, False]
    assert result["mimag_high_status"].tolist() == ["pass", "fail", "insufficient_evidence"]
    assert result["mimag_quality_tier"].tolist() == [
        "high-quality-evidence",
        "medium-screen",
        "medium-screen",
    ]
    metadata = result.attrs["thetaverse_mimag_quality"]
    assert metadata["thresholds"]["min_trna_count"] == 18
    assert metadata["tier_counts"]["high-quality-evidence"] == 1
    assert "not a complete MIMAG certification" in metadata["interpretation"]


def test_summarize_mimag_quality_file_style_table_without_markers_is_explicitly_incomplete() -> (
    None
):
    result = summarize_mimag_quality(_quality())
    assert not result["mimag_high_evidence"].any()
    assert set(result["mimag_high_status"]) == {"insufficient_evidence"}


def test_summarize_mimag_quality_path_preserves_markers(tmp_path: Path) -> None:
    path = tmp_path / "quality_with_markers.tsv"
    _mimag_quality().to_csv(path, sep="\t", index=False)
    result = summarize_mimag_quality(path)
    assert result["mimag_high_evidence"].tolist() == [True, False, False]
    assert result["mimag_high_status"].tolist() == ["pass", "fail", "insufficient_evidence"]


def test_read_mimag_quality_explicit_marker_mapping_and_missing_column(tmp_path: Path) -> None:
    path = tmp_path / "quality_custom_markers.tsv"
    frame = _mimag_quality().rename(columns={"rrna_5s": "five_s"})
    frame.to_csv(path, sep="\t", index=False)
    result = read_mimag_quality(path, rrna_5s_col="five_s")
    assert result["rrna_5s"].tolist() == [True, True, True]
    with pytest.raises(ValidationError, match="explicit marker column"):
        read_mimag_quality(path, rrna_5s_col="missing")


def test_read_mimag_quality_rejects_bin_stats_ext(tmp_path: Path) -> None:
    path = tmp_path / "bin_stats_ext.tsv"
    path.write_text("binA\t{'Completeness': 90.0, 'Contamination': 2.0}\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="tabular marker report"):
        read_mimag_quality(path)


def test_summarize_mimag_quality_rejects_fractional_trna_count() -> None:
    table = _mimag_quality()
    table["trna_count"] = table["trna_count"].astype(float)
    table.loc[0, "trna_count"] = 18.5
    with pytest.raises(ValidationError, match="integers"):
        summarize_mimag_quality(table)


def test_summarize_mimag_quality_rejects_ambiguous_marker_values() -> None:
    table = _mimag_quality()
    table["rrna_5s"] = table["rrna_5s"].astype(object)
    table.loc[0, "rrna_5s"] = "maybe"
    with pytest.raises(ValidationError, match="explicit yes/no"):
        summarize_mimag_quality(table)


def test_summarize_mimag_quality_rejects_negative_marker_counts() -> None:
    table = _mimag_quality()
    table.loc[0, "trna_count"] = -1
    with pytest.raises(ValidationError, match="non-negative"):
        summarize_mimag_quality(table)
