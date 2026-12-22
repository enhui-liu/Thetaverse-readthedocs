"""Regression tests for the ecosystem example-count loader."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
MODULE_PATH = REPO / "docs" / "tutorials" / "ecosystem" / "example_data.py"
SPEC = importlib.util.spec_from_file_location("tvs_example_data", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
EXAMPLE_DATA = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EXAMPLE_DATA)


def test_example_counts_align_by_sample_id_not_position() -> None:
    counts, metadata = EXAMPLE_DATA.load_example_counts()
    assert counts.index.tolist() == metadata.index.tolist()
    assert counts.index.tolist()[:7] == ["H1", "H2", "H3", "H4", "H5", "H6", "E1"]
    assert counts.loc["H1", "Candidatus_Korarchaeum"] == 5
    assert counts.loc["C1", "Candidatus_Korarchaeum"] == 0
    assert counts.shape == (18, 132)


def test_example_loader_rejects_duplicate_genus_rows(tmp_path: Path) -> None:
    source = MODULE_PATH.with_name("data") / "cancer_tax_count.txt"
    target = tmp_path / source.name
    lines = source.read_text(encoding="utf-8").splitlines()
    genus_line = next(line for line in lines[1:] if "|g__" in line)
    target.write_text(
        "\n".join([lines[0], genus_line, genus_line, *lines[1:]]) + "\n", encoding="utf-8"
    )
    (tmp_path / "cancer_metadata.txt").write_text(
        (MODULE_PATH.with_name("data") / "cancer_metadata.txt").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="duplicate genus"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def test_example_loader_rejects_non_integer_counts(tmp_path: Path) -> None:
    source = MODULE_PATH.with_name("data") / "cancer_tax_count.txt"
    lines = source.read_text(encoding="utf-8").splitlines()
    genus_index = next(index for index, line in enumerate(lines[1:], start=1) if "|g__" in line)
    parts = lines[genus_index].split("\t")
    parts[1] = "1.5"
    lines[genus_index] = "\t".join(parts)
    (tmp_path / source.name).write_text("\n".join(lines) + "\n", encoding="utf-8")
    (tmp_path / "cancer_metadata.txt").write_text(
        (MODULE_PATH.with_name("data") / "cancer_metadata.txt").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="non-integer"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def test_example_loader_rejects_sample_mismatch(tmp_path: Path) -> None:
    source = MODULE_PATH.with_name("data") / "cancer_tax_count.txt"
    (tmp_path / source.name).write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
    metadata = (MODULE_PATH.with_name("data") / "cancer_metadata.txt").read_text(encoding="utf-8")
    (tmp_path / "cancer_metadata.txt").write_text(
        metadata.replace("H1\t", "HX\t", 1), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="sample mismatch"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def _copy_example(tmp_path: Path) -> tuple[Path, Path]:
    source = MODULE_PATH.with_name("data")
    count_path = tmp_path / "cancer_tax_count.txt"
    metadata_path = tmp_path / "cancer_metadata.txt"
    count_path.write_text((source / count_path.name).read_text(encoding="utf-8"), encoding="utf-8")
    metadata_path.write_text(
        (source / metadata_path.name).read_text(encoding="utf-8"), encoding="utf-8"
    )
    return count_path, metadata_path


def test_example_loader_rejects_negative_counts(tmp_path: Path) -> None:
    count_path, _ = _copy_example(tmp_path)
    lines = count_path.read_text(encoding="utf-8").splitlines()
    index = next(index for index, line in enumerate(lines[1:], start=1) if "|g__" in line)
    parts = lines[index].split("\t")
    parts[1] = "-1"
    lines[index] = "\t".join(parts)
    count_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="negative"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def test_example_loader_rejects_blank_metadata_values(tmp_path: Path) -> None:
    _, metadata_path = _copy_example(tmp_path)
    metadata_path.write_text(
        metadata_path.read_text(encoding="utf-8").replace("H1\tHealthy", "H1\t", 1),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="nonempty"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def test_example_loader_requires_metadata_schema(tmp_path: Path) -> None:
    _, metadata_path = _copy_example(tmp_path)
    metadata_path.write_text("SampleID\tCondition\nH1\tHealthy\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SampleID and Group"):
        EXAMPLE_DATA.load_example_counts(tmp_path)


def test_example_loader_documents_all_zero_genus_filtering() -> None:
    counts, _ = EXAMPLE_DATA.load_example_counts()
    assert (counts.sum(axis=0) > 0).all()
    assert "all-zero genus rows" in EXAMPLE_DATA.load_example_counts.__doc__
