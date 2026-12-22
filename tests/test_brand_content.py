"""Public ThetaVerse content must not carry reference-site or framework brands."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
TEXT_SUFFIXES = {
    ".py",
    ".md",
    ".rst",
    ".ipynb",
    ".html",
    ".css",
    ".js",
    ".json",
    ".yaml",
    ".yml",
    ".toml",
    ".cff",
    ".txt",
    ".svg",
    ".tsv",
    ".csv",
    ".sh",
    ".bat",
    ".ps1",
    ".ini",
    ".cfg",
    ".bib",
    ".tex",
    ".lock",
}
EXCLUDED_PARTS = {
    ".git",
    ".mimosa",
    ".build",
    ".pytest_cache",
    ".mypy_cache",
    ".ruff_cache",
    "__pycache__",
    ".ipynb_checkpoints",
    "dist",
    "_build",
    "output",
}
REFERENCE_BRAND = re.compile(
    r"qiime\s*2|qiime2|omicverse|moshpit|astrowind|tailwind(?:\s*css)?|"
    r"onwidget|\brachis\b|\bastro\b|scanpy|deepinv|thetaverse[- ]harness",
    re.IGNORECASE,
)
BRAND_EXCEPTIONS = {
    REPO / "README.md",
    REPO / "docs" / "_static" / "capabilities" / "moshpit-comparison.csv",
    REPO / "docs" / "_static" / "capabilities" / "moshpit-comparison.json",
}


def _public_text_files():
    for path in REPO.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        if any(part in EXCLUDED_PARTS for part in path.parts):
            continue
        if path == REPO / "tests" / "test_brand_content.py" or path in BRAND_EXCEPTIONS:
            continue
        yield path


@pytest.mark.parametrize(
    "path", sorted(_public_text_files()), ids=lambda p: p.relative_to(REPO).as_posix()
)
def test_reference_brands_are_absent(path: Path) -> None:
    text = path.read_text(encoding="utf-8", errors="ignore")
    assert not REFERENCE_BRAND.search(text), f"reference brand remains in {path.relative_to(REPO)}"


def test_public_paths_have_no_reference_brands() -> None:
    for path in REPO.rglob("*"):
        relative = path.relative_to(REPO)
        if any(part in EXCLUDED_PARTS for part in relative.parts):
            continue
        if path in BRAND_EXCEPTIONS:
            continue
        assert not REFERENCE_BRAND.search(relative.as_posix()), (
            f"reference brand remains in path {relative}"
        )
