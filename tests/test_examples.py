"""Smoke and output-contract tests for the shipped example scripts.

These guards catch example rot: the case-study scripts are documentation
that happens to be executable, and nothing else in the suite imports them.
Every script must parse, expose its CLI, and exit zero on ``--help``. The MAG
downstream tour also has an output-level contract: its exported tables must
share a quality-filtered MAG universe and remain joinable on MAG identifiers.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv

REPO = Path(__file__).resolve().parents[1]

#: Per-task workflow chains, executable documentation over the curated task
#: namespaces. Each must run end-to-end on the shipped fixtures.
WORKFLOW_EXAMPLES = (
    "examples/taxonomy.py",
    "examples/arg.py",
    "examples/plasmid.py",
    "examples/strain.py",
    "examples/enzyme.py",
    "examples/mag.py",
)


def test_example_scripts_help_exits_zero() -> None:
    for relative in WORKFLOW_EXAMPLES:
        script = REPO / relative
        result = subprocess.run(
            [sys.executable, str(script), "--help"],
            capture_output=True,
            text=True,
            timeout=120,
            cwd=REPO,
        )
        assert result.returncode == 0, (
            f"{relative} --help exited {result.returncode}:\n{result.stderr}"
        )
        assert "usage:" in result.stdout, f"{relative} --help printed no usage"


@pytest.mark.parametrize("relative", WORKFLOW_EXAMPLES)
def test_workflow_examples_run_end_to_end(relative: str, tmp_path: Path) -> None:
    """The per-task chains actually run: zero exit and non-empty output."""
    result = subprocess.run(
        [sys.executable, str(REPO / relative), "--output-dir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=180,
        cwd=REPO,
    )
    assert result.returncode == 0, f"{relative} exited {result.returncode}:\n{result.stderr}"
    produced = [p for p in tmp_path.iterdir() if p.stat().st_size > 0]
    assert produced, f"{relative} wrote nothing to --output-dir"


def test_mag_example_uses_coherent_fixture_universe(tmp_path: Path) -> None:
    """The MAG tour exports quality-filtered, thresholded, joinable tables."""
    result = subprocess.run(
        [sys.executable, str(REPO / "examples" / "mag.py"), "--output-dir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=180,
        cwd=REPO,
    )
    assert result.returncode == 0, result.stderr
    assert "synthetic MAG example" in result.stdout
    assert "not an end-to-end MuThetaData project" in result.stdout
    assert "quality score >= 50" in result.stdout
    assert "ANI >= 98.00%" in result.stdout
    assert "AF >= 0.80" in result.stdout

    fixture = tv.datasets.mag_tutorial()
    fixture_quality = fixture.mag_quality
    fixture_coverm = fixture.coverm_wide
    fixture_ani = fixture.ani
    fixture_bakta = fixture.bakta

    expected_mags = [f"MAG{i:02d}" for i in range(1, 7)]
    assert fixture_quality["Name"].tolist() == expected_mags
    assert fixture_coverm["Genome"].tolist() == expected_mags
    assert fixture_ani["query"].tolist() == expected_mags
    assert fixture_bakta["bin"].drop_duplicates().tolist() == expected_mags

    min_quality_score = 50.0
    quality_scores = fixture_quality["Completeness"] - 5.0 * fixture_quality["Contamination"]
    retained_mags = fixture_quality.loc[quality_scores >= min_quality_score, "Name"].tolist()
    excluded_mags = fixture_quality.loc[quality_scores < min_quality_score, "Name"].tolist()
    assert retained_mags == ["MAG01", "MAG02", "MAG03", "MAG06"]
    assert excluded_mags == ["MAG04", "MAG05"]

    quality = pd.read_csv(tmp_path / "mag_quality_filtered.tsv", sep="\t")
    abundance = pd.read_csv(tmp_path / "coverm_retained_mag_percent.tsv", sep="\t", index_col=0)
    bakta = pd.read_csv(tmp_path / "bakta_retained_mag_feature_counts.tsv", sep="\t", index_col=0)
    ani_hits = pd.read_csv(tmp_path / "ani_af_screen_hits.tsv", sep="\t")

    assert quality["genome"].tolist() == retained_mags
    assert quality["quality_score"].tolist() == pytest.approx(
        quality_scores.loc[quality_scores >= min_quality_score].tolist()
    )

    sample_columns = fixture_coverm.columns[1:]
    sample_ids = [column.removesuffix(" TPM") for column in sample_columns]
    assert abundance.index.tolist() == sample_ids
    assert abundance.columns.tolist() == retained_mags
    assert abundance.shape == (8, 4)
    assert abundance.sum(axis=1).tolist() == pytest.approx([100.0] * len(sample_ids), abs=1e-8)

    raw_abundance = fixture_coverm.set_index("Genome").loc[retained_mags, sample_columns].T
    raw_abundance.index = sample_ids
    expected_abundance = raw_abundance.div(raw_abundance.sum(axis=1), axis=0).mul(100)
    pd.testing.assert_frame_equal(
        abundance,
        expected_abundance,
        check_names=False,
        check_dtype=False,
        atol=1e-8,
        rtol=0,
    )

    min_ani = 98.0
    min_af = 0.8
    retained_ani = fixture_ani.loc[fixture_ani["query"].isin(retained_mags)].copy()
    retained_ani["af"] = retained_ani["matches"] / retained_ani["fragments"]
    expected_ani_hits = retained_ani.loc[
        (retained_ani["ani"] >= min_ani) & (retained_ani["af"] >= min_af)
    ].reset_index(drop=True)
    pd.testing.assert_frame_equal(ani_hits, expected_ani_hits, check_dtype=False)
    assert ani_hits["query"].tolist() == ["MAG01", "MAG06"]
    assert (ani_hits["ani"] >= min_ani).all()
    assert (ani_hits["af"] >= min_af).all()

    assert bakta.index.tolist() == retained_mags
    expected_bakta = pd.crosstab(fixture_bakta["bin"], fixture_bakta["type"]).reindex(retained_mags)
    pd.testing.assert_frame_equal(bakta, expected_bakta, check_names=False, check_dtype=False)

    output_mags = {
        "quality": quality["genome"],
        "abundance": abundance.columns,
        "bakta": bakta.index,
        "ani_af": ani_hits["query"],
    }
    for table, mags in output_mags.items():
        assert set(excluded_mags).isdisjoint(mags), f"{table} contains excluded MAGs"

    quality_keys = quality[["genome"]].rename(columns={"genome": "mag"})
    assert quality_keys["mag"].is_unique
    exported_keys = {
        "abundance": abundance.columns.to_series(name="mag").to_frame(),
        "bakta": bakta.rename_axis("mag").reset_index()[["mag"]],
        "ani_af": ani_hits[["query"]].rename(columns={"query": "mag"}),
    }
    for table, keys in exported_keys.items():
        joined = quality_keys.merge(
            keys,
            on="mag",
            how="outer",
            indicator=True,
            validate="one_to_one",
        )
        assert not joined["_merge"].eq("right_only").any(), f"{table} has orphan MAG keys"


def test_mag_example_uses_installable_fixture_source() -> None:
    source = (REPO / "examples" / "mag.py").read_text(encoding="utf-8")
    assert "tv.datasets.mag_tutorial()" in source
    assert 'ROOT / "docs"' not in source
    assert "docs/tutorials/data/mag" not in source


def test_internal_scenario_scripts_are_developer_only() -> None:
    for name in ("tutorial_smoke.py", "s2_relational_project.py", "s3_core_analysis.py"):
        assert not (REPO / "examples" / name).exists()
        assert (REPO / "examples" / "developer" / name).is_file()


def test_examples_readme_declares_data_and_runtime_contracts() -> None:
    text = (REPO / "examples" / "README.md").read_text(encoding="utf-8")
    header = next(line for line in text.splitlines() if line.startswith("| Script |"))
    for column in ("Requires", "Data", "Runtime", "Output"):
        assert column in header
    assert "**Repository-only:**" in text
    assert "**Package data:**" in text
    assert "**User-supplied:**" in text
    assert "examples/developer/" in text


def test_mag_example_rejects_nonempty_external_output(tmp_path: Path) -> None:
    (tmp_path / "keep.txt").write_text("existing review output", encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(REPO / "examples" / "mag.py"), "--output-dir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=120,
        cwd=REPO,
    )
    assert result.returncode != 0
    assert "external output directory must be empty" in result.stderr
    assert (tmp_path / "keep.txt").read_text(encoding="utf-8") == "existing review output"
