"""Unit tests for the pure table transforms in ``thetaverse.mag`` / ``thetaverse.diversity``.

These drive ``thetaverse.mag`` and ``thetaverse.diversity`` functions with fixed
small tables — no external binaries, no mocks of the unit under test.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from thetaverse.core.exceptions import ValidationError
from thetaverse.mag import (
    aggregate_tpm_by_key,
    assign_shared_unique_genomes,
    filter_mags_by_quality,
    screen_ani_hits,
    tag_contig_ids,
)
from thetaverse.mag._expression_summary import match_transport_annotations
from thetaverse.mag._mag import quality_score
from thetaverse.network import cooccurrence_network

REPO = Path(__file__).resolve().parents[1]
TRANSPORT_DB = REPO / "Pipeline" / "database" / "transport_system.txt"


def test_quality_score_formula() -> None:
    assert quality_score(100.0, 2.0) == pytest.approx(90.0)
    assert quality_score(50.0, 0.0) == pytest.approx(50.0)


def test_filter_mags_by_quality_threshold() -> None:
    frame = pd.DataFrame(
        {
            "Name": ["a", "b", "c"],
            "Completeness": [95.0, 40.0, 80.0],
            "Contamination": [1.0, 10.0, 5.0],
        }
    )
    # scores: 90, -10, 55
    kept = filter_mags_by_quality(frame, min_score=50.0)
    assert set(kept["genome"]) == {"a", "c"}
    assert kept.loc[kept["genome"] == "a", "quality_score"].iloc[0] == pytest.approx(90.0)


def test_screen_ani_hits_thresholds() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1", "q2", "q3", "q4"],
            "reference": ["r1", "r2", "r3", "r4"],
            "ani": [99.0, 97.0, 98.5, 98.5],
            "matches": [900, 900, 500, 900],
            "fragments": [1000, 1000, 1000, 1000],
            "gene_frac": [0.9, 0.9, 0.5, 0.2],
        }
    )
    hits = screen_ani_hits(frame, min_ani=98.0, min_af=0.8, min_gene_frac=0.3)
    # q1 pass; q2 fail ani; q3 fail af (0.5); q4 fail gene fraction (0.2)
    assert list(hits["query"]) == ["q1"]


def test_screen_ani_hits_does_not_infer_gene_fraction() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1"],
            "reference": ["r1"],
            "ani": [99.0],
            "matches": [900],
            "fragments": [1000],
        }
    )
    hits = screen_ani_hits(frame)
    assert list(hits["query"]) == ["q1"]
    assert "gene_frac" not in hits.columns
    with pytest.raises(ValidationError, match="explicit gene_frac"):
        screen_ani_hits(frame, min_gene_frac=0.3)


def test_screen_ani_hits_gene_fraction_is_opt_in() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1"],
            "reference": ["r1"],
            "ani": [99.0],
            "af": [0.9],
            "gene_frac": [0.1],
        }
    )
    assert list(screen_ani_hits(frame)["query"]) == ["q1"]
    assert screen_ani_hits(frame, min_gene_frac=0.3).empty


@pytest.mark.parametrize("missing_gene_frac", [None, np.nan, pd.NA])
@pytest.mark.parametrize("min_gene_frac", [0.0, 0.3])
def test_screen_ani_hits_missing_gene_fraction_fails_closed(
    missing_gene_frac, min_gene_frac: float
) -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1", "q2"],
            "reference": ["r1", "r2"],
            "ani": [99.0, 97.0],
            "af": [0.95, 0.95],
            "gene_frac": [0.9, missing_gene_frac],
        }
    )
    with pytest.raises(ValidationError, match="gene_frac evidence for every row"):
        screen_ani_hits(frame, min_ani=98.0, min_af=0.8, min_gene_frac=min_gene_frac)


def test_screen_ani_hits_explicit_zero_gene_fraction_is_valid_negative() -> None:
    frame = pd.DataFrame(
        {
            "query": ["zero", "below", "at_threshold", "above"],
            "reference": ["r1", "r2", "r3", "r4"],
            "ani": [99.0, 99.0, 99.0, 99.0],
            "af": [0.95, 0.95, 0.95, 0.95],
            "gene_frac": [0.0, 0.29, 0.3, 0.9],
        }
    )
    hits = screen_ani_hits(frame, min_ani=98.0, min_af=0.8, min_gene_frac=0.3)
    assert hits["query"].tolist() == ["at_threshold", "above"]


def test_assign_shared_unique_genomes_warns_and_delegates() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1", "q2"],
            "reference": ["r1", "r2"],
            "ani": [99.0, 99.0],
            "af": [0.9, 0.9],
            "gene_frac": [0.9, 0.1],
        }
    )
    with pytest.warns(
        DeprecationWarning,
        match="assign_shared_unique_genomes.*deprecated.*screen_ani_hits",
    ):
        hits = assign_shared_unique_genomes(frame, min_gene_frac=0.3)
    pd.testing.assert_frame_equal(hits, screen_ani_hits(frame, min_gene_frac=0.3))


def test_assign_shared_unique_genomes_preserves_legacy_defaults() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1", "q2"],
            "reference": ["r1", "r2"],
            "ani": [99.0, 97.0],
            "matches": [900, 900],
            "fragments": [1000, 1000],
        }
    )
    with pytest.warns(FutureWarning, match="future release"):
        hits = assign_shared_unique_genomes(frame)
    assert hits["query"].tolist() == ["q1"]
    assert hits["gene_frac"].tolist() == [0.9]

    headerless = pd.DataFrame([["q1", "r1", 99.0, 900, 1000]])
    with pytest.warns(FutureWarning):
        legacy = assign_shared_unique_genomes(headerless)
    assert legacy["query"].tolist() == ["q1"]


def test_tag_contig_ids(tmp_path: Path) -> None:
    fa = tmp_path / "MAG1.fa"
    fa.write_text(">old_header\nACGT\n>another\nTTAA\n", encoding="utf-8")
    updated = tag_contig_ids(tmp_path, pattern="*.fa")
    assert updated == [fa]
    text = fa.read_text(encoding="utf-8")
    assert ">MAG1_1\n" in text
    assert ">MAG1_2\n" in text
    assert "old_header" not in text


def test_match_transport_annotations_filters() -> None:
    if not TRANSPORT_DB.is_file():
        pytest.skip("Pipeline transport_system.txt not present")
    # first KO from DB
    first = TRANSPORT_DB.read_text(encoding="utf-8").splitlines()[0].split("\t")[0]
    kegg = pd.DataFrame(
        [
            {
                "qseqid": "g1",
                "pident": 55.0,
                "qcovhsp": 90.0,
                "evalue": 1e-10,
                "ko": first,
            },
            {
                "qseqid": "g2",
                "pident": 20.0,  # fail pident
                "qcovhsp": 90.0,
                "evalue": 1e-10,
                "ko": first,
            },
            {
                "qseqid": "g3",
                "pident": 90.0,
                "qcovhsp": 90.0,
                "evalue": 1e-10,
                "ko": "K_NOT_IN_DB",
            },
        ]
    )
    hits = match_transport_annotations(kegg, TRANSPORT_DB)
    assert list(hits["qseqid"]) == ["g1"]
    assert hits.iloc[0]["ko"] == first
    assert "system" in hits.columns


def test_aggregate_tpm_by_key_sums() -> None:
    gene_tpm = pd.DataFrame(
        {"s1": [1.0, 2.0, 3.0], "s2": [4.0, 5.0, 6.0]},
        index=["g1", "g2", "g3"],
    )
    mapping = {"g1": "K1", "g2": "K1", "g3": "K2"}
    out = aggregate_tpm_by_key(gene_tpm, mapping, key_name="ko")
    assert out.loc["K1", "s1"] == pytest.approx(3.0)
    assert out.loc["K1", "s2"] == pytest.approx(9.0)
    assert out.loc["K2", "s1"] == pytest.approx(3.0)


def test_cooccurrence_network_structure() -> None:
    rng = np.random.default_rng(0)
    # 4 features × 8 samples with two correlated pairs
    x = rng.random(8)
    y = x + rng.normal(0, 0.01, size=8)
    z = rng.random(8)
    w = z + rng.normal(0, 0.01, size=8)
    abund = pd.DataFrame(
        [x, y, z, w],
        index=["g1", "g2", "g3", "g4"],
        columns=[f"s{i}" for i in range(8)],
    )
    tax = {
        "g1": {"p": "P1"},
        "g2": {"p": "P1"},
        "g3": {"p": "P2"},
        "g4": {"p": "P2"},
    }
    # use genome-level network (no collapse) for edge existence
    net = cooccurrence_network(abund, None, corr_threshold=0.5, p_threshold=0.5)
    assert net["collapsed"].shape[0] == 4
    assert "edges" in net and "roles" in net
    assert set(net["roles"]["node"]) == {"g1", "g2", "g3", "g4"}

    # phylum collapse merges pairs
    net2 = cooccurrence_network(abund, tax, rank="p", corr_threshold=0.0, p_threshold=1.0)
    assert set(net2["collapsed"].index) == {"P1", "P2"}
