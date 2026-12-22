"""Post-MAG IO contracts + CoverM wide tables + registry alignment.

Tests drive the shipped ``thetaverse.mag`` API on tiny fixtures under
``tests/data/mag_io/``; the column contracts and reader registry stay in
``thetaverse.io``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from thetaverse import io as tio
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.enzyme._kegg import read_kegg_hits, read_kegg_hits_chunked
from thetaverse.mag import (
    aggregate_tpm_by_key,
    filter_mags_by_quality,
    read_ani_table,
    read_coverm,
    read_gene_tpm,
    read_mag_assignments,
    read_mag_quality,
    screen_ani_hits,
)
from thetaverse.mag._expression_summary import match_transport_annotations
from thetaverse.mag._mags import (
    read_ani_table_chunked,
    read_gene_tpm_chunked,
    read_mag_assignments_chunked,
    read_mag_quality_chunked,
)
from thetaverse.mag._profiling import (
    looks_like_coverm_metric_columns,
    parse_coverm_wide_columns,
)

FIXT = Path(__file__).resolve().parent / "data" / "mag_io"


def test_read_mag_quality_and_filter() -> None:
    q = read_mag_quality(FIXT / "mag_quality.tsv")
    assert list(q.columns) == list(tio.QUALITY_COLUMNS)
    assert set(q["genome"]) == {"MAG1", "MAG2", "MAG3"}
    kept = filter_mags_by_quality(q, min_score=50.0, genome_col="genome")
    assert set(kept["genome"]) == {"MAG1", "MAG2"}


def test_read_mag_quality_chunked_reconstructs_contract() -> None:
    chunks = list(read_mag_quality_chunked(FIXT / "mag_quality.tsv", chunksize=2))
    assert [len(chunk) for chunk in chunks] == [2, 1]
    rebuilt = pd.concat(chunks, ignore_index=True)
    expected = read_mag_quality(FIXT / "mag_quality.tsv")
    pd.testing.assert_frame_equal(rebuilt, expected, check_dtype=False)
    assert chunks[0].attrs["chunksize"] == 2


def test_read_mag_quality_checkm_bin_stats_ext(tmp_path: Path) -> None:
    """CheckM storage bin_stats_ext.tsv (name + Python dict column)."""
    path = tmp_path / "bin_stats_ext.tsv"
    path.write_text(
        "binA\t{'Completeness': 90.0, 'Contamination': 2.0, 'Genome size': 1000}\n"
        "binB\t{'Completeness': 40.0, 'Contamination': 10.0, 'Genome size': 500}\n",
        encoding="utf-8",
    )
    q = read_mag_quality(path)
    assert list(q.columns) == list(tio.QUALITY_COLUMNS)
    assert set(q["genome"]) == {"binA", "binB"}
    assert q.loc[q["genome"] == "binA", "completeness"].iloc[0] == pytest.approx(90.0)
    kept = filter_mags_by_quality(q, min_score=50.0, genome_col="genome")
    assert list(kept["genome"]) == ["binA"]


def test_read_ani_and_screen_ani_hits() -> None:
    ani = read_ani_table(FIXT / "ani.tsv")
    assert list(ani.columns) == list(tio.ANI_COLUMNS)
    hits = screen_ani_hits(ani, min_ani=98.0, min_af=0.8)
    # MAG1 pass; MAG2 fail ani; MAG3 fail af (0.5)
    assert list(hits["query"]) == ["MAG1"]


def test_read_ani_table_chunked_supports_headered_and_headerless(tmp_path: Path) -> None:
    chunks = list(read_ani_table_chunked(FIXT / "ani.tsv", chunksize=2))
    assert [len(chunk) for chunk in chunks] == [2, 1]
    pd.testing.assert_frame_equal(
        pd.concat(chunks, ignore_index=True),
        read_ani_table(FIXT / "ani.tsv"),
        check_dtype=False,
    )
    headerless = tmp_path / "fastani.tsv"
    headerless.write_text("q1\tr1\t99.1\t10\t20\nq2\tr2\t98.2\t9\t20\n", encoding="utf-8")
    rows = pd.concat(list(read_ani_table_chunked(headerless, chunksize=1)), ignore_index=True)
    assert rows["query"].tolist() == ["q1", "q2"]
    assert rows["ani"].tolist() == [99.1, 98.2]


def test_read_ani_table_default_schema_and_headerless_overflow(tmp_path: Path) -> None:
    path = tmp_path / "ani_with_fractions.tsv"
    path.write_text(
        "query\treference\tani\tmatches\tfragments\taf\tgene_frac\n"
        "q1\tr1\t99.0\t18\t20\t0.90\t0.82\n",
        encoding="utf-8",
    )
    assert list(read_ani_table(path).columns) == list(tio.ANI_COLUMNS)

    headerless = tmp_path / "headerless-six.tsv"
    headerless.write_text("q1\tr1\t99.0\t18\t20\t0.9\n", encoding="utf-8")
    with pytest.raises(ParserError, match="more than five columns"):
        read_ani_table(headerless)


def test_read_ani_table_preserves_explicit_af_and_gene_fraction(tmp_path: Path) -> None:
    path = tmp_path / "ani_with_fractions.tsv"
    path.write_text(
        "query\treference\tani\tmatches\tfragments\taf\tgene_frac\n"
        "q1\tr1\t99.0\t18\t20\t0.90\t0.82\n"
        "q2\tr2\t98.5\t17\t20\t0.85\t0.79\n",
        encoding="utf-8",
    )

    whole = read_ani_table(path, include_fractions=True)
    chunked = pd.concat(
        list(read_ani_table_chunked(path, chunksize=1, include_fractions=True)),
        ignore_index=True,
    )

    assert whole["af"].tolist() == pytest.approx([0.90, 0.85])
    assert whole["gene_frac"].tolist() == pytest.approx([0.82, 0.79])
    pd.testing.assert_frame_equal(chunked, whole, check_dtype=False)
    assert screen_ani_hits(whole, min_ani=98.0, min_af=0.8, min_gene_frac=0.8)[
        "query"
    ].tolist() == ["q1"]


def test_read_ani_table_rejects_out_of_range_explicit_fraction(tmp_path: Path) -> None:
    path = tmp_path / "ani_bad_fraction.tsv"
    path.write_text(
        "query\treference\tani\taf\nq1\tr1\t99.0\t1.2\n",
        encoding="utf-8",
    )
    with pytest.raises(ParserError, match="fraction in"):
        read_ani_table(path, include_fractions=True)


def test_quality_readers_share_strict_validation(tmp_path: Path) -> None:
    path = tmp_path / "quality_bad.tsv"
    path.write_text(
        "genome\tcompleteness\tcontamination\nMAG1\t95\t2\nMAG1\t90\t3\n",
        encoding="utf-8",
    )
    with pytest.raises(ParserError, match="duplicate"):
        read_mag_quality(path)
    with pytest.raises(ParserError, match="duplicate"):
        list(read_mag_quality_chunked(path, chunksize=1))


def test_quality_chunked_validation_is_streaming_not_atomic(tmp_path: Path) -> None:
    path = tmp_path / "quality_late_error.tsv"
    path.write_text(
        "genome\tcompleteness\tcontamination\nMAG1\t95\t2\nMAG2\t101\t3\n",
        encoding="utf-8",
    )
    chunks = read_mag_quality_chunked(path, chunksize=1)
    assert next(chunks)["genome"].tolist() == ["MAG1"]
    with pytest.raises(ParserError, match="finite and in"):
        next(chunks)


def test_screen_ani_hits_rejects_invalid_direct_frame() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1"],
            "reference": ["r1"],
            "ani": [99.0],
            "matches": [21],
            "fragments": [20],
            "af": [0.9],
        }
    )
    with pytest.raises(ValidationError, match="matches must not exceed"):
        screen_ani_hits(frame)
    with pytest.raises(ValidationError, match="min_af"):
        screen_ani_hits(frame.drop(columns="matches"), min_af=1.1)


def test_filter_mags_by_quality_rejects_out_of_range_values() -> None:
    frame = pd.DataFrame({"genome": ["MAG1"], "completeness": [101.0], "contamination": [1.0]})
    with pytest.raises(ValidationError, match=r"\[0, 100\]"):
        filter_mags_by_quality(frame)


def test_screen_ani_hits_rejects_conflicting_af_and_counts() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1"],
            "reference": ["r1"],
            "ani": [99.0],
            "matches": [18],
            "fragments": [20],
            "af": [0.5],
        }
    )
    with pytest.raises(ValidationError, match="explicit af must agree"):
        screen_ani_hits(frame)
    frame["matches"] = [18.5]
    with pytest.raises(ValidationError, match="integer counts"):
        screen_ani_hits(frame)


def test_filter_mags_by_quality_rejects_duplicate_genomes() -> None:
    frame = pd.DataFrame(
        {
            "genome": ["MAG1", "MAG1"],
            "completeness": [95.0, 90.0],
            "contamination": [1.0, 2.0],
        }
    )
    with pytest.raises(ValidationError, match="unique"):
        filter_mags_by_quality(frame)


def test_filter_mags_by_quality_path_preserves_columns_and_custom_names(tmp_path: Path) -> None:
    path = tmp_path / "quality_custom.tsv"
    frame = pd.DataFrame(
        {
            "bin": ["MAG1", "MAG2"],
            "comp": [95.0, 40.0],
            "cont": [1.0, 10.0],
            "metadata": ["keep", "drop"],
        }
    )
    frame.to_csv(path, sep="\t", index=False)
    result = filter_mags_by_quality(
        path,
        completeness_col="comp",
        contamination_col="cont",
        genome_col="bin",
    )
    assert result["genome"].tolist() == ["MAG1"]
    assert result["metadata"].tolist() == ["keep"]
    assert result["comp"].tolist() == [95.0]


def test_read_mag_quality_compatibility_mode_warns(tmp_path: Path) -> None:
    path = tmp_path / "quality_legacy.tsv"
    path.write_text("genome\tcompleteness\tcontamination\nMAG1\t101\t1\n", encoding="utf-8")
    with pytest.warns(FutureWarning, match="compatibility mode"):
        legacy = read_mag_quality(path, strict=False)
    assert legacy["completeness"].tolist() == [101.0]


def test_checkm_bin_stats_ext_rejects_malformed_rows(tmp_path: Path) -> None:
    path = tmp_path / "bin_stats_ext.tsv"
    path.write_text(
        "binA\t{'Completeness': 90.0, 'Contamination': 2.0}\nbinB\tnot-a-dict\n",
        encoding="utf-8",
    )
    with pytest.raises(ParserError, match="malformed CheckM"):
        read_mag_quality(path)


def test_read_ani_table_rejects_invalid_counts(tmp_path: Path) -> None:
    path = tmp_path / "ani_bad_counts.tsv"
    path.write_text(
        "query\treference\tani\tmatches\tfragments\nq1\tr1\t99.0\t-1\t20\n",
        encoding="utf-8",
    )
    with pytest.raises(ParserError, match="non-negative"):
        read_ani_table(path)
    path.write_text(
        "query\treference\tani\tmatches\tfragments\nq1\tr1\t99.0\t18.5\t20\n",
        encoding="utf-8",
    )
    with pytest.raises(ParserError, match="integer counts"):
        read_ani_table(path)


def test_screen_ani_hits_rejects_zero_fragments_with_explicit_af() -> None:
    frame = pd.DataFrame(
        {
            "query": ["q1"],
            "reference": ["r1"],
            "ani": [99.0],
            "matches": [0],
            "fragments": [0],
            "af": [0.0],
        }
    )
    with pytest.raises(ValidationError, match="fragments must be positive"):
        screen_ani_hits(frame)


def test_screen_ani_hits_does_not_treat_missing_af_as_no_hit() -> None:
    frame = pd.DataFrame({"query": ["q1"], "reference": ["r1"], "ani": [99.0]})
    with pytest.raises(ValidationError, match="AF evidence"):
        screen_ani_hits(frame)
    assert screen_ani_hits(frame, min_af=0.0)["query"].tolist() == ["q1"]


def test_read_assignments() -> None:
    a = read_mag_assignments(FIXT / "mag_assignments.tsv")
    assert list(a.columns) == list(tio.ASSIGNMENT_COLUMNS)
    assert a.loc[a["mag_id"] == "MAG1", "count"].iloc[0] == 2


def test_read_mag_assignments_chunked_reconstructs_contract() -> None:
    chunks = list(read_mag_assignments_chunked(FIXT / "mag_assignments.tsv", chunksize=1))
    assert [len(chunk) for chunk in chunks] == [1, 1]
    rebuilt = pd.concat(chunks, ignore_index=True)
    expected = read_mag_assignments(FIXT / "mag_assignments.tsv")
    pd.testing.assert_frame_equal(rebuilt, expected, check_dtype=False)


def test_read_gene_tpm_and_rollup() -> None:
    mat = read_gene_tpm(FIXT / "gene_tpm.tsv", as_tdata=False)
    assert isinstance(mat, pd.DataFrame)
    assert mat.index.name == tio.GENE_TPM_INDEX
    assert mat.loc["g1", "s1"] == pytest.approx(1.0)
    ko = aggregate_tpm_by_key(mat, {"g1": "K1", "g2": "K1", "g3": "K2"})
    assert ko.loc["K1", "s1"] == pytest.approx(4.0)


def test_read_gene_tpm_chunked_reconstructs_feature_blocks() -> None:
    chunks = list(read_gene_tpm_chunked(FIXT / "gene_tpm.tsv", chunksize=2))
    assert [chunk.shape for chunk in chunks] == [(2, 2), (2, 1)]
    rebuilt = pd.concat([chunk.X for chunk in chunks], axis=1)
    expected = read_gene_tpm(FIXT / "gene_tpm.tsv")
    assert rebuilt.equals(expected.X)
    assert all(chunk.provenance[-1].operation == "io.read_gene_tpm_chunked" for chunk in chunks)


def test_read_gene_tpm_chunked_rejects_duplicate_or_negative_values(tmp_path: Path) -> None:
    from thetaverse.core import ParserError

    path = tmp_path / "gene_tpm.tsv"
    path.write_text("Gene\ts1\ng1\t1\ng1\t-2\n", encoding="utf-8")
    with pytest.raises(ParserError, match="duplicate gene identifiers"):
        list(read_gene_tpm_chunked(path, chunksize=1))


def test_read_kegg_hits_and_transport() -> None:
    hits = read_kegg_hits(FIXT / "kegg_hits.tsv")
    assert list(hits.columns) == list(tio.KEGG_HIT_COLUMNS)
    tr = match_transport_annotations(hits, FIXT / "transport.tsv")
    assert list(tr["qseqid"]) == ["g1"]
    assert tr.iloc[0]["ko"] == "K02001"


def test_read_kegg_hits_chunked_matches_headered_reader_and_attrs() -> None:
    chunks = list(read_kegg_hits_chunked(FIXT / "kegg_hits.tsv", chunksize=2))
    assert [len(chunk) for chunk in chunks] == [2, 1]
    pd.testing.assert_frame_equal(
        pd.concat(chunks, ignore_index=True),
        read_kegg_hits(FIXT / "kegg_hits.tsv"),
        check_dtype=False,
    )
    assert chunks[0].attrs["chunksize"] == 2


def test_read_kegg_hits_chunked_supports_headerless_diamond(tmp_path: Path) -> None:
    path = tmp_path / "diamond.tsv"
    # qseqid, sseqid, pident, length, qcovhsp, evalue, bitscore, KO
    path.write_text(
        "g1\ts1\t55.0\t100\t90.0\t1e-10\t200\tK00001\ng2\ts2\t80.0\t80\t75.0\t2e-5\t120\tK00002\n",
        encoding="utf-8",
    )
    chunks = list(read_kegg_hits_chunked(path, chunksize=1))
    hits = pd.concat(chunks, ignore_index=True)
    assert hits["qseqid"].tolist() == ["g1", "g2"]
    assert hits["ko"].tolist() == ["K00001", "K00002"]
    assert hits["pident"].tolist() == [55.0, 80.0]

    uppercase = tmp_path / "uppercase.tsv"
    uppercase.write_text(
        "QSEQID\tPIDENT\tQCOVHSP\tEVALUE\tKO\nq3\t91\t88\t1e-20\tK00003\n",
        encoding="utf-8",
    )
    assert read_kegg_hits(uppercase)["ko"].tolist() == ["K00003"]


def test_read_kegg_hits_chunked_rejects_invalid_chunksize() -> None:
    from thetaverse.core.exceptions import ValidationError

    with pytest.raises(ValidationError, match="chunksize must be a positive integer"):
        list(read_kegg_hits_chunked(FIXT / "kegg_hits.tsv", chunksize=0))


def test_coverm_wrong_method_on_multimetric_raises(tmp_path: Path) -> None:
    """method='tpm' on a Relative-Abundance-only multi-metric table must error.

    Must not silently treat 'S1 Relative Abundance (%)' as a sample id.
    """
    from thetaverse.core.exceptions import ParserError

    path = tmp_path / "ra_only.tsv"
    # multi-metric-looking headers, but no TPM columns
    path.write_text(
        "Genome\tS1 Relative Abundance (%)\tS2 Relative Abundance (%)\n"
        "MAG1\t1.5\t2.5\n"
        "MAG2\t3.5\t4.5\n",
        encoding="utf-8",
    )
    assert looks_like_coverm_metric_columns(
        ["S1 Relative Abundance (%)", "S2 Relative Abundance (%)"]
    )
    assert (
        parse_coverm_wide_columns(
            ["S1 Relative Abundance (%)", "S2 Relative Abundance (%)"], method="tpm"
        )
        == {}
    )
    with pytest.raises(ParserError, match="method='tpm'"):
        read_coverm(path, method="tpm")
    # correct method still works
    tdata = read_coverm(path, method="relative_abundance")
    assert set(tdata.obs_names) == {"S1", "S2"}
    assert tdata.X.loc["S1", "MAG1"] == pytest.approx(1.5)


def test_coverm_wide_method_selection() -> None:
    """Wide multi-metric CoverM: method=tpm selects correct sample values."""
    # Construct expected values from the fixture file itself (not magic constants
    # disconnected from input).
    raw = pd.read_csv(FIXT / "coverm_wide.tsv", sep="\t")
    col_map = parse_coverm_wide_columns(list(raw.columns), method="tpm")
    assert set(col_map.values()) == {"S1_clean_R1.fq.gz", "S2_clean_R1.fq.gz"}
    # TPM columns only
    assert all("TPM" in c for c in col_map)

    tdata = read_coverm(FIXT / "coverm_wide.tsv", method="tpm")
    # samples × genomes
    assert set(tdata.obs_names) == {"S1_clean_R1.fq.gz", "S2_clean_R1.fq.gz"}
    assert set(tdata.var_names) == {"MAG1", "MAG2", "MAG3"}
    # values match fixture TPM cells
    assert tdata.X.loc["S1_clean_R1.fq.gz", "MAG1"] == pytest.approx(10.0)
    assert tdata.X.loc["S2_clean_R1.fq.gz", "MAG2"] == pytest.approx(40.0)

    assay_ra = read_coverm(FIXT / "coverm_wide.tsv", method="relative_abundance")
    assert assay_ra.X.loc["S1_clean_R1.fq.gz", "MAG1"] == pytest.approx(1.5)
    assert assay_ra.X.loc["S2_clean_R1.fq.gz", "MAG2"] == pytest.approx(4.5)


def test_registry_project_discoverable_subset_of_public_api() -> None:
    """Every registry name is a known project-discoverable reader with a load path."""
    names = set(tio.list_readers())
    # all registered names must be listed as project-discoverable
    assert names <= set(tio.MTDATA_DISCOVERABLE_READERS)
    for name in tio.MTDATA_DISCOVERABLE_READERS:
        # discoverable names must be registered
        assert name in names, f"discoverable {name} missing from list_readers()"
        spec = tio.get_reader(name)
        assert callable(spec.reader)

    # post-MAG set present
    for name in ("mag_quality", "ani", "mag_assignments", "gene_tpm", "coverm"):
        assert name in names

    # public DataFrame loaders exist for post-MAG contracts
    assert callable(read_mag_quality)
    assert callable(read_ani_table)
    assert callable(read_mag_assignments)
    assert callable(read_gene_tpm)
    assert callable(read_kegg_hits)  # standalone


def test_standalone_readers_documented() -> None:
    assert "kegg_hits" in tio.STANDALONE_READERS
    assert "kegg_hits" not in tio.list_readers()
