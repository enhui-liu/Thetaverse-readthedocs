"""Tests for :mod:`thetaverse.arg._arg` — reconciling ARG calls across tools.

The whole point of :func:`harmonize_arg` is that four tools spelling the same
fact four different ways end up in one column, so the fixtures here reproduce
each tool's *real* output header — ``%IDENTITY`` for ABRicate, ``% Identity to
reference sequence`` for AMRFinderPlus, ``identity`` for DeepARG,
``Best_Identities`` for RGI — and every assertion names the exact value that
must come out the other side. A mapping that silently pointed ``gene_symbol``
at the wrong source column would pass a shape check; it cannot pass these.

The hand-built harmonized table used for :func:`arg_tdata` and
:func:`arg_tool_agreement` is small enough (five hits, three genes, two
samples, three tools) that every count, every tool list and every mean
identity is worked out in the docstring of the test that asserts it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.arg._arg import (
    ARG_TOOLS,
    HARMONIZED_COLUMNS,
    arg_tdata,
    arg_tool_agreement,
    harmonize_arg,
)
from thetaverse.core.exceptions import ValidationError

# --------------------------------------------------------------------------
# Per-tool fixtures, reproducing each tool's documented output columns
# --------------------------------------------------------------------------


@pytest.fixture
def abricate_report() -> pd.DataFrame:
    """One ABRicate hit: blaTEM-1 at 99.5% identity over 100% of the reference."""
    return pd.DataFrame(
        {
            "FILE": ["S1.fna"],
            "SEQUENCE": ["contig_1"],
            "START": ["100"],
            "END": ["960"],
            "STRAND": ["+"],
            "GENE": ["blaTEM-1"],
            "COVERAGE": ["1-861/861"],
            "%COVERAGE": ["100.00"],
            "%IDENTITY": ["99.5"],
            "DATABASE": ["ncbi"],
            "ACCESSION": ["NG_050145.1"],
            "PRODUCT": ["beta-lactamase TEM-1"],
            "RESISTANCE": ["beta-lactam"],
        }
    )


@pytest.fixture
def amrfinderplus_report() -> pd.DataFrame:
    """One AMRFinderPlus hit: aac(6')-Ib, aminoglycoside/amikacin, on the minus strand."""
    return pd.DataFrame(
        {
            "Contig id": ["contig_2"],
            "Start": ["200"],
            "Stop": ["1400"],
            "Strand": ["-"],
            "Gene symbol": ["aac(6')-Ib"],
            "Sequence name": ["aminoglycoside N-acetyltransferase AAC(6')-Ib"],
            "Class": ["AMINOGLYCOSIDE"],
            "Subclass": ["AMIKACIN"],
            "% Identity to reference sequence": ["98.7"],
            "% Coverage of reference sequence": ["95.2"],
            "Accession of closest sequence": ["WP_000000001.1"],
            "Element subtype": ["AMR"],
        }
    )


@pytest.fixture
def deeparg_report() -> pd.DataFrame:
    """One DeepARG hit: tetM at a *fractional* identity of 0.88, with no coverage column."""
    return pd.DataFrame(
        {
            "#ARG": ["TETM"],
            "read_id": ["read_7"],
            "best-hit": ["tetM"],
            "predicted_ARG-class": ["tetracycline"],
            "identity": ["0.88"],
            "query-start": ["5"],
            "query-end": ["400"],
        }
    )


@pytest.fixture
def rgi_report() -> pd.DataFrame:
    """One RGI hit: mecA, 97.3% identity, ARO 3000618, target replacement."""
    return pd.DataFrame(
        {
            "Contig": ["contig_3"],
            "Start": ["300"],
            "Stop": ["1500"],
            "Orientation": ["+"],
            "Best_Hit_ARO": ["mecA"],
            "Best_Identities": ["97.3"],
            "ARO": ["3000618"],
            "Drug Class": ["beta-lactam"],
            "Resistance Mechanism": ["antibiotic target replacement"],
        }
    )


@pytest.fixture
def all_reports(
    abricate_report, amrfinderplus_report, deeparg_report, rgi_report
) -> dict[str, pd.DataFrame]:
    """The four single-hit reports, keyed by tool name."""
    return {
        "abricate": abricate_report,
        "amrfinderplus": amrfinderplus_report,
        "deeparg": deeparg_report,
        "rgi": rgi_report,
    }


@pytest.fixture
def harmonized(all_reports) -> pd.DataFrame:
    """The four reports harmonized under one sample, indexed 0..3 by tool order."""
    return harmonize_arg(all_reports, sample="S1")


@pytest.fixture
def hand_built() -> pd.DataFrame:
    """Five hits over three genes, two samples and three tools, worked out by hand.

    ================  ========  ==============  ========  ========
    input_file_name   gene      tool            identity  coverage
    ================  ========  ==============  ========  ========
    S1                blaTEM    abricate            99.0     100.0
    S1                blaTEM    rgi                 97.0       NaN
    S2                blaTEM    abricate            95.0      90.0
    S1                tetM      deeparg             88.0       NaN
    S2                mecA      rgi                100.0      99.0
    ================  ========  ==============  ========  ========
    """
    return pd.DataFrame(
        {
            "input_file_name": ["S1", "S1", "S2", "S1", "S2"],
            "gene_symbol": ["blaTEM", "blaTEM", "blaTEM", "tetM", "mecA"],
            "gene_name": ["TEM beta-lactamase"] * 3 + ["tetM", "mecA"],
            "reference_database_name": ["ncbi", "card", "ncbi", "deeparg", "card"],
            "reference_accession": ["NG_1", "3000873", "NG_1", "TETM", "3000618"],
            "analysis_software_name": ["abricate", "rgi", "abricate", "deeparg", "rgi"],
            "sequence_identity": [99.0, 97.0, 95.0, 88.0, 100.0],
            "coverage_percentage": [100.0, np.nan, 90.0, np.nan, 99.0],
            "drug_class": [
                "beta-lactam",
                "beta-lactam",
                "beta-lactam",
                "tetracycline",
                "beta-lactam",
            ],
            "antimicrobial_agent": [pd.NA] * 5,
            "resistance_mechanism": [
                "antibiotic inactivation",
                "antibiotic inactivation",
                "antibiotic inactivation",
                pd.NA,
                "antibiotic target replacement",
            ],
            "input_sequence_id": ["c1", "c1", "c2", "read_7", "c3"],
            "input_gene_start": [100.0, 100.0, 100.0, 5.0, 300.0],
            "input_gene_stop": [960.0, 960.0, 960.0, 400.0, 1500.0],
            "strand_orientation": ["+", "+", "-", pd.NA, "+"],
        }
    )


def _row(frame: pd.DataFrame, tool: str) -> pd.Series:
    """The single harmonized row contributed by ``tool``."""
    matching = frame[frame["analysis_software_name"] == tool]
    assert len(matching) == 1, f"expected exactly one {tool} row, got {len(matching)}"
    return matching.iloc[0]


# --------------------------------------------------------------------------
# Module constants
# --------------------------------------------------------------------------


def test_harmonized_columns_is_the_hamronization_schema_in_order():
    """HARMONIZED_COLUMNS is the fixed hAMRonization column list, in emission order."""
    assert HARMONIZED_COLUMNS == (
        "input_file_name",
        "gene_symbol",
        "gene_name",
        "reference_database_name",
        "reference_accession",
        "analysis_software_name",
        "sequence_identity",
        "coverage_percentage",
        "drug_class",
        "antimicrobial_agent",
        "resistance_mechanism",
        "input_sequence_id",
        "input_gene_start",
        "input_gene_stop",
        "strand_orientation",
    )
    assert isinstance(HARMONIZED_COLUMNS, tuple)
    assert len(set(HARMONIZED_COLUMNS)) == len(HARMONIZED_COLUMNS)


@pytest.mark.parametrize(
    ("tool", "database"),
    [
        ("abricate", "abricate"),
        ("amrfinderplus", "ncbi"),
        ("deeparg", "deeparg"),
        ("rgi", "card"),
    ],
)
def test_arg_tools_declares_each_tool_with_its_default_database(tool, database):
    """Every supported tool carries its own name and its schema-default database."""
    schema = ARG_TOOLS[tool]

    assert schema.name == tool
    assert schema.database == database
    assert set(schema.fields) <= set(HARMONIZED_COLUMNS)


def test_arg_tools_covers_exactly_the_four_portable_callers():
    """The portable subset is abricate, amrfinderplus, deeparg and rgi."""
    assert sorted(ARG_TOOLS) == ["abricate", "amrfinderplus", "deeparg", "rgi"]


# --------------------------------------------------------------------------
# harmonize_arg — shape and column order
# --------------------------------------------------------------------------


def test_harmonize_emits_exactly_the_schema_columns_in_order(harmonized):
    """The output columns are HARMONIZED_COLUMNS itself, in that order and no others."""
    assert list(harmonized.columns) == list(HARMONIZED_COLUMNS)


def test_harmonize_emits_one_row_per_input_hit(harmonized):
    """Four single-hit reports give four rows, one per tool, index reset."""
    assert len(harmonized) == 4
    assert harmonized.index.tolist() == [0, 1, 2, 3]
    assert sorted(harmonized["analysis_software_name"]) == [
        "abricate",
        "amrfinderplus",
        "deeparg",
        "rgi",
    ]


# --------------------------------------------------------------------------
# harmonize_arg — the per-tool column mapping, value by value
# --------------------------------------------------------------------------


def test_abricate_fields_land_in_the_right_harmonized_columns(harmonized):
    """ABRicate's GENE/%IDENTITY/%COVERAGE/ACCESSION/RESISTANCE/START/END map exactly."""
    row = _row(harmonized, "abricate")

    assert row["gene_symbol"] == "blaTEM-1"
    assert row["gene_name"] == "beta-lactamase TEM-1"
    assert row["reference_accession"] == "NG_050145.1"
    assert row["sequence_identity"] == 99.5
    assert row["coverage_percentage"] == 100.0
    assert row["drug_class"] == "beta-lactam"
    assert row["input_sequence_id"] == "contig_1"
    assert row["input_gene_start"] == 100.0
    assert row["input_gene_stop"] == 960.0
    assert row["strand_orientation"] == "+"


def test_amrfinderplus_fields_land_in_the_right_harmonized_columns(harmonized):
    """AMRFinderPlus's spaced headers map onto symbol, identity, coverage and class."""
    row = _row(harmonized, "amrfinderplus")

    assert row["gene_symbol"] == "aac(6')-Ib"
    assert row["gene_name"] == "aminoglycoside N-acetyltransferase AAC(6')-Ib"
    assert row["reference_accession"] == "WP_000000001.1"
    assert row["sequence_identity"] == 98.7
    assert row["coverage_percentage"] == 95.2
    assert row["drug_class"] == "AMINOGLYCOSIDE"
    assert row["antimicrobial_agent"] == "AMIKACIN"
    # AMR is the native element subtype, not a resistance mechanism.
    assert pd.isna(row["resistance_mechanism"])
    assert harmonized.attrs["native_reports"]["amrfinderplus"]["columns"]
    assert row["input_sequence_id"] == "contig_2"
    assert row["input_gene_start"] == 200.0
    assert row["input_gene_stop"] == 1400.0
    assert row["strand_orientation"] == "-"


def test_deeparg_fields_land_in_the_right_harmonized_columns(harmonized):
    """DeepARG's best-hit is the symbol and #ARG the name, not the other way round."""
    row = _row(harmonized, "deeparg")

    assert row["gene_symbol"] == "tetM"
    assert row["gene_name"] == "TETM"
    assert row["drug_class"] == "tetracycline"
    assert row["input_sequence_id"] == "read_7"
    assert row["input_gene_start"] == 5.0
    assert row["input_gene_stop"] == 400.0


def test_rgi_fields_land_in_the_right_harmonized_columns(harmonized):
    """RGI's Best_Hit_ARO, Best_Identities, ARO and Drug Class map exactly."""
    row = _row(harmonized, "rgi")

    assert row["gene_symbol"] == "mecA"
    assert row["gene_name"] == "mecA"
    assert row["reference_accession"] == "3000618"
    assert row["sequence_identity"] == 97.3
    assert row["drug_class"] == "beta-lactam"
    assert row["resistance_mechanism"] == "antibiotic target replacement"
    assert row["input_sequence_id"] == "contig_3"
    assert row["input_gene_start"] == 300.0
    assert row["input_gene_stop"] == 1500.0
    assert row["strand_orientation"] == "+"


def test_gene_symbols_are_not_cross_wired_between_tools(harmonized):
    """Each tool's own gene reaches its own row: no off-by-one across the concat."""
    symbols = dict(zip(harmonized["analysis_software_name"], harmonized["gene_symbol"]))
    assert symbols == {
        "abricate": "blaTEM-1",
        "amrfinderplus": "aac(6')-Ib",
        "deeparg": "tetM",
        "rgi": "mecA",
    }


# --------------------------------------------------------------------------
# harmonize_arg — software name and database provenance
# --------------------------------------------------------------------------


@pytest.mark.parametrize("tool", ["abricate", "amrfinderplus", "deeparg", "rgi"])
def test_analysis_software_name_is_the_tool_that_produced_the_row(all_reports, tool):
    """analysis_software_name is set from the schema, not read from the report."""
    result = harmonize_arg({tool: all_reports[tool]}, sample="S1")

    assert result["analysis_software_name"].tolist() == [tool]


@pytest.mark.parametrize(
    ("tool", "expected"),
    [("amrfinderplus", "ncbi"), ("deeparg", "deeparg"), ("rgi", "card")],
)
def test_reference_database_falls_back_to_the_schema_default(all_reports, tool, expected):
    """A tool that names no database gets its schema default: ncbi, deeparg, card."""
    result = harmonize_arg({tool: all_reports[tool]}, sample="S1")

    assert result["reference_database_name"].tolist() == [expected]


def test_abricate_database_is_taken_from_the_report_when_present(abricate_report):
    """ABRicate names its own database per hit, so DATABASE wins over the default."""
    result = harmonize_arg({"abricate": abricate_report}, sample="S1")

    assert result["reference_database_name"].tolist() == ["ncbi"]
    assert ARG_TOOLS["abricate"].database == "abricate"


def test_abricate_database_falls_back_when_the_column_is_absent(abricate_report):
    """Without a DATABASE column the schema default 'abricate' is used instead."""
    result = harmonize_arg({"abricate": abricate_report.drop(columns=["DATABASE"])}, sample="S1")

    assert result["reference_database_name"].tolist() == ["abricate"]


def test_abricate_database_is_per_row_not_collapsed(abricate_report):
    """Two hits from two ABRicate databases keep their own database names."""
    doubled = pd.concat([abricate_report, abricate_report], ignore_index=True)
    doubled.loc[1, "DATABASE"] = "card"

    result = harmonize_arg({"abricate": doubled}, sample="S1")

    assert result["reference_database_name"].tolist() == ["ncbi", "card"]


# --------------------------------------------------------------------------
# harmonize_arg — column matching is case- and space-insensitive
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "symbol_header", ["Gene symbol", "gene symbol", "GENE SYMBOL", "  Gene Symbol  "]
)
def test_column_matching_ignores_case_and_spacing(symbol_header):
    """'gene symbol', 'GENE SYMBOL' and a padded spelling all reach gene_symbol."""
    report = pd.DataFrame(
        {
            symbol_header: ["aac(6')-Ib"],
            "% identity to reference sequence": ["98.7"],
            "CLASS": ["AMINOGLYCOSIDE"],
        }
    )

    result = harmonize_arg({"amrfinderplus": report}, sample="S1")

    assert result["gene_symbol"].tolist() == ["aac(6')-Ib"]
    assert result["sequence_identity"].tolist() == [98.7]
    assert result["drug_class"].tolist() == ["AMINOGLYCOSIDE"]


def test_case_insensitive_matching_applies_to_abricate_too():
    """Lower-case ABRicate headers map exactly as the documented upper-case ones do."""
    report = pd.DataFrame(
        {"gene": ["blaTEM-1"], "product": ["beta-lactamase"], "start": ["7"], "end": ["9"]}
    )

    result = harmonize_arg({"abricate": report}, sample="S1")

    assert result["gene_symbol"].tolist() == ["blaTEM-1"]
    assert result["gene_name"].tolist() == ["beta-lactamase"]
    assert result["input_gene_start"].tolist() == [7.0]
    assert result["input_gene_stop"].tolist() == [9.0]


# --------------------------------------------------------------------------
# harmonize_arg — unreported fields become NA rather than an error
# --------------------------------------------------------------------------


def test_a_field_a_tool_does_not_report_is_na_not_an_error(harmonized):
    """DeepARG reports no coverage, accession, mechanism or strand: all NA, no raise."""
    row = _row(harmonized, "deeparg")

    for column in (
        "coverage_percentage",
        "reference_accession",
        "antimicrobial_agent",
        "resistance_mechanism",
        "strand_orientation",
    ):
        assert pd.isna(row[column]), column


def test_other_tools_keep_their_values_while_deeparg_is_na(harmonized):
    """The NA is DeepARG-specific: the same columns are populated for other tools."""
    assert harmonized["coverage_percentage"].isna().sum() == 2  # deeparg and rgi
    assert not pd.isna(_row(harmonized, "abricate")["coverage_percentage"])
    assert not pd.isna(_row(harmonized, "amrfinderplus")["coverage_percentage"])


def test_a_report_with_only_a_gene_column_still_harmonizes():
    """A minimal report yields one row with everything unreported set to NA."""
    result = harmonize_arg({"abricate": pd.DataFrame({"GENE": ["blaTEM"]})}, sample="S1")

    assert len(result) == 1
    assert result.loc[0, "gene_symbol"] == "blaTEM"
    assert pd.isna(result.loc[0, "sequence_identity"])
    assert pd.isna(result.loc[0, "drug_class"])


# --------------------------------------------------------------------------
# harmonize_arg — the conditional DeepARG identity rescale
# --------------------------------------------------------------------------


def test_deeparg_fractional_identity_is_rescaled_to_a_percentage(deeparg_report):
    """A DeepARG identity of 0.88 is a fraction and becomes 88.0."""
    result = harmonize_arg({"deeparg": deeparg_report}, sample="S1")

    assert result["sequence_identity"].tolist() == [88.0]


def test_deeparg_percentage_identity_is_not_rescaled_again(deeparg_report):
    """A DeepARG identity already given as 88.0 stays 88.0, not 8800.0."""
    already_percent = deeparg_report.assign(identity=["88.0"])

    result = harmonize_arg({"deeparg": already_percent}, sample="S1")

    assert result["sequence_identity"].tolist() == [88.0]


def test_abricate_identity_is_never_rescaled(abricate_report):
    """The rescale is keyed on the tool: ABRicate's 99.5 is untouched."""
    result = harmonize_arg({"abricate": abricate_report}, sample="S1")

    assert result["sequence_identity"].tolist() == [99.5]


def test_a_low_abricate_identity_is_still_not_rescaled(abricate_report):
    """Even an ABRicate value below 1.0 is left alone; only DeepARG is rescaled."""
    tiny = abricate_report.assign(**{"%IDENTITY": ["0.9"]})

    result = harmonize_arg({"abricate": tiny}, sample="S1")

    assert result["sequence_identity"].tolist() == [0.9]


def test_deeparg_rescale_is_per_row_within_one_mixed_report(deeparg_report):
    """A report mixing 0.88 and 88.0 gives 88.0 twice: the test is per value."""
    mixed = pd.concat([deeparg_report, deeparg_report], ignore_index=True)
    mixed.loc[1, "identity"] = "88.0"

    result = harmonize_arg({"deeparg": mixed}, sample="S1")

    assert result["sequence_identity"].tolist() == [88.0, 88.0]


def test_deeparg_rescale_does_not_touch_the_other_tools_rows(all_reports):
    """In a combined run only the DeepARG row moves; the other three keep their values."""
    result = harmonize_arg(all_reports, sample="S1")

    assert _row(result, "deeparg")["sequence_identity"] == 88.0
    assert _row(result, "abricate")["sequence_identity"] == 99.5
    assert _row(result, "amrfinderplus")["sequence_identity"] == 98.7
    assert _row(result, "rgi")["sequence_identity"] == 97.3


def test_deeparg_rescale_is_logged(deeparg_report, caplog):
    """The rescale is announced rather than applied silently."""
    with caplog.at_level("INFO", logger="thetaverse"):
        harmonize_arg({"deeparg": deeparg_report}, sample="S1")

    assert any("rescaling 1 DeepARG identity" in record.message for record in caplog.records)


# --------------------------------------------------------------------------
# harmonize_arg — sample assignment
# --------------------------------------------------------------------------


def test_sample_sets_input_file_name_on_every_row(all_reports):
    """sample= stamps one identifier onto all four rows."""
    result = harmonize_arg(all_reports, sample="SAMPLE_A")

    assert result["input_file_name"].tolist() == ["SAMPLE_A"] * 4


def test_sample_overrides_the_reports_own_file_column(abricate_report):
    """ABRicate's FILE column is replaced by sample=, not merely supplemented."""
    result = harmonize_arg({"abricate": abricate_report}, sample="SAMPLE_A")

    assert abricate_report["FILE"].tolist() == ["S1.fna"]
    assert result["input_file_name"].tolist() == ["SAMPLE_A"]


def test_without_sample_abricate_keeps_its_own_file_column(abricate_report):
    """With no sample= the schema mapping FILE -> input_file_name still applies."""
    result = harmonize_arg({"abricate": abricate_report})

    assert result["input_file_name"].tolist() == ["S1.fna"]


def test_sample_column_reads_the_identifier_from_a_named_column():
    """sample_column= takes a different sample per row."""
    report = pd.DataFrame({"GENE": ["g1", "g2", "g3"], "sample_id": ["S1", "S2", "S1"]})

    result = harmonize_arg({"abricate": report}, sample_column="sample_id")

    assert result["input_file_name"].tolist() == ["S1", "S2", "S1"]


def test_sample_column_takes_precedence_over_sample():
    """When both are given the column wins, per the documented precedence."""
    report = pd.DataFrame({"GENE": ["g1", "g2"], "sample_id": ["S1", "S2"]})

    result = harmonize_arg({"abricate": report}, sample="IGNORED", sample_column="sample_id")

    assert result["input_file_name"].tolist() == ["S1", "S2"]


def test_sample_column_matching_is_case_and_space_insensitive():
    """'Sample ID' is found by sample_column='sample id'."""
    report = pd.DataFrame({"GENE": ["g1"], "Sample ID": ["S1"]})

    result = harmonize_arg({"abricate": report}, sample_column="sample id")

    assert result["input_file_name"].tolist() == ["S1"]


def test_missing_sample_column_raises_naming_the_available_columns():
    """The error names the tool, the missing column and what the report does have."""
    report = pd.DataFrame({"GENE": ["g1"], "%IDENTITY": ["99.0"]})

    with pytest.raises(ValidationError, match=r"abricate: no column 'sample_id'"):
        harmonize_arg({"abricate": report}, sample_column="sample_id")

    with pytest.raises(ValidationError, match=r"available: \['GENE', '%IDENTITY'\]"):
        harmonize_arg({"abricate": report}, sample_column="sample_id")


# --------------------------------------------------------------------------
# harmonize_arg — reading from files
# --------------------------------------------------------------------------


def test_reading_from_tsv_files_matches_reading_from_frames(all_reports, tmp_path):
    """A path and an in-memory frame give the same harmonized table."""
    paths = {}
    for tool, report in all_reports.items():
        path = tmp_path / f"{tool}.tsv"
        report.to_csv(path, sep="\t", index=False)
        paths[tool] = path

    from_disk = harmonize_arg(paths, sample="S1")
    from_memory = harmonize_arg(all_reports, sample="S1")

    pd.testing.assert_frame_equal(from_disk, from_memory, check_dtype=False)


def test_a_report_path_may_be_a_plain_string(abricate_report, tmp_path):
    """str, Path and DataFrame are all accepted report sources."""
    path = tmp_path / "abricate.tsv"
    abricate_report.to_csv(path, sep="\t", index=False)

    result = harmonize_arg({"abricate": str(path)}, sample="S1")

    assert result["gene_symbol"].tolist() == ["blaTEM-1"]
    assert result["sequence_identity"].tolist() == [99.5]


def test_files_and_frames_can_be_mixed_in_one_call(abricate_report, rgi_report, tmp_path):
    """One call may read one tool from disk and another from memory."""
    path = tmp_path / "rgi.tsv"
    rgi_report.to_csv(path, sep="\t", index=False)

    result = harmonize_arg({"abricate": abricate_report, "rgi": path}, sample="S1")

    assert result["gene_symbol"].tolist() == ["blaTEM-1", "mecA"]


def test_a_nonexistent_report_path_raises_filenotfounderror(tmp_path):
    """A missing file is a FileNotFoundError naming the tool and the path."""
    missing = tmp_path / "absent.tsv"

    with pytest.raises(FileNotFoundError, match="abricate report not found"):
        harmonize_arg({"abricate": missing}, sample="S1")


def test_an_empty_tsv_on_disk_is_treated_as_an_empty_report(abricate_report, tmp_path):
    """A header-only file has no hits, so it is dropped like an empty frame."""
    path = tmp_path / "abricate.tsv"
    abricate_report.iloc[0:0].to_csv(path, sep="\t", index=False)

    with pytest.raises(ValidationError, match="Every report was empty"):
        harmonize_arg({"abricate": path}, sample="S1")


# --------------------------------------------------------------------------
# harmonize_arg — error paths
# --------------------------------------------------------------------------


def test_unknown_tool_raises_listing_the_valid_tools(abricate_report):
    """An unsupported caller is named, alongside every tool that is supported."""
    with pytest.raises(ValidationError, match=r"Unknown ARG tool\(s\) \['srax'\]"):
        harmonize_arg({"srax": abricate_report}, sample="S1")

    with pytest.raises(
        ValidationError,
        match=r"Available: \['abricate', 'amrfinderplus', 'deeparg', 'rgi'\]",
    ):
        harmonize_arg({"srax": abricate_report}, sample="S1")


def test_an_unknown_tool_is_rejected_even_alongside_a_valid_one(abricate_report):
    """A partly valid mapping still raises rather than harmonizing what it can."""
    with pytest.raises(ValidationError, match=r"Unknown ARG tool\(s\)"):
        harmonize_arg({"abricate": abricate_report, "nonsense": abricate_report})


def test_empty_reports_mapping_raises():
    """Being handed no reports at all is an error, not an empty table."""
    with pytest.raises(ValidationError, match="No reports given"):
        harmonize_arg({}, sample="S1")


def test_all_empty_reports_raise_and_point_at_drop_empty(abricate_report, rgi_report):
    """Every report empty means nothing to harmonize; the fix is named in the message."""
    with pytest.raises(ValidationError, match="Pass drop_empty=False"):
        harmonize_arg(
            {"abricate": abricate_report.iloc[0:0], "rgi": rgi_report.iloc[0:0]},
            sample="S1",
        )


def test_drop_empty_false_returns_an_empty_schema_shaped_table(abricate_report):
    """drop_empty=False turns the same input into an empty, correctly shaped frame."""
    result = harmonize_arg({"abricate": abricate_report.iloc[0:0]}, sample="S1", drop_empty=False)

    assert result.empty
    assert list(result.columns) == list(HARMONIZED_COLUMNS)


def test_an_empty_report_does_not_suppress_a_populated_one(abricate_report, rgi_report):
    """A tool that found nothing simply contributes no rows."""
    result = harmonize_arg({"abricate": abricate_report, "rgi": rgi_report.iloc[0:0]}, sample="S1")

    assert result["analysis_software_name"].tolist() == ["abricate"]


# --------------------------------------------------------------------------
# harmonize_arg — numeric coercion
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "column",
    ["sequence_identity", "coverage_percentage", "input_gene_start", "input_gene_stop"],
)
def test_numeric_columns_come_back_numeric(harmonized, column):
    """Identity, coverage and coordinates are numbers, not the strings that were read."""
    assert pd.api.types.is_numeric_dtype(harmonized[column])


def test_a_malformed_numeric_cell_is_reported(abricate_report):
    """A missing token is distinct from an arbitrary malformed coordinate."""
    broken = abricate_report.assign(**{"%IDENTITY": ["n/a"], "START": ["unknown"]})

    from thetaverse.core.exceptions import ParserError

    with pytest.raises(ParserError, match="input_gene_start"):
        harmonize_arg({"abricate": broken}, sample="S1")


def test_a_non_numeric_deeparg_identity_is_not_rescaled(deeparg_report):
    """NaN is neither <= 1.0 nor rescaled; the row survives as NA."""
    broken = deeparg_report.assign(identity=["."])

    result = harmonize_arg({"deeparg": broken}, sample="S1")

    assert pd.isna(result.loc[0, "sequence_identity"])


# --------------------------------------------------------------------------
# arg_tdata — shape, values and annotation
# --------------------------------------------------------------------------


def test_arg_tdata_counts_hits_per_sample_and_gene(hand_built):
    """S1 has blaTEM twice (abricate + rgi) and tetM once; S2 has blaTEM and mecA once."""
    tdata = arg_tdata(hand_built)

    assert tdata.obs_names.tolist() == ["S1", "S2"]
    assert tdata.var_names.tolist() == ["blaTEM", "mecA", "tetM"]
    assert tdata.X.loc["S1"].tolist() == [2.0, 0.0, 1.0]
    assert tdata.X.loc["S2"].tolist() == [1.0, 1.0, 0.0]


def test_arg_tdata_is_typed_arg_and_carries_a_counts_layer(hand_built):
    """assay_type is 'arg' and the raw counts are kept in a layer."""
    tdata = arg_tdata(hand_built)

    assert tdata.assay_type == "arg"
    assert tdata.name == "ARG by gene_symbol"
    pd.testing.assert_frame_equal(tdata.layers["counts"], tdata.X)


def test_arg_tdata_var_records_which_tools_called_each_gene(hand_built):
    """blaTEM is called by abricate and rgi: n_tools == 2 and both names in called_by."""
    tdata = arg_tdata(hand_built)

    assert tdata.var.loc["blaTEM", "n_tools"] == 2
    called_by = tdata.var.loc["blaTEM", "called_by"]
    assert called_by == "abricate,rgi"
    assert set(called_by.split(",")) == {"abricate", "rgi"}

    assert tdata.var.loc["tetM", "n_tools"] == 1
    assert tdata.var.loc["tetM", "called_by"] == "deeparg"
    assert tdata.var.loc["mecA", "n_tools"] == 1
    assert tdata.var.loc["mecA", "called_by"] == "rgi"


def test_called_by_is_sorted_and_deduplicated(hand_built):
    """Three hits from two tools give two comma-separated names, alphabetically."""
    tdata = arg_tdata(hand_built)

    assert tdata.var.loc["blaTEM", "called_by"] == ",".join(sorted(["rgi", "abricate"]))
    # blaTEM has 3 hits but only 2 distinct tools.
    assert tdata.X["blaTEM"].sum() == 3.0
    assert tdata.var.loc["blaTEM", "n_tools"] == 2


def test_arg_tdata_var_carries_the_constant_drug_class(hand_built):
    """drug_class is constant within each gene, so it reaches var."""
    tdata = arg_tdata(hand_built)

    assert tdata.var.loc["blaTEM", "drug_class"] == "beta-lactam"
    assert tdata.var.loc["tetM", "drug_class"] == "tetracycline"


def test_arg_tdata_records_provenance(hand_built):
    """A 'tl.arg_tdata' step is appended, carrying the level and the tool list."""
    tdata = arg_tdata(hand_built)

    operations = [record.operation for record in tdata.provenance]
    assert "tl.arg_tdata" in operations

    record = next(r for r in tdata.provenance if r.operation == "tl.arg_tdata")
    assert record.parameters["level"] == "gene_symbol"
    assert record.parameters["tools"] == ["abricate", "deeparg", "rgi"]


# --------------------------------------------------------------------------
# arg_tdata — samples, tools and thresholds
# --------------------------------------------------------------------------


def test_samples_gives_a_searched_but_empty_sample_an_all_zero_row(hand_built):
    """S3 was searched and nothing was found, which is not the same as absent."""
    tdata = arg_tdata(hand_built, samples=["S1", "S2", "S3"])

    assert tdata.obs_names.tolist() == ["S1", "S2", "S3"]
    assert tdata.X.loc["S3"].tolist() == [0.0, 0.0, 0.0]


def test_samples_also_fixes_the_row_order(hand_built):
    """The samples list is honoured as an order, not merely as a set."""
    tdata = arg_tdata(hand_built, samples=["S2", "S1"])

    assert tdata.obs_names.tolist() == ["S2", "S1"]
    assert tdata.X.loc["S2", "mecA"] == 1.0


def test_tools_restricts_which_calls_are_counted(hand_built):
    """Restricting to abricate leaves only its two blaTEM hits."""
    tdata = arg_tdata(hand_built, tools=["abricate"])

    assert tdata.var_names.tolist() == ["blaTEM"]
    assert tdata.X.loc["S1", "blaTEM"] == 1.0
    assert tdata.X.loc["S2", "blaTEM"] == 1.0
    assert tdata.var.loc["blaTEM", "called_by"] == "abricate"
    assert tdata.var.loc["blaTEM", "n_tools"] == 1


def test_min_identity_drops_hits_below_the_threshold(hand_built):
    """At 96% the 95%-identity S2 blaTEM hit and the 88% tetM hit are gone."""
    tdata = arg_tdata(hand_built, min_identity=96.0)

    assert tdata.var_names.tolist() == ["blaTEM", "mecA"]
    assert tdata.X.loc["S1", "blaTEM"] == 2.0
    assert tdata.X.loc["S2", "blaTEM"] == 0.0
    assert "tetM" not in tdata.var_names


def test_min_identity_is_inclusive(hand_built):
    """A hit exactly at the threshold is kept."""
    tdata = arg_tdata(hand_built, min_identity=95.0)

    assert tdata.X.loc["S2", "blaTEM"] == 1.0


def test_min_coverage_drops_hits_below_the_threshold_and_hits_without_coverage(hand_built):
    """At 95% coverage the 90% hit goes, and so do the two rows reporting no coverage."""
    tdata = arg_tdata(hand_built, min_coverage=95.0)

    assert tdata.var_names.tolist() == ["blaTEM", "mecA"]
    assert tdata.X.loc["S1", "blaTEM"] == 1.0  # rgi has no coverage, so it drops
    assert tdata.X.loc["S2", "blaTEM"] == 0.0
    assert "tetM" not in tdata.var_names


def test_filtering_everything_away_raises(hand_built):
    """When no hit survives the thresholds the error repeats them back."""
    with pytest.raises(ValidationError, match="No hits survive the filters"):
        arg_tdata(hand_built, min_identity=100.1)

    with pytest.raises(ValidationError, match=r"min_identity=None, min_coverage=100.5"):
        arg_tdata(hand_built, min_coverage=100.5)


def test_an_unmatched_tools_filter_raises(hand_built):
    """Restricting to a tool that contributed nothing leaves an empty table."""
    with pytest.raises(ValidationError, match="No hits survive the filters"):
        arg_tdata(hand_built, tools=["amrfinderplus"])


# --------------------------------------------------------------------------
# arg_tdata — the feature axis
# --------------------------------------------------------------------------


def test_level_drug_class_changes_the_feature_axis(hand_built):
    """Three beta-lactam hits and one tetracycline hit for S1; two beta-lactam for S2."""
    tdata = arg_tdata(hand_built, level="drug_class")

    assert tdata.var_names.tolist() == ["beta-lactam", "tetracycline"]
    assert tdata.X.loc["S1"].tolist() == [2.0, 1.0]
    assert tdata.X.loc["S2"].tolist() == [2.0, 0.0]
    assert tdata.name == "ARG by drug_class"


def test_level_drug_class_reports_the_tools_behind_each_class(hand_built):
    """beta-lactam is called by abricate and rgi; tetracycline only by deeparg."""
    tdata = arg_tdata(hand_built, level="drug_class")

    assert tdata.var.loc["beta-lactam", "called_by"] == "abricate,rgi"
    assert tdata.var.loc["beta-lactam", "n_tools"] == 2
    assert tdata.var.loc["tetracycline", "n_tools"] == 1


def test_level_resistance_mechanism_drops_hits_with_no_mechanism(hand_built):
    """The DeepARG hit has no mechanism, so it contributes to no column."""
    tdata = arg_tdata(hand_built, level="resistance_mechanism")

    assert tdata.var_names.tolist() == [
        "antibiotic inactivation",
        "antibiotic target replacement",
    ]
    assert tdata.X.loc["S1"].tolist() == [2.0, 0.0]
    assert tdata.X.loc["S2"].tolist() == [1.0, 1.0]
    assert tdata.X.values.sum() == 4.0  # 5 hits, 1 without a mechanism


@pytest.mark.parametrize("level", ["gene", "species", "GENE_SYMBOL", ""])
def test_arg_tdata_unknown_level_raises(hand_built, level):
    """Only the three documented feature axes are accepted."""
    with pytest.raises(
        ValidationError,
        match="level must be 'gene_symbol', 'drug_class' or 'resistance_mechanism'",
    ):
        arg_tdata(hand_built, level=level)


def test_arg_tdata_without_input_file_name_points_at_harmonize_arg(hand_built):
    """Hits cannot be assigned to samples, and the message names the fix."""
    without_sample = hand_built.drop(columns=["input_file_name"])

    with pytest.raises(ValidationError, match=r"Pass sample= or sample_column= to harmonize_arg"):
        arg_tdata(without_sample)


def test_arg_tdata_works_end_to_end_from_harmonize_arg(all_reports):
    """The real output of harmonize_arg feeds arg_tdata without further massaging."""
    harmonized = harmonize_arg(all_reports, sample="S1")

    tdata = arg_tdata(harmonized, samples=["S1", "S2"])

    assert tdata.obs_names.tolist() == ["S1", "S2"]
    assert sorted(tdata.var_names) == ["aac(6')-Ib", "blaTEM-1", "mecA", "tetM"]
    assert tdata.X.loc["S1"].sum() == 4.0
    assert tdata.X.loc["S2"].sum() == 0.0
    assert set(tdata.var["n_tools"]) == {1}


# --------------------------------------------------------------------------
# arg_tool_agreement
# --------------------------------------------------------------------------


def test_agreement_counts_tools_hits_and_samples_per_gene(hand_built):
    """blaTEM: 2 tools, 3 hits, 2 samples; tetM and mecA: 1 tool, 1 hit, 1 sample."""
    summary = arg_tool_agreement(hand_built)

    assert summary.index.name == "gene_symbol"
    assert list(summary.columns) == [
        "n_tools",
        "tools",
        "n_hits",
        "n_samples",
        "mean_identity",
    ]

    assert summary.loc["blaTEM", "n_tools"] == 2
    assert summary.loc["blaTEM", "tools"] == "abricate,rgi"
    assert summary.loc["blaTEM", "n_hits"] == 3
    assert summary.loc["blaTEM", "n_samples"] == 2

    assert summary.loc["mecA", "n_tools"] == 1
    assert summary.loc["mecA", "tools"] == "rgi"
    assert summary.loc["mecA", "n_hits"] == 1
    assert summary.loc["mecA", "n_samples"] == 1


def test_agreement_mean_identity_is_the_mean_over_that_genes_hits(hand_built):
    """blaTEM: (99 + 97 + 95) / 3 == 97.0 exactly; mecA is its single 100.0."""
    summary = arg_tool_agreement(hand_built)

    assert summary.loc["blaTEM", "mean_identity"] == (99.0 + 97.0 + 95.0) / 3
    assert summary.loc["blaTEM", "mean_identity"] == pytest.approx(97.0)
    assert summary.loc["mecA", "mean_identity"] == 100.0
    assert summary.loc["tetM", "mean_identity"] == 88.0


def test_agreement_is_sorted_by_descending_tools_then_hits(hand_built):
    """The multi-tool gene comes first; ties are broken by hit count, descending."""
    extra = pd.concat([hand_built, hand_built.iloc[[4]].assign(input_file_name="S3")])
    # mecA now has 2 hits from 1 tool; tetM still has 1 hit from 1 tool.
    summary = arg_tool_agreement(extra)

    assert summary.index.tolist() == ["blaTEM", "mecA", "tetM"]
    assert summary["n_tools"].tolist() == [2, 1, 1]
    assert summary["n_hits"].tolist() == [3, 2, 1]
    assert summary["n_tools"].is_monotonic_decreasing


def test_agreement_ignores_rows_with_no_label_at_the_requested_level(hand_built):
    """A hit with no resistance mechanism does not become a feature of its own."""
    summary = arg_tool_agreement(hand_built, level="resistance_mechanism")

    assert summary.index.tolist() == [
        "antibiotic inactivation",
        "antibiotic target replacement",
    ]
    assert summary.loc["antibiotic inactivation", "n_hits"] == 3
    assert summary["n_hits"].sum() == 4


def test_agreement_on_drug_class_summarises_classes(hand_built):
    """beta-lactam: 2 tools, 4 hits over 2 samples; tetracycline: 1 tool, 1 hit."""
    summary = arg_tool_agreement(hand_built, level="drug_class")

    assert summary.loc["beta-lactam", "n_tools"] == 2
    assert summary.loc["beta-lactam", "n_hits"] == 4
    assert summary.loc["beta-lactam", "n_samples"] == 2
    assert summary.loc["tetracycline", "tools"] == "deeparg"


@pytest.mark.parametrize("level", ["gene", "Gene_Symbol", "identity"])
def test_agreement_unknown_level_raises_listing_the_columns(hand_built, level):
    """An absent column names itself and what the table actually holds."""
    with pytest.raises(ValidationError, match=f"No column {level!r} in the harmonized table"):
        arg_tool_agreement(hand_built, level=level)


def test_agreement_on_an_empty_table_returns_the_documented_empty_frame():
    """No hits gives an empty frame with the five documented columns, not an error."""
    empty = pd.DataFrame(columns=list(HARMONIZED_COLUMNS))

    summary = arg_tool_agreement(empty)

    assert summary.empty
    assert list(summary.columns) == [
        "n_tools",
        "tools",
        "n_hits",
        "n_samples",
        "mean_identity",
    ]


def test_agreement_on_an_all_na_level_returns_the_empty_frame(hand_built):
    """A table where nothing carries the requested label is empty, not an error."""
    blanked = hand_built.assign(gene_symbol=pd.NA)

    summary = arg_tool_agreement(blanked)

    assert summary.empty


def test_agreement_end_to_end_shows_each_tool_calling_a_different_gene(all_reports):
    """Four tools, four distinct genes: every gene has n_tools == 1, so none agree."""
    summary = arg_tool_agreement(harmonize_arg(all_reports, sample="S1"))

    assert len(summary) == 4
    assert set(summary["n_tools"]) == {1}
    assert set(summary["n_samples"]) == {1}
    assert summary.loc["tetM", "tools"] == "deeparg"
    assert summary.loc["tetM", "mean_identity"] == 88.0
