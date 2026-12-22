"""Hand-calculated native coordinate/coverage boundaries and axis controls."""

import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


def write(path, program="hmmsearch", low=1, high=36, ievalue="1e-20"):
    path.write_text(
        f"protein1 - 200 GH5.hmm - 100 1e-30 80 0 1 1 1e-20 {ievalue} 70 0 "
        f"{low} {high} 10 45 9 46 0.95 native description\n# Program: {program}\n"
    )


def test_inclusive_domain_coverage_and_native_fields(tmp_path):
    path = tmp_path / "domains.tbl"
    write(path)
    frame = tv.cazyme.read_hmmsearch_domains(path, genome_id="MAG")
    assert frame.feature_id.tolist() == ["GH5"]
    assert frame.hmm_coverage.iloc[0] == 0.36
    assert frame.description.iloc[0] == "native description"
    assert frame.coordinate_system.iloc[0] == "protein-1-based-inclusive"
    assert len(frame.attrs["native_table"]["data"]) == 1


@pytest.mark.parametrize("high,evalue", [(35, "1e-20"), (36, "1e-15")])
def test_strict_threshold_boundary_retains_filtered_native_rows(tmp_path, high, evalue):
    path = tmp_path / "domains.tbl"
    write(path, high=high, ievalue=evalue)
    frame = tv.cazyme.read_hmmsearch_domains(path, genome_id="MAG")
    assert frame.empty
    assert len(frame.attrs["native_table"]["data"]) == 1


@pytest.mark.parametrize("program,high", [("hmmscan", 36), ("hmmsearch", 101)])
def test_wrong_axes_and_invalid_bounds_fail(tmp_path, program, high):
    path = tmp_path / "domains.tbl"
    write(path, program=program, high=high)
    with pytest.raises(ValidationError):
        tv.cazyme.read_hmmsearch_domains(path, genome_id="MAG")


@pytest.mark.parametrize("value", ["nan", "inf", "-1"])
def test_nonfinite_or_negative_evidence_fails(tmp_path, value):
    path = tmp_path / "domains.tbl"
    write(path, ievalue=value)
    with pytest.raises(ValidationError):
        tv.cazyme.read_hmmsearch_domains(path, genome_id="MAG")
