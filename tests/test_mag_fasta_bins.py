"""Per-bin FASTA and CAMI assignment interoperability contracts."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError
from thetaverse.mag import (
    FastaBinExport,
    read_fasta_bins,
    read_fasta_bins_chunked,
    write_fasta_bins,
)


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _write_gzip(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(content)
    return path


def _assignments() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample": ["s1", "s1", "s1"],
            "sequence_id": ["c3", "c1", "c2"],
            "bin_id": ["bin.2", "bin.1", "bin.1"],
            "length": [4, 9, 6],
            "taxid": pd.array([pd.NA, pd.NA, pd.NA], dtype="string"),
        }
    )


def test_read_fasta_bins_computes_real_lengths_and_preserves_dotted_names(
    tmp_path: Path,
) -> None:
    bins = tmp_path / "bins"
    _write(bins / "bin.2.fasta", ">c3 description\nNNNN\n")
    _write_gzip(bins / "bin.1.fna.gz", ">c1 first contig\nACGTryswk\n>c2\nAAAA\nNN\n")

    table = read_fasta_bins(bins, sample="sample-A")

    assert table.columns.tolist() == ["sample", "sequence_id", "bin_id", "length", "taxid"]
    assert table[["sequence_id", "bin_id", "length"]].astype(object).values.tolist() == [
        ["c1", "bin.1", 9],
        ["c2", "bin.1", 6],
        ["c3", "bin.2", 4],
    ]
    assert table["sample"].tolist() == ["sample-A"] * 3
    assert table["length"].dtype == "UInt64"
    assert table["taxid"].isna().all()
    assert table.attrs["fasta_bins"]["length_source"] == "sequence"
    assert len(table.attrs["fasta_bins"]["sources"]["sample-A"]) == 2


def test_read_fasta_bins_chunked_matches_full_reader_and_tracks_blocks(
    tmp_path: Path,
) -> None:
    bins = tmp_path / "bins"
    _write(bins / "bin.2.fasta", ">c3 description\nNNNN\n")
    _write_gzip(bins / "bin.1.fna.gz", ">c1 first contig\nACGTryswk\n>c2\nAAAA\nNN\n")

    chunks = list(read_fasta_bins_chunked(bins, sample="sample-A", chunksize=2))
    assert [len(chunk) for chunk in chunks] == [2, 1]
    rebuilt = pd.concat(chunks, ignore_index=True)
    expected = read_fasta_bins(bins, sample="sample-A")
    pd.testing.assert_frame_equal(rebuilt, expected, check_dtype=False)
    assert chunks[0].attrs["chunksize"] == 2
    assert chunks[0].attrs["chunk"] == 1
    assert chunks[0].attrs["fasta_bins"]["length_source"] == "sequence"


def test_read_fasta_bins_chunked_rejects_overlapping_bins(tmp_path: Path) -> None:
    bins = tmp_path / "bins"
    _write(bins / "one.fa", ">same\nAAAA\n")
    _write(bins / "two.fa", ">same\nCCCC\n")

    with pytest.raises(ParserError, match="overlapping FASTA bins"):
        list(read_fasta_bins_chunked(bins, sample="s1", chunksize=1))


def test_read_fasta_bins_mapping_allows_same_contig_in_different_samples(
    tmp_path: Path,
) -> None:
    first = _write(tmp_path / "s1" / "b.fa", ">shared\nAAAA\n")
    second = _write(tmp_path / "s2" / "b.fa", ">shared\nCCCCCC\n")

    table = read_fasta_bins({"s1": first, "s2": second})

    assert table[["sample", "sequence_id", "length"]].astype(object).values.tolist() == [
        ["s1", "shared", 4],
        ["s2", "shared", 6],
    ]


def test_read_fasta_bins_rejects_overlapping_bins(tmp_path: Path) -> None:
    bins = tmp_path / "bins"
    _write(bins / "one.fa", ">same\nAAAA\n")
    _write(bins / "two.fa", ">same\nCCCC\n")

    with pytest.raises(ParserError, match="overlapping FASTA bins"):
        read_fasta_bins(bins, sample="s1")


@pytest.mark.parametrize(
    ("content", "message"),
    [
        ("AAAA\n", "before a header"),
        (">\nAAAA\n", "empty FASTA header"),
        (">c1\n", "has no sequence"),
        (">c1\nAAAA\n>c1 other\nCCCC\n", "duplicate FASTA sequence ID"),
        (">c1\nAAC1\n", "non-IUPAC nucleotide"),
        (">c1\nAA CC\n", "whitespace inside sequence"),
    ],
)
def test_read_fasta_bins_rejects_malformed_fasta(
    tmp_path: Path, content: str, message: str
) -> None:
    path = _write(tmp_path / "bad.fa", content)
    with pytest.raises(ParserError, match=message):
        read_fasta_bins(path, sample="s1")


def test_read_fasta_bins_requires_explicit_sample_and_real_input(tmp_path: Path) -> None:
    bins = tmp_path / "bins"
    bins.mkdir()
    with pytest.raises(ValueError, match="sample is required"):
        read_fasta_bins(bins)
    with pytest.raises(ParserError, match=r"no \.fa/\.fna/\.fas/\.fasta"):
        read_fasta_bins(bins, sample="s1")
    with pytest.raises(FileNotFoundError, match="FASTA bin path not found"):
        read_fasta_bins(tmp_path / "missing", sample="s1")


def test_write_fasta_bins_is_auditable_and_preserves_source_headers(tmp_path: Path) -> None:
    assembly = _write(
        tmp_path / "assembly.fna",
        ">c1 source description\nACGTRYSWK\n>unassigned\nTTTT\n>c2\nAAAANN\n>c3\nNNNN\n",
    )
    destination = tmp_path / "export"

    result = write_fasta_bins(_assignments(), assembly, destination, line_width=4)

    assert isinstance(result, FastaBinExport)
    assert result.directory == destination.resolve()
    assert [path.name for path in result.files] == ["bin.1.fasta", "bin.2.fasta"]
    assert result.summary[["bin_id", "sequence_count", "total_length"]].astype(
        object
    ).values.tolist() == [["bin.1", 2, 15], ["bin.2", 1, 4]]
    first = destination / "bin.1.fasta"
    assert first.read_text(encoding="utf-8") == (
        ">c1 source description\nACGT\nRYSW\nK\n>c2\nAAAA\nNN\n"
    )
    assert "unassigned" not in first.read_text(encoding="utf-8")
    assert result.summary.loc[0, "sha256"] == hashlib.sha256(first.read_bytes()).hexdigest()

    restored = read_fasta_bins(destination, sample="s1")
    expected = _assignments().sort_values(["bin_id", "sequence_id"]).reset_index(drop=True)
    observed = restored.sort_values(["bin_id", "sequence_id"]).reset_index(drop=True)
    pd.testing.assert_frame_equal(observed, expected, check_dtype=False, check_like=True)


def test_write_fasta_bins_gzip_bytes_are_deterministic(tmp_path: Path) -> None:
    assembly = _write(tmp_path / "assembly.fa", ">c1\nACGTRYSWK\n>c2\nAAAANN\n>c3\nNNNN\n")

    first = write_fasta_bins(_assignments(), assembly, tmp_path / "first", extension=".fasta.gz")
    second = write_fasta_bins(
        _assignments().sample(frac=1, random_state=7),
        assembly,
        tmp_path / "second",
        extension=".fasta.gz",
    )

    assert [path.read_bytes() for path in first.files] == [
        path.read_bytes() for path in second.files
    ]
    assert first.summary["sha256"].tolist() == second.summary["sha256"].tolist()


def test_write_fasta_bins_supports_multi_sample_nested_output(tmp_path: Path) -> None:
    table = pd.DataFrame(
        {
            "sample": ["s1", "s2"],
            "sequence_id": ["same", "same"],
            "bin_id": ["b", "b"],
            "length": [4, 6],
        }
    )
    sources = {
        "s1": _write(tmp_path / "s1.fa", ">same\nAAAA\n"),
        "s2": _write(tmp_path / "s2.fa", ">same\nCCCCCC\n"),
    }

    result = write_fasta_bins(table, sources, tmp_path / "multi")

    assert [path.relative_to(result.directory).as_posix() for path in result.files] == [
        "s1/b.fasta",
        "s2/b.fasta",
    ]
    assert result.summary["total_length"].tolist() == [4, 6]


@pytest.mark.parametrize(
    ("mutation", "message"),
    [
        ("missing_sequence", "absent from"),
        ("length_conflict", "length conflicts"),
        ("duplicate", "repeated or overlapping"),
        ("unsafe_bin", "not portable"),
        ("reserved_bin", "not portable"),
        ("bad_length", "positive integers"),
    ],
)
def test_write_fasta_bins_rejects_inconsistent_assignments_atomically(
    tmp_path: Path, mutation: str, message: str
) -> None:
    assembly = _write(tmp_path / "assembly.fa", ">c1\nACGTRYSWK\n>c2\nAAAANN\n>c3\nNNNN\n")
    table = _assignments()
    if mutation == "missing_sequence":
        table.loc[0, "sequence_id"] = "not-there"
    elif mutation == "length_conflict":
        table.loc[0, "length"] = 99
    elif mutation == "duplicate":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif mutation == "unsafe_bin":
        table.loc[0, "bin_id"] = "../escape"
    elif mutation == "reserved_bin":
        table.loc[0, "bin_id"] = "CON.txt"
    else:
        table["length"] = table["length"].astype(float)
        table.loc[0, "length"] = 1.5
    destination = tmp_path / "must-not-exist"

    with pytest.raises(ValueError, match=message):
        write_fasta_bins(table, assembly, destination)
    assert not destination.exists()


def test_write_fasta_bins_rejects_ambiguous_sources_and_existing_destination(
    tmp_path: Path,
) -> None:
    assembly = _write(tmp_path / "assembly.fa", ">c1\nACGTRYSWK\n>c2\nAAAANN\n>c3\nNNNN\n")
    table = pd.concat([_assignments(), _assignments().assign(sample="s2")], ignore_index=True)
    with pytest.raises(ValueError, match="sample-to-FASTA mapping"):
        write_fasta_bins(table, assembly, tmp_path / "multi")
    with pytest.raises(ValueError, match="exactly cover"):
        write_fasta_bins(table, {"s1": assembly}, tmp_path / "incomplete")

    destination = tmp_path / "existing"
    destination.mkdir()
    with pytest.raises(FileExistsError, match="Refusing to replace"):
        write_fasta_bins(_assignments(), assembly, destination)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"extension": ".txt"}, "extension must be one of"),
        ({"line_width": 0}, "positive integer"),
        ({"line_width": True}, "positive integer"),
    ],
)
def test_write_fasta_bins_rejects_nonportable_output_options(
    tmp_path: Path, kwargs: dict[str, object], message: str
) -> None:
    assembly = _write(tmp_path / "assembly.fa", ">c1\nACGTRYSWK\n>c2\nAAAANN\n>c3\nNNNN\n")
    with pytest.raises(ValueError, match=message):
        write_fasta_bins(_assignments(), assembly, tmp_path / "output", **kwargs)
