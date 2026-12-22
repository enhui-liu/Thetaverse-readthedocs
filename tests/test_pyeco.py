"""In-process Python package bridges (Pyrodigal family)."""

from __future__ import annotations

from pathlib import Path

import pytest

from thetaverse.external import (
    PYECO_BRIDGES,
    available_packages,
    get_bridge,
    list_bridges,
)
from thetaverse.external._pyeco import (
    PyfastaniBridge,
    PyhmmerBridge,
    PyrodigalBridge,
    PyskaniBridge,
    PysylphBridge,
    _read_fasta_records,
)


def test_registry_keys() -> None:
    expected = {
        "pyrodigal",
        "pyrodigal_gv",
        "pyhmmer",
        "pyinfernal",
        "pyskani",
        "pyfastani",
        "pysylph",
        "pyorthoani",
        "pyfamsa",
        "pytrimal",
        "pyaragorn",
        "diced",
        "gb_io",
    }
    assert set(PYECO_BRIDGES) == expected


def test_get_bridge_unknown() -> None:
    with pytest.raises(KeyError, match="Unknown Python package bridge"):
        get_bridge("not-a-package")


@pytest.mark.parametrize("name", sorted(PYECO_BRIDGES))
def test_dry_run_describe_and_operations(name: str) -> None:
    bridge = get_bridge(name, dry_run=True)
    info = bridge.describe()
    assert info["package"] == name or info["package"] == bridge.package
    assert "available" in info
    assert isinstance(info["operations"], list) and info["operations"]
    # dry-run must not require the package to be installed
    assert bridge.dry_run is True


def test_pyrodigal_dry_run_find_genes(tmp_path: Path) -> None:
    fa = tmp_path / "c.fa"
    fa.write_text(">c1\nATGAAACCCGGGTTT\n", encoding="utf-8")
    bridge = PyrodigalBridge(dry_run=True)
    result = bridge.find_genes(fa, meta=True)
    assert result.dry_run is True
    assert result.package == "pyrodigal"
    assert bridge.provenance
    assert bridge.provenance[-1].operation.startswith("pyeco.pyrodigal")


def test_pyrodigal_dry_run_write_proteins(tmp_path: Path) -> None:
    fa = tmp_path / "c.fa"
    fa.write_text(">c1\nATGAAACCCGGGTTT\n", encoding="utf-8")
    out = tmp_path / "prot.faa"
    result = PyrodigalBridge(dry_run=True).write_proteins(fa, out)
    assert result.dry_run and result.outputs == [out]


def test_family_bridges_dry_run(tmp_path: Path) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(">g\nACGTACGTACGTACGTACGTACGTACGTACGT\n", encoding="utf-8")
    hmm = tmp_path / "x.hmm"
    hmm.write_text("HMMER3/f\n", encoding="utf-8")
    gb = tmp_path / "x.gbk"
    gb.write_text("LOCUS       x\n//\n", encoding="utf-8")

    assert PyhmmerBridge(dry_run=True).hmmsearch(hmm, fa).dry_run
    assert PyskaniBridge(dry_run=True).ani(fa, fa).dry_run
    assert PyfastaniBridge(dry_run=True).ani(fa, fa).dry_run
    many = PyfastaniBridge(dry_run=True).compare_many([fa], [fa], output=tmp_path / "ani.tsv")
    assert many.dry_run is True
    assert PysylphBridge(dry_run=True).sketch(fa).dry_run

    # Extended family
    for name, method, args in [
        ("pyrodigal_gv", "find_genes", (fa,)),
        ("pyinfernal", "cmsearch", (hmm, fa)),
        ("pyorthoani", "ani", (fa, fa)),
        ("pyfamsa", "align", (fa,)),
        ("pytrimal", "trim", (fa,)),
        ("pyaragorn", "predict", (fa,)),
        ("diced", "scan", (fa,)),
        ("gb_io", "parse", (gb,)),
    ]:
        bridge = get_bridge(name, dry_run=True)
        result = getattr(bridge, method)(*args)
        assert result.dry_run is True


def test_available_packages_and_list_bridges() -> None:
    status = available_packages()
    assert set(status) == set(PYECO_BRIDGES)
    assert all(isinstance(v, bool) for v in status.values())
    listed = list_bridges()
    assert len(listed) == len(PYECO_BRIDGES)


def test_read_fasta_records(tmp_path: Path) -> None:
    path = tmp_path / "a.fa"
    path.write_text(">seq1 desc\nAAAA\nTTTT\n>seq2\nGG\n", encoding="utf-8")
    recs = _read_fasta_records(path)
    assert recs["seq1"] == "AAAATTTT"
    assert recs["seq2"] == "GG"


def test_missing_package_raises_helpful_error() -> None:
    """Calling without dry_run raises MissingDependencyError when pkg absent."""
    from thetaverse.core.exceptions import MissingDependencyError
    from thetaverse.core.lazy import is_available

    if is_available("pyrodigal"):
        pytest.skip("pyrodigal installed in this environment")
    bridge = PyrodigalBridge(dry_run=False)
    with pytest.raises(MissingDependencyError) as excinfo:
        bridge.find_genes({"c": "ATGAAATAA"})
    assert "pyrodigal" in str(excinfo.value).lower() or "genes" in str(excinfo.value)
