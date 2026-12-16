"""Optional live-wheel regression checks on deterministic artificial sequences.

These check API compatibility and self-comparison invariants. They are not
biological accuracy benchmarks or evidence about reference-backed CLI tools.
"""

from __future__ import annotations

import random

import pytest

from thetaverse.external import get_bridge, verify_bridge


@pytest.fixture
def genome(tmp_path):
    rng = random.Random(9)
    sequence = "".join(rng.choices("ACGT", k=100_000))
    path = tmp_path / "toy.fna"
    path.write_text(f">first\n{sequence[:50000]}\n>second\n{sequence[50000:]}\n")
    return path


@pytest.mark.parametrize("meta", [True, False])
def test_pyrodigal_real_gene_finder_respects_mode_and_genetic_code(genome, meta):
    pytest.importorskip("pyrodigal")
    result = get_bridge("pyrodigal").find_genes(genome, meta=meta, translation_table=11)
    assert result.real_success and result.n_records > 0
    assert set(result.meta["genes_by_contig"]) == {"first", "second"}
    assert all(
        g.translation_table == 11
        for genes in result.meta["genes_by_contig"].values()
        for g in genes
    )
    proteins = genome.with_suffix(".faa")
    written = get_bridge("pyrodigal").write_proteins(genome, proteins, meta=meta)
    assert written.real_success and proteins.read_text().startswith(">first_")


@pytest.mark.parametrize("package", ["pyskani", "pyfastani"])
def test_real_ani_self_comparison_preserves_names_and_percentage(genome, package):
    pytest.importorskip(package)
    result = get_bridge(package).ani(genome, genome)
    assert result.real_success and result.n_records == 1
    row = result.meta["pairs"][0]
    assert row["query"] == row["reference"] == "toy"
    assert row["ani"] == pytest.approx(100.0, abs=0.01)


def test_real_pysylph_sketch_contains_kmers_and_both_contigs(genome):
    pytest.importorskip("pysylph")
    result = get_bridge("pysylph").sketch(genome)
    sketch = result.meta["sketch"]
    assert result.real_success and sketch.genome_size == 100_000
    assert len(sketch.kmers) > 0
    report = verify_bridge("pysylph", smoke=lambda bridge: bridge.sketch(genome))
    assert report.verified
    assert not verify_bridge("pysylph").verified


def test_real_pyhmmer_profile_search_returns_the_artificial_self_hit(tmp_path):
    pyhmmer = pytest.importorskip("pyhmmer")
    alphabet = pyhmmer.easel.Alphabet.amino()
    rng = random.Random(3)
    protein = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=150))
    digital = pyhmmer.easel.TextSequence(name=b"toy", sequence=protein).digitize(alphabet)
    hmm, _, _ = pyhmmer.plan7.Builder(alphabet).build(digital, pyhmmer.plan7.Background(alphabet))
    path = tmp_path / "toy.hmm"
    with path.open("wb") as handle:
        hmm.write(handle)
    result = get_bridge("pyhmmer").hmmsearch(path, {"toy": protein}, cpus=1)
    assert result.real_success and result.n_records == 1
    assert result.meta["hits"][0]["query"] == "toy"
