"""S0/S1 boundary regression and local fault injection, not biological validation."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.external import Checkm2Runner, ToolRunner
from thetaverse.io._shared import long_to_tdata, wide_to_tdata
from thetaverse.taxonomy._metaphlan import read_metaphlan_chunked

FIXTURES = Path(__file__).parent / "data" / "s0_s1"


def test_golden_entity_measurement_and_serialized_roundtrip(tmp_path):
    expected = json.loads((FIXTURES / "expected.json").read_text())
    mag = tv.taxon.read_gtdbtk(FIXTURES / "gtdbtk.bac120.summary.tsv")
    taxon = tv.taxon.read_metaphlan(FIXTURES / "merged_metaphlan.tsv", level="s")
    assert mag.entity_type == "MAG"
    assert mag.measurement_type == "presence_absence"
    assert mag.unit == "presence_absence"
    assert mag.obs["external_id"].tolist() == expected["gtdb_external_ids"]
    assert taxon.entity_type == "Sample"
    assert taxon.unit == "percent"
    np.testing.assert_array_equal(taxon.X.to_numpy(), expected["taxonomy_matrix"])
    project = tv.MuThetaData({"mag_taxonomy": mag, "taxonomy": taxon})
    assert project.samples == expected["samples"]
    path = tv.io.save_mtdata(project, tmp_path / "golden")
    restored = tv.io.load_mtdata(path)
    assert restored.samples == expected["samples"]
    assert restored["mag_taxonomy"].entity_type == "MAG"
    assert restored["taxonomy"].uns["reader_contract"] == taxon.uns["reader_contract"]
    fields = {x["field"] for x in taxon.uns["loss_report"]["issues"]}
    assert {"tool_version", "database_version"} <= fields


@pytest.mark.parametrize("bad", ["not-a-number", "", "NaN", "inf", "-1", "101"])
@pytest.mark.parametrize("stream", [False, True])
def test_metaphlan_rejects_invalid_or_missing_quantities(tmp_path, bad, stream):
    path = tmp_path / "profile.tsv"
    path.write_text(f"clade_name\tS1\nd__Bacteria|s__species\t{bad}\n")
    with pytest.raises(ParserError):
        if stream:
            list(read_metaphlan_chunked(path, level="s", chunksize=1))
        else:
            tv.taxon.read_metaphlan(path, level="s")


def test_metaphlan_native_header_rank_and_chunk_agreement():
    path = FIXTURES / "native_metaphlan.tsv"
    eager = tv.taxon.read_metaphlan(
        path, level="s", tool_version="fixture-only", database_version="fixture-db"
    )
    chunks = list(
        read_metaphlan_chunked(
            path, level="s", chunksize=1, tool_version="fixture-only", database_version="fixture-db"
        )
    )
    pd.testing.assert_frame_equal(pd.concat([c.X for c in chunks], axis=1), eager.X)
    assert eager.obs_names.tolist() == ["native_metaphlan"]
    assert eager.var_names.tolist() == ["d__Bacteria|s__species"]
    assert not eager.uns["loss_report"]["issues"]
    assert (
        eager.uns["reader_contract"]["sources"][0]["sha256"]
        == hashlib.sha256(path.read_bytes()).hexdigest()
    )


def test_duplicate_source_columns_are_rejected_before_pandas_mangling(tmp_path):
    path = tmp_path / "gtdb.tsv"
    path.write_text("user_genome\tclassification\tclassification\nM\td__Bacteria\td__Archaea\n")
    with pytest.raises(ParserError, match="duplicate source columns"):
        tv.taxon.read_gtdbtk(path)


def test_coverm_bare_headers_do_not_invent_units(tmp_path):
    path = tmp_path / "coverm.tsv"
    path.write_text("Genome\tS1\nM\t3\n")
    assert tv.mag.read_coverm(path).unit == "unknown"
    path.write_text("Genome\tS1 TPM\nM\t3\n")
    assert tv.mag.read_coverm(path).unit == "TPM"


def test_coverm_colliding_metric_sample_columns_are_not_concatenated(tmp_path):
    path = tmp_path / "coverm.tsv"
    path.write_text("Genome\tS1 TPM\tS1_tpm\nM\t2\t3\n")
    with pytest.raises(ParserError, match="duplicate CoverM sample"):
        tv.mag.read_coverm(path)


@pytest.mark.parametrize("layout", ["long", "wide", "dbcan", "coverm", "tpm", "humann", "generic"])
def test_numeric_text_never_becomes_zero(tmp_path, layout):
    path = tmp_path / "bad_genefamilies.tsv"
    with pytest.raises((ParserError, ValidationError)):
        if layout == "long":
            long_to_tdata(
                pd.DataFrame({"sample": ["S1"], "feature": ["f"], "value": ["bad"]}),
                sample_col="sample",
                feature_col="feature",
                value_col="value",
            )
        elif layout == "wide":
            wide_to_tdata(pd.DataFrame({"f": [1, "bad"]}, index=["S1", "S2"]))
        elif layout == "dbcan":
            path.write_text("sample\tfamily\tcount\nS1\tGH1\tbad\n")
            tv.cazyme.read_dbcan(path)
        elif layout == "coverm":
            path.write_text("Genome\tS1 TPM\nf1\tbad\n")
            tv.mag.read_coverm(path)
        elif layout == "tpm":
            path.write_text("Gene\tS1\nf1\tbad\n")
            tv.mag.read_gene_tpm(path)
        elif layout == "humann":
            path.write_text("# Gene Family\tS1\nf1\tbad\n")
            tv.function.read_humann(path)
        else:
            path.write_text("sample\tf1\nS1\t1\nS2\tbad\n")
            tv.io.read_abundance_table(path, orientation="samples_are_rows")


def test_missing_shared_values_and_explicit_zero_are_distinct():
    data = wide_to_tdata(pd.DataFrame({"f": [0.0, np.nan]}, index=["searched", "unmeasured"]))
    assert data.X.loc["searched", "f"] == 0
    assert pd.isna(data.X.loc["unmeasured", "f"])


def test_humann_unknown_units_and_explicit_units(tmp_path):
    path = tmp_path / "S1_genefamilies.tsv"
    path.write_text("# Gene Family\tS1\nf1\t2.5\n")
    data = tv.function.read_humann(path)
    assert data.unit == "unknown"
    assert "unit" in {i["field"] for i in data.uns["loss_report"]["issues"]}
    known = tv.function.read_humann(
        path, unit="CPM", tool_version="fixture", database_version="fixture"
    )
    assert known.unit == "CPM" and not known.uns["loss_report"]["issues"]
    with pytest.raises(ValidationError, match="incomplete"):
        tv.MuThetaData({"function": data}).validate_semantics()
    path.write_text("# Gene Family\tS1\nf1\t\n")
    with pytest.raises(ParserError):
        tv.function.read_humann(path)


def test_gtdb_normalization_collision_is_rejected(tmp_path):
    path = tmp_path / "summary.tsv"
    path.write_text(
        "user_genome\tclassification\n/a/MAG.fa\td__Bacteria;p__P\n/b/MAG.fna\td__Bacteria;p__P\n"
    )
    with pytest.raises(ParserError, match="same bin"):
        tv.taxon.read_gtdbtk(path)


def test_explicit_entity_store_retains_strict_integrity():
    data = tv.taxon.read_gtdbtk(FIXTURES / "gtdbtk.bac120.summary.tsv")
    entities = pd.DataFrame({"entity_type": ["MAG"], "entity_id": ["different_MAG"]})
    project = tv.MuThetaData({"gtdb": data}, entities=entities)
    with pytest.raises(ValidationError, match="dangling"):
        project.validate_semantics(strict=False)


def test_generic_caller_unit_entity_and_chunked_contract(tmp_path):
    path = tmp_path / "values.tsv"
    path.write_text("sample\tf1\nfasta_bin\t3\n")
    kwargs = {
        "orientation": "samples_are_rows",
        "entity_type": "MAG",
        "measurement_type": "gene_count",
        "unit": "gene_copies",
    }
    eager = tv.io.read_abundance_table(path, **kwargs)
    chunked = tv.io.read_abundance_table_chunked(path, chunksize=1, **kwargs)
    assert eager.entity_type == chunked.entity_type == "MAG"
    assert eager.unit == chunked.unit == "gene_copies"
    assert tv.MuThetaData({"counts": eager}).samples == []
    with pytest.raises(ValidationError, match="incompatible"):
        tv.io.read_abundance_table(
            path, entity_type="Sample", measurement_type="relative_abundance", unit="TPM"
        )


def test_functional_genome_rows_and_explicit_cazyme_entity(tmp_path):
    emapper = tmp_path / "eggnog_hits.tsv"
    emapper.write_text("genome\tCOG_category\nMAG_A\tJ\n")
    cog = tv.function.read_emapper(emapper)
    assert cog.entity_type == "MAG"
    assert tv.MuThetaData({"cog": cog}).samples == []
    dbcan = tmp_path / "dbcan_hits.tsv"
    dbcan.write_text("sample\tfamily\tcount\nMAG_A\tGH1\t1\n")
    cazyme = tv.cazyme.read_dbcan(
        dbcan, entity_type="MAG", tool_version="fixture", database_version="fixture"
    )
    assert cazyme.entity_type == "MAG" and cazyme.unit == "hits"
    assert not cazyme.uns["loss_report"]["issues"]
    assert tv.MuThetaData({"cazyme": cazyme}).samples == []


def test_amrfinder_preserves_method_without_inventing_mechanism():
    raw = pd.DataFrame(
        {"Element symbol": ["FIXTURE"], "Method": ["EXACT"], "Element subtype": ["AMR"]}
    )
    out = tv.arg.harmonize_arg({"amrfinderplus": raw})
    from thetaverse.arg._arg import HARMONIZED_COLUMNS

    assert out.columns.tolist() == list(HARMONIZED_COLUMNS)
    assert pd.isna(out.resistance_mechanism.iloc[0])
    assert out.attrs["detection_evidence"][0] == {
        "detection_method": "EXACT",
        "element_subtype": "AMR",
    }
    extended = tv.arg.harmonize_arg({"amrfinderplus": raw}, include_evidence_columns=True)
    assert extended.detection_method.iloc[0] == "EXACT"


def test_id_rewrite_keeps_original_headers_sequences_and_mapping(tmp_path):
    path = tmp_path / "MAG1.fa"
    path.write_text(">native_A description of gene context\nACGT\n>native_B\nTTAA\n")
    original = path.read_bytes()
    assert tv.mag.tag_contig_ids(tmp_path) == [path]
    mapping = pd.read_csv(tmp_path / "MAG1.fa.id_map.tsv", sep="\t")
    assert mapping.original_id.tolist() == ["native_A", "native_B"]
    assert mapping.new_id.tolist() == ["MAG1_1", "MAG1_2"]
    assert mapping.original_header.iloc[0] == "native_A description of gene context"
    assert mapping.source_sha256.iloc[0] == hashlib.sha256(original).hexdigest()
    assert path.read_text() == ">MAG1_1\nACGT\n>MAG1_2\nTTAA\n"
    assert tv.mag.tag_contig_ids(tmp_path) == [path]
    assert pd.read_csv(tmp_path / "MAG1.fa.id_map.tsv", sep="\t").equals(mapping)


def test_id_rewrite_prevalidates_all_inputs(tmp_path):
    good = tmp_path / "a.fa"
    good.write_text(">a\nACGT\n")
    (tmp_path / "b.fa").write_text(">same\nA\n>same\nT\n")
    with pytest.raises(ValidationError, match="duplicate"):
        tv.mag.tag_contig_ids(tmp_path)
    assert good.read_text() == ">a\nACGT\n"


def test_id_rewrite_noninplace_preserves_source(tmp_path):
    path = tmp_path / "M.fa"
    path.write_text(">external description\nATGC\n")
    original = path.read_bytes()
    dest = tv.mag.tag_contig_ids(tmp_path, inplace=False)[0]
    assert path.read_bytes() == original
    assert dest.name == "M.tagged.fa"
    assert dest.with_name(dest.name + ".id_map.tsv").is_file()


def test_manifest_failure_injection_real_local_process(tmp_path, monkeypatch):
    """A Python copy process tests cache identity, not biological software fidelity."""
    from thetaverse.core import spec

    source = tmp_path / "input.txt"
    database = tmp_path / "database"
    database.mkdir()
    db = database / "reference.txt"
    output = tmp_path / "result.txt"
    source.write_text("A")
    db.write_text("B")
    runner = ToolRunner(executable=sys.executable, resume=True, manifest_dir=tmp_path / "cache")
    argv = [
        sys.executable,
        "-c",
        "from pathlib import Path; import sys; Path(sys.argv[3]).write_text(Path(sys.argv[1]).read_text()+Path(sys.argv[2]).read_text())",
        str(source),
        str(db),
        str(output),
    ]

    def run():
        return runner.run(argv, inputs=[source], database_inputs=[database], outputs=[output])

    assert run().executed
    assert run().manifest_verified
    db.write_text("C")
    assert run().executed and output.read_text() == "AC"
    assert run().manifest_verified
    output.write_text("corrupt")
    assert run().executed and output.read_text() == "AC"
    source.write_text("D")
    assert run().executed and output.read_text() == "DC"
    assert run().manifest_verified
    monkeypatch.setattr(spec, "THETASPEC_VERSION", "fixture-schema-change")
    assert run().executed
    assert run().manifest_verified
    argv[2] += "; # changed parameter"
    assert run().executed
    manifest = run().manifest_path
    manifest.write_text("{broken")
    assert run().executed


def test_manifest_detects_same_path_executable_replacement(tmp_path, monkeypatch):
    """Mocked process isolates binary fingerprint behavior on Windows and POSIX."""
    executable = tmp_path / "fake_tool"
    executable.write_bytes(b"version A")
    output = tmp_path / "out"
    calls = []

    class Runner(ToolRunner):
        version_args = ()

    def execute(argv, **kwargs):
        calls.append(argv)
        output.write_text("fixture")
        return subprocess.CompletedProcess(argv, 0, "", "")

    monkeypatch.setattr(subprocess, "run", execute)
    runner = Runner(executable=executable, resume=True, manifest_dir=tmp_path / "cache")
    argv = [str(executable)]
    assert runner.run(argv, outputs=[output]).executed
    assert runner.run(argv, outputs=[output]).manifest_verified
    executable.write_bytes(b"version B")
    assert runner.run(argv, outputs=[output]).executed
    assert len(calls) == 2


def test_executable_change_refreshes_cached_version_metadata(tmp_path, monkeypatch):
    executable = tmp_path / "tool"
    executable.write_text("fixture version A")
    output = tmp_path / "out"

    def execute(argv, **kwargs):
        if "--version" in argv:
            return subprocess.CompletedProcess(argv, 0, executable.read_text(), "")
        output.write_text("fixture")
        return subprocess.CompletedProcess(argv, 0, "", "")

    monkeypatch.setattr(subprocess, "run", execute)
    runner = ToolRunner(executable=executable, resume=True, manifest_dir=tmp_path / "cache")
    first = runner.run([str(executable)], outputs=[output])
    assert json.loads(first.manifest_path.read_text())["tool_version"] == "fixture version A"
    executable.write_text("fixture version B")
    second = runner.run([str(executable)], outputs=[output])
    assert second.executed
    assert json.loads(second.manifest_path.read_text())["tool_version"] == "fixture version B"


@pytest.mark.parametrize("tool", ["diamond", "blastp", "hmmsearch"])
def test_search_adapters_track_database_content_and_secondary_outputs(tmp_path, monkeypatch, tool):
    from thetaverse.external import RUNNERS

    query = tmp_path / "query.faa"
    query.write_text(">q\nMKK\n")
    prefix = tmp_path / "database"
    db = tmp_path / (
        "database.hmm"
        if tool == "hmmsearch"
        else "database.dmnd"
        if tool == "diamond"
        else "database.pin"
    )
    db.write_text("fixture reference A")
    output = tmp_path / "result.tsv"
    domains = tmp_path / "domains.tsv"
    calls = []

    class Runner(RUNNERS[tool]):
        version_args = ()

    def execute(argv, **kwargs):
        calls.append(argv)
        output.write_text("fixture hit")
        domains.write_text("fixture domain")
        return subprocess.CompletedProcess(argv, 0, "", "")

    monkeypatch.setattr(subprocess, "run", execute)
    runner = Runner(executable=sys.executable, resume=True, manifest_dir=tmp_path / "cache")

    def run():
        return (
            runner.search(db, query, output, domtblout=domains)
            if tool == "hmmsearch"
            else runner.search(query, prefix, output)
        )

    assert run().executed
    assert run().manifest_verified
    db.write_text("fixture reference B")
    assert run().executed
    if tool == "hmmsearch":
        domains.write_text("corrupt domain")
        assert run().executed
    assert len(calls) == (3 if tool == "hmmsearch" else 2)


def test_explicit_incomplete_dependency_flag_refuses_verified_reuse(tmp_path):
    output = tmp_path / "out"
    runner = ToolRunner(executable=sys.executable, resume=True, manifest_dir=tmp_path / "cache")
    argv = [
        sys.executable,
        "-c",
        "from pathlib import Path; import sys; Path(sys.argv[1]).write_text('fixture')",
        str(output),
    ]
    for _ in range(2):
        assert runner.run(argv, outputs=[output], cache_dependencies_complete=False).executed


def test_unresolved_database_cannot_be_verified_cache_hit(tmp_path):
    class Runner(ToolRunner):
        database = "card"
        version_args = ()

    output = tmp_path / "out"
    runner = Runner(executable=sys.executable, resume=True, manifest_dir=tmp_path / "cache")
    argv = [
        sys.executable,
        "-c",
        "from pathlib import Path; import sys; Path(sys.argv[1]).write_text('fixture')",
        str(output),
    ]
    assert runner.run(argv, outputs=[output]).executed
    assert runner.run(argv, outputs=[output]).executed


def test_legacy_resume_is_explicitly_unverified(tmp_path, caplog):
    output = tmp_path / "out"
    output.write_text("old")
    runner = ToolRunner(executable=sys.executable, resume=True)
    result = runner.run([sys.executable, "-c", "pass"], outputs=[output])
    assert result.skipped and not result.manifest_verified and not result.real_success
    assert "unverified" in caplog.text


def test_checkm2_declares_resolved_database_in_cache(tmp_path, monkeypatch):
    """A mocked CheckM2 output tests adapter dependency declaration only."""
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "M.fa").write_text(">c\nATGC\n")
    db = tmp_path / "database.dmnd"
    db.write_text("A")
    out = tmp_path / "output"

    class Runner(Checkm2Runner):
        version_args = ()

    def execute(argv, **kwargs):
        out.mkdir(exist_ok=True)
        (out / "quality_report.tsv").write_text("Name\tCompleteness\tContamination\nM\t90\t1\n")
        return subprocess.CompletedProcess(argv, 0, "", "")

    monkeypatch.setattr(subprocess, "run", execute)
    runner = Runner(executable=sys.executable, resume=True, manifest_dir=tmp_path / "cache")
    assert runner.assess(bins, out, database_path=db).executed
    assert runner.assess(bins, out, database_path=db).manifest_verified
    db.write_text("B")
    result = runner.assess(bins, out, database_path=db)
    assert result.executed
    manifest = json.loads(result.manifest_path.read_text())
    assert str(db.resolve()) in manifest["inputs"]


def test_dbcan_pcoa_matches_independent_centered_gram(tmp_path):
    from scipy.spatial.distance import pdist, squareform

    from thetaverse.pl.dbcan import run_ordinations

    # Euclidean geometry after equal-sum normalization, three non-collinear points.
    data = pd.DataFrame([[3, 0, 1], [0, 3, 1], [1, 1, 2]], index=["a", "b", "c"])
    output = run_ordinations(data, tmp_path, distance="euclidean")
    coordinates = pd.read_csv(output["pcoa_coords"], sep="\t", index_col=0).to_numpy()
    distances = squareform(pdist(data.div(data.sum(axis=1), axis=0), metric="euclidean"))
    center = np.eye(3) - np.ones((3, 3)) / 3
    expected = -0.5 * center @ distances**2 @ center
    np.testing.assert_allclose(coordinates @ coordinates.T, expected, atol=1e-12)
    assert "PCoA" in output["pcoa"].read_text(encoding="utf-8")
