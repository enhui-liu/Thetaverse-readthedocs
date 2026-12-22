"""Software DAG tests using explicitly constructed native-output fixtures."""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.workflow import _tasks

TOOLS = [
    "fastp",
    "bowtie2-build",
    "bowtie2",
    "samtools",
    "megahit",
    "quast",
    "jgi_summarize_bam_contig_depths",
    "metabat2",
    "run_MaxBin.pl",
    "cut_up_fasta.py",
    "concoct_coverage_table.py",
    "concoct",
    "merge_cutup_clustering.py",
    "DAS_Tool",
    "checkm2",
    "gunc",
    "gtdbtk",
    "prodigal",
    "amrfinder",
    "run_dbcan",
    "genomad",
    "metaphlan",
    "humann",
]


def setup(tmp_path, profile="A", n=1):
    rows = []
    for i in range(n):
        for mate in [1, 2]:
            (tmp_path / f"{i}_{mate}.fq").write_text(f"@r/{mate}\nACGT\n+\nIIII\n")
        rows.append(
            {
                "sample_id": f"real-id-{i}",
                "reads_1": str(tmp_path / f"{i}_1.fq"),
                "reads_2": str(tmp_path / f"{i}_2.fq"),
            }
        )
    resources = {}
    for name in [
        "host_reference",
        "metaphlan_db",
        "humann_nucleotide_db",
        "humann_protein_db",
        "checkm2_db",
        "gunc_db",
        "gtdb_db",
        "amrfinder_db",
        "genomad_db",
        "dbcan_db",
        "das_db",
    ]:
        path = tmp_path / (name + ".resource")
        path.write_text("fixture resource, not a real database")
        resources[name] = path
    script = Path(__file__).parent / "fixtures/reference_cli_fixture.py"
    overrides = {name: [sys.executable, str(script), name] for name in TOOLS}
    return {
        "name": profile,
        "manifest": pd.DataFrame(rows),
        "resources": resources,
        "output_dir": tmp_path / "run",
        "executables": overrides,
        "parameters": {"metaphlan_index": "fixture_v1", "humann_unit": "RPK"},
    }


def test_a_dag_is_side_effect_free_and_humann_consumes_taxonomy(tmp_path):
    kwargs = setup(tmp_path, n=2)
    before = set(tmp_path.rglob("*"))
    workflow = tv.workflow.build_reference_workflow(**kwargs)
    assert set(tmp_path.rglob("*")) == before
    commands = {s.name: s for s in workflow.steps}
    assert "s0000.taxonomy" in commands["s0000.function"].depends_on
    assert "--taxonomic-profile" in commands["s0000.function"].argv
    assert "--offline" in commands["s0000.taxonomy"].argv
    assert all("real-id" not in str(p) for s in workflow.steps for p in s.outputs)
    assert not any("reference_environment_lock" in " ".join(s.argv) for s in workflow.steps)


def test_a_fixture_execution_aligns_samples_units_and_serializes(tmp_path):
    workflow = tv.workflow.build_reference_workflow(**setup(tmp_path, n=2))
    result = workflow.run(resume=True)
    assert result.verified
    project = tv.io.read_project_bundle(tmp_path / "run/project.thetaverse")
    assert project.samples == ["real-id-0", "real-id-1"]
    assert project["taxonomy"].unit == "percent"
    assert project["genefamilies"].unit == "RPK"
    assert project["pathcoverage"].unit == "fraction"
    assert not project.uns["full_reference_validated"]

    assert len(project.tables["reference::execution_manifests"]) == len(workflow.steps) - 1
    assert all(x.skipped for x in workflow.run(resume=True).commands.values())
    (tmp_path / "humann_nucleotide_db.resource").write_text("changed fixture database")
    partial = tv.workflow.reference_subworkflow(workflow, "s0000.function").run(resume=True)
    assert not partial.commands["s0000.function"].skipped
    assert partial.commands["s0000.taxonomy"].skipped
    assert partial.commands["s0000.qc"].skipped


def test_b_fixture_execution_builds_gene_contig_mag_annotations(tmp_path):
    workflow = tv.workflow.build_reference_workflow(**setup(tmp_path, profile="B"))
    assert workflow.run().verified
    project = tv.io.read_project_bundle(tmp_path / "run/project.thetaverse")
    entities = project.entities.table
    assert entities.entity_type.value_counts()["Sample"] == 1
    assert entities.entity_type.value_counts()["MAG"] == 1
    assert entities.entity_type.value_counts()["GeneLocus"] == 1
    assert {"binned_into", "located_on", "classified_as"} <= set(
        project.relations.table.relation_type
    )
    assert not {"predicted_host", "co_abundant_with", "overlaps"} & set(
        project.relations.table.relation_type
    )
    assert len(project.evidence.table) >= 3
    assert any("genomad" in key for key in project.tables)
    assert not project.uns["full_reference_validated"]
    payload = json.loads(workflow.steps[-1].argv[-1])
    quality = tmp_path / "run/s0000/checkm2/quality_report.tsv"
    original = quality.read_text()
    quality.write_text(original.replace("90", "NaN"))
    with pytest.raises((ValidationError, ParserError)):
        _tasks._import_b(payload)
    quality.write_text(original)


def test_subworkflow_contains_only_targets_and_ancestors(tmp_path):
    workflow = tv.workflow.build_reference_workflow(**setup(tmp_path, profile="B"))
    selected = tv.workflow.reference_subworkflow(workflow, "s0000.host.fastq")
    assert len(selected.steps) == 7
    assert all("metabat" not in s.name for s in selected.steps)
    assert selected.work_dir == workflow.work_dir
    assert selected.run().verified
    assert not (tmp_path / "run/project.thetaverse").exists()
    with pytest.raises(ValidationError):
        tv.workflow.reference_subworkflow(workflow, "missing")


@pytest.mark.parametrize(
    "fault", ["profile", "threads", "metadata", "index", "overlap", "parameter"]
)
def test_invalid_reference_contracts_fail_before_execution(tmp_path, fault):
    kwargs = setup(tmp_path)
    if fault == "profile":
        kwargs["name"] = "reference-paper"
    if fault == "threads":
        kwargs["threads"] = 0
    if fault == "metadata":
        kwargs["sample_metadata"] = pd.DataFrame({"sample_id": ["another"]})
    if fault == "index":
        kwargs["parameters"]["metaphlan_index"] = "latest"
    if fault == "overlap":
        kwargs["output_dir"] = tmp_path
    if fault == "parameter":
        kwargs["parameters"]["unknown"] = True
    with pytest.raises(ValidationError):
        tv.workflow.build_reference_workflow(**kwargs)
    assert not (tmp_path / "run").exists()


def test_maxbin_depth_is_mean_depth_not_variance_or_length(tmp_path):
    source = tmp_path / "depth.tsv"
    output = tmp_path / "maxbin.tsv"
    source.write_text(
        "contigName\tcontigLen\ttotalAvgDepth\tx.bam\tx.bam-var\nc1\t1000\t7.5\t7.5\t2\n"
    )
    _tasks._maxbin_depth({"depth": str(source), "output": str(output)})
    assert output.read_text() == "c1\t7.5\n"
    source.write_text(source.read_text().replace("7.5", "-1"))
    with pytest.raises(ValidationError):
        _tasks._maxbin_depth({"depth": str(source), "output": str(output)})


@pytest.mark.parametrize("fault", ["sequence", "duplicate", "missing"])
def test_bin_membership_rejects_fabricated_or_ambiguous_links(tmp_path, fault):
    path = tmp_path / "bin.1.fa"
    path.write_text(">c1\nACGT\n")
    contigs = {"c1": "ACGT"}
    if fault == "sequence":
        contigs["c1"] = "AAAA"
    if fault == "duplicate":
        (tmp_path / "bin.2.fa").write_text(path.read_text())
    if fault == "missing":
        contigs = {"another": "ACGT"}
    with pytest.raises(ValidationError):
        _tasks._membership(tmp_path, contigs)


def test_zero_selected_bins_refuses_false_completion(tmp_path):
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">c1\nACGT\n")
    with pytest.raises(ValidationError, match="zero MAG bins"):
        _tasks._select_bins(
            {
                "input": str(tmp_path / "empty"),
                "contigs": str(contigs),
                "output": str(tmp_path / "selected"),
            }
        )
    assert not (tmp_path / "selected").exists()


def test_capture_failure_never_persists_stdout_as_result(tmp_path):
    output = tmp_path / "result.tsv"
    with pytest.raises(ValidationError):
        _tasks._capture(
            {
                "argv": [sys.executable, "-c", "print('partial');raise SystemExit(2)"],
                "output": str(output),
            }
        )
    assert not output.exists()
