"""Import one public MAG's gene-calling and domain-search outputs without inventing samples.

This is a genome annotation example, not a metagenomic read workflow. Search
parameters and database identity must describe the actual upstream run.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

import thetaverse as tv
from thetaverse.core import ProvenanceGraph


def fingerprint(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run_case(genome, gff, proteins, domains, database, context, output):
    """Return a project, domain table and bounded interpretation report."""
    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise ValueError("choose an empty output directory")
    output.mkdir(parents=True, exist_ok=True)
    paths = {
        key: Path(value)
        for key, value in {
            "genome": genome,
            "gff": gff,
            "proteins": proteins,
            "domains": domains,
            "database": database,
        }.items()
    }
    hashes = {k: fingerprint(p) for k, p in paths.items()}
    if context["database_sha256"] != hashes["database"]:
        raise ValueError("database fingerprint does not match the declared native search")
    if (
        context["protein_sha256"] != hashes["proteins"]
        or context["domain_sha256"] != hashes["domains"]
    ):
        raise ValueError("protein/domain input does not match the recorded native run")
    if context["genome_sha256"] != hashes["genome"]:
        raise ValueError("genome input differs from the recorded native gene call")
    contig_lengths = {}
    current = None
    with paths["genome"].open() as handle:
        for line in handle:
            if line.startswith(">"):
                current = line[1:].split()[0]
                if current in contig_lengths:
                    raise ValueError("duplicate FASTA sequence identifier")
                contig_lengths[current] = 0
            elif line.strip():
                if current is None:
                    raise ValueError("sequence precedes FASTA header")
                contig_lengths[current] += len(line.strip())
    genome_id = context["genome_id"]
    contigs = pd.DataFrame(list(contig_lengths.items()), columns=["contig_id", "length"])
    membership = contigs[["contig_id"]].assign(genome_id=genome_id)
    membership.attrs["source"] = {
        "tool": "public_MAG_FASTA_membership_declaration",
        "tool_version": "not_applicable",
    }
    genes = tv.io.read_prodigal_gene_map(
        paths["gff"], paths["proteins"], tool_version=context["gene_tool_version"]
    )
    evidence = tv.cazyme.read_hmmsearch_domains(
        paths["domains"],
        genome_id=genome_id,
        tool_version=context["domain_tool_version"],
        database_version=context["database_version"],
    )
    graph = ProvenanceGraph()
    graph.add("input_mag", "raw_input", path=str(paths["genome"]), sha256=hashes["genome"])
    graph.add(
        "input_db",
        "database",
        path=str(paths["database"]),
        sha256=hashes["database"],
        version=context["database_version"],
    )
    graph.add(
        "gene_call",
        "operation",
        parents=["input_mag"],
        tool="Prodigal",
        tool_version=context["gene_tool_version"],
        parameters=context["gene_parameters"],
    )
    graph.add(
        "protein_output",
        "tool_output",
        parents=["gene_call"],
        path=str(paths["proteins"]),
        sha256=hashes["proteins"],
    )
    graph.add(
        "domain_search",
        "operation",
        parents=["protein_output", "input_db"],
        tool="hmmsearch",
        tool_version=context["domain_tool_version"],
        parameters=context["search_parameters"],
    )
    graph.add(
        "domain_output",
        "tool_output",
        parents=["domain_search"],
        path=str(paths["domains"]),
        sha256=hashes["domains"],
    )
    params = {
        "native_search": context["search_parameters"],
        "database_sha256": hashes["database"],
        "import_max_independent_evalue_exclusive": 1e-15,
        "import_min_inclusive_hmm_coverage_exclusive": 0.35,
    }
    project = tv.integrate.build_project(
        "public_mag_case",
        contigs=contigs,
        genes=genes,
        mags=pd.DataFrame({"genome_id": [genome_id]}),
        membership=membership,
        annotations={"cazyme": evidence},
        annotation_contexts={
            "cazyme": {
                "feature_type": "FunctionConcept",
                "database": "dbCAN",
                "database_version": context["database_version"],
                "source_tool": "hmmsearch",
                "tool_version": context["domain_tool_version"],
                "parameters": params,
                "input_files": [paths["proteins"]],
                "output_file": paths["domains"],
                "source_provenance_id": "domain_output",
                "assay_status": "performed",
                "score_column": "independent_evalue",
                "score_type": "independent_domain_evalue",
            }
        },
        table_sources={
            "contigs": paths["genome"],
            "genes": paths["gff"],
            "membership": paths["genome"],
            "mags": paths["genome"],
        },
        provenance_graph=graph,
        provenance_parents=["protein_output"],
        name=genome_id,
    )
    paths_table = tv.integrate.mag_feature_context(project, feature_type="FunctionConcept")
    assert len(paths_table) == len(evidence)
    id_maps = {
        kind: project.tables["id_map::" + kind].set_index("canonical_id").external_id.to_dict()
        for kind in ["GeneLocus", "Contig", "MAG", "FunctionConcept"]
    }
    paths_table["gene_external_id"] = paths_table.source_id.map(id_maps["GeneLocus"])
    paths_table["contig_external_id"] = paths_table.contig_id.map(id_maps["Contig"])
    paths_table["family"] = paths_table.feature_id.map(id_maps["FunctionConcept"])
    manual = evidence.merge(genes[["gene_id", "contig_id"]], on="gene_id", validate="many_to_one")
    independent = (
        manual[["gene_id", "contig_id", "feature_id"]]
        .sort_values(["gene_id", "contig_id", "feature_id"])
        .reset_index(drop=True)
    )
    returned = paths_table[["gene_external_id", "contig_external_id", "family"]].copy()
    returned.columns = independent.columns
    pd.testing.assert_frame_equal(
        returned.sort_values(list(returned)).reset_index(drop=True), independent
    )
    families = (
        evidence.groupby("feature_id")
        .agg(domains=("gene_id", "size"), annotated_genes=("gene_id", "nunique"))
        .sort_index()
    )
    canonical_family = {
        external: canonical for canonical, external in id_maps["FunctionConcept"].items()
    }
    mag_id = next(iter(id_maps["MAG"]))
    assay = tv.ThetaData(
        pd.DataFrame(
            [families.annotated_genes.to_numpy()],
            index=[mag_id],
            columns=[canonical_family[f] for f in families.index],
        ),
        entity_type="MAG",
        measurement_type="gene_count",
        unit="gene_copies",
        assay_type="cazyme",
    )
    assay.uns["interpretation"] = (
        "predicted annotated genes per MAG; not sample abundance or substrate activity"
    )
    project.add_tdata("cazyme_gene_counts", assay)
    evidence.to_csv(output / "passing_domains.tsv", sep="\t", index=False)
    genes.to_csv(output / "gene_map.tsv", sep="\t", index=False)
    families.to_csv(output / "family_summary.tsv", sep="\t")
    paths_table.to_csv(output / "mag_gene_cazyme_evidence.tsv", sep="\t", index=False)
    bundle = tv.io.write_project_bundle(project, output / "project")
    loaded = tv.io.read_project_bundle(bundle)
    for name in ["entities", "relations", "evidence"]:
        pd.testing.assert_frame_equal(getattr(loaded, name).table, getattr(project, name).table)
    assert loaded.provenance_graph.to_dict() == project.provenance_graph.to_dict()
    assert tv.integrate.mag_feature_context(loaded, feature_type="FunctionConcept").shape[0] == len(
        evidence
    )
    assert len(loaded.samples) == 0
    report = {
        "genome_id": genome_id,
        "n_contigs": len(contigs),
        "n_genes": len(genes),
        "bp": int(contigs.length.sum()),
        "passing_domains": len(evidence),
        "cazyme_genes": int(evidence.gene_id.nunique()),
        "cazyme_families": len(families),
        "gene_family_pairs": int(families.annotated_genes.sum()),
        "relation_paths": len(paths_table),
        "n_biological_samples": len(loaded.samples),
        "manual_join_equal": True,
        "open_bundle_roundtrip_equal": True,
        "schema_version": loaded.schema_version,
        "loss_report": loaded.validate_semantics(strict=False).to_dict(),
        "strict_complete_conformance": False,
        "input_hashes": hashes,
        "context": context,
        "scope": "one public MAG; HMM-only annotation and relation validation; not biological cohort validation",
    }
    (output / "validation.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["genome", "gff", "proteins", "domains", "database", "context", "output"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = vars(parser.parse_args())
    args["context"] = json.loads(args["context"].read_text(encoding="utf-8"))
    print(json.dumps(run_case(**args), ensure_ascii=False, indent=2))
