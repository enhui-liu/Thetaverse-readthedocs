"""Developer-only six constructed S3 examples with tables and auditable local specs.

All inputs are software fixtures. No biological discovery, tool execution,
reference database or inter-domain biological linkage is implied.
Run with --output pointing at a local review directory.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

import thetaverse as tv
from thetaverse.core import ThetaData


def main(output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    inputs, tables, figures = output / "inputs", output / "tables", output / "figures"
    for folder in [inputs, tables, figures]:
        folder.mkdir(exist_ok=True)
    records = []

    def write(frame, name, *, source=False):
        path = (inputs if source else tables) / (name + ".tsv")
        frame.to_csv(path, sep="\t", index=True)
        return path.relative_to(output).as_posix()

    def bar(obj, name, table_path):
        spec = tv.pl.spec("abundance_bar", top_n=min(10, obj.n_vars))
        spec_path = figures / (name + ".plotspec.json")
        spec.to_json(spec_path)
        ax = tv.pl.PlotSpec.from_json(spec_path).render(obj)
        ax.set_title(name + " constructed input")
        ax.figure.savefig(figures / (name + ".png"), dpi=160, bbox_inches="tight")
        plt.close(ax.figure)
        records.append(
            {
                "domain": name,
                "input_table": table_path,
                "plotspec": spec_path.relative_to(output).as_posix(),
                "figure": "figures/" + name + ".png",
                "observation_entity": obj.entity_type,
                "unit": obj.unit,
                "biological_validation": False,
            }
        )

    ids = pd.Index([f"s{i}" for i in range(6)])
    values = pd.DataFrame(
        [[1, 4, 0], [2, 0, 1], [3, 3, 2], [8, 0, 4], [7, 1, 2], [9, 2, 3]],
        index=ids,
        columns=["t1", "t2", "t3"],
    )
    taxa = ThetaData(
        values,
        var=pd.DataFrame({"genus": ["genus_A", "genus_A", "genus_B"]}, index=values.columns),
        entity_type="Sample",
        measurement_type="count",
        unit="read_count",
    )
    write(values, "taxon_counts", source=True)
    write(taxa.var, "taxon_annotation", source=True)
    collapsed = tv.taxon.collapse_features(taxa, by="genus")
    bar(collapsed, "taxon", write(collapsed.X, "taxon_genus_counts"))

    gene_values = values.rename(columns={"t1": "g1", "t2": "g2", "t3": "g3"})
    genes = ThetaData(
        gene_values, entity_type="Sample", measurement_type="count", unit="read_count"
    )
    mapping = pd.DataFrame(
        {
            "source_id": ["g1", "g1", "g2", "g3"],
            "feature_id": ["K00001", "K00002", "K00002", "K00003"],
            "weight": [1, 1, 1, 1],
        }
    )
    write(gene_values, "gene_counts", source=True)
    write(mapping, "function_mapping", source=True)
    function = tv.function.project_annotations(
        genes,
        mapping,
        input_unit="read_count",
        output_unit="allocated_read_count",
        allocation="fractional",
    )
    bar(function, "function", write(function.X, "function_allocated_counts"))
    module_calls = pd.DataFrame(
        {"entity_id": ["m1", "m1", "m2"], "ko": ["K00001", "K00002", "K00001"]}
    )
    module_definition = pd.DataFrame(
        {
            "module_id": ["fixture_module"] * 3,
            "step_id": ["step1", "step1", "step2"],
            "ko": ["K00001", "K00003", "K00002"],
        }
    )
    write(module_calls, "module_calls", source=True)
    write(module_definition, "module_definition", source=True)
    write(
        tv.function.module_step_coverage(
            module_calls,
            module_definition,
            screened_entities=["m1", "m2"],
            database_version="fixture-1",
        ),
        "module_step_coverage",
    )

    quality = pd.DataFrame(
        {"genome": ["m1", "m2", "m3"], "completeness": [95, 60, 49], "contamination": [1, 2, 0]}
    )
    write(quality, "mag_quality", source=True)
    write(tv.mag.filter_mags_by_quality(quality), "mag_screen")
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.scatter(quality.completeness, quality.contamination, color="#31688e")
    for row in quality.itertuples():
        ax.annotate(
            row.genome,
            (row.completeness, row.contamination),
            xytext=(4, 5),
            textcoords="offset points",
        )
    ax.set(
        xlabel="estimated completeness (%)",
        ylabel="estimated contamination (%)",
        title="MAG constructed input",
    )
    fig.tight_layout()
    fig.savefig(figures / "mag.png", dpi=160)
    plt.close(fig)
    records.append(
        {
            "domain": "mag",
            "input_table": "inputs/mag_quality.tsv",
            "output_table": "tables/mag_screen.tsv",
            "renderer": "scatter",
            "parameters": {"score": "completeness - 5 * contamination", "min_score": 50},
            "figure": "figures/mag.png",
            "biological_validation": False,
        }
    )

    hits = pd.DataFrame(
        {
            "sample_id": ["s0", "s0", "s1"],
            "locus_id": ["a/g1", "a/g1", "b/g1"],
            "native_id": ["x", "y", "x"],
            "database": ["D1", "D2", "D1"],
            "database_version": ["1"] * 3,
            "evidence_id": ["e1", "e2", "e3"],
        }
    )
    crosswalk = pd.DataFrame(
        {
            "database": ["D1", "D2"],
            "database_version": ["1", "1"],
            "native_id": ["x", "y"],
            "aro_id": ["ARO:3000001"] * 2,
            "drug_class": ["fixture-class"] * 2,
            "mechanism": [pd.NA, pd.NA],
        }
    )
    write(hits, "arg_hits", source=True)
    write(crosswalk, "arg_mapping", source=True)
    resolved = tv.arg.resolve_arg_ontology(hits, crosswalk, ontology_version="fixture-1")
    write(resolved, "arg_resolved")
    counts = tv.arg.arg_locus_counts(resolved, screened_samples=list(ids))
    bar(counts, "arg", write(counts.X, "arg_distinct_loci"))

    gene_intervals = pd.DataFrame(
        {
            "genome_id": ["m1", "m1"],
            "contig_id": ["c1"] * 2,
            "gene_id": ["g1", "g2"],
            "start": [0, 10],
            "end": [10, 20],
            "coordinate_system": ["0-based-half-open"] * 2,
            "evidence_id": ["gene-e1", "gene-e2"],
        }
    )
    native_element = pd.DataFrame(
        {
            "genome_id": ["m1"],
            "contig_id": ["c1"],
            "element_id": ["element1"],
            "start": [6],
            "end": [10],
            "evidence_id": ["element-e1"],
        }
    )
    write(gene_intervals, "mge_gene_intervals", source=True)
    write(native_element, "mge_native_element", source=True)
    elements = tv.mge.normalize_element_intervals(
        native_element, coordinate_system="1-based-inclusive"
    )
    links = tv.mge.link_gene_elements(gene_intervals, elements, min_overlap=0.5)
    write(elements, "mge_normalized")
    write(links, "mge_interval_links")
    fig, ax = plt.subplots(figsize=(6, 3))
    for i, row in enumerate(gene_intervals.itertuples()):
        ax.broken_barh([(row.start, row.end - row.start)], (i - 0.2, 0.4), facecolors="#31688e")
    row = elements.iloc[0]
    ax.broken_barh([(row.start, row.end - row.start)], (1.8, 0.4), facecolors="#d17c46")
    ax.set(
        yticks=[0, 1, 2],
        yticklabels=["g1", "g2", "element1"],
        xlabel="genomic position, 0-based half-open",
        title="MGE constructed intervals",
    )
    fig.tight_layout()
    fig.savefig(figures / "mge.png", dpi=160)
    plt.close(fig)
    records.append(
        {
            "domain": "mge",
            "input_table": ["inputs/mge_gene_intervals.tsv", "inputs/mge_native_element.tsv"],
            "output_table": "tables/mge_interval_links.tsv",
            "renderer": "interval bars",
            "parameters": {"min_overlap": 0.5, "coordinate_system": "0-based-half-open"},
            "figure": "figures/mge.png",
            "biological_validation": False,
        }
    )

    evidence = pd.DataFrame(
        {
            "genome_id": ["m1"] * 4,
            "gene_id": ["g1", "g1", "g1", "g2"],
            "family": ["GH5", "GH5", "GH5", "GT2"],
            "evidence_method": ["HMMER", "HMMER", "DIAMOND", "HMMER"],
            "domain_start": [1, 30, np.nan, 1],
            "domain_end": [20, 50, np.nan, 15],
        }
    )
    write(evidence, "cazyme_evidence", source=True)
    summary = tv.cazyme.summarize_cazyme_evidence(evidence)
    summary_path = write(summary, "cazyme_family_evidence")
    family_matrix = summary.pivot(index="genome_id", columns="family", values="n_genes").fillna(0)
    cazyme = ThetaData(
        family_matrix,
        entity_type="MAG",
        measurement_type="distinct_annotated_genes",
        unit="gene_family_count",
    )
    bar(cazyme, "cazyme", summary_path)
    cgc = pd.DataFrame(
        {"genome_id": ["m1"] * 2, "cluster_id": ["c1|CGC1"] * 2, "gene_id": ["g1", "g2"]}
    )
    substrate = pd.DataFrame(
        {
            "genome_id": ["m1"] * 2,
            "entity_id": ["c1|CGC1"] * 2,
            "feature_id": ["cellulose", "xylan"],
            "evidence_method": ["PUL-homology", "subfamily-vote"],
        }
    )
    write(cgc, "cgc_genes", source=True)
    write(substrate, "substrate_predictions", source=True)
    write(tv.cazyme.cgc_substrate_context(cgc, substrate), "cgc_substrate_context")
    inventory = [
        {
            "path": p.relative_to(output).as_posix(),
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
        }
        for p in sorted(output.rglob("*"))
        if p.is_file() and p.name != "figure_manifest.json"
    ]
    manifest = {
        "data_kind": "constructed software fixtures",
        "biological_validation": False,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "figures": records,
        "files": inventory,
    }
    (output / "figure_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {"figures": len(records), "files": len(inventory), "biological_validation": False}
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    main(parser.parse_args().output)
