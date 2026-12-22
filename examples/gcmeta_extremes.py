"""Offline cross-extreme-environment catalogue example.

Supply the five official *_all_MAGs.metainfo.txt downloads. This example does
not download multi-GB MAG archives, infer missing functions, or convert biome
labels into quantitative environmental measurements.
"""

from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path

import pandas as pd

import thetaverse as tv

PAPER_LOCAL_SPECIES = {
    "Acid Habitat": 2680,
    "Cold Habitat": 4375,
    "Hot Habitat": 4003,
    "Pressure Habitat": 5342,
    "Saline-alkaline Habitat": 3487,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--source-url", default="https://gcmeta.wdcm.org/download")
    parser.add_argument("--release", default=None)
    parser.add_argument(
        "--md5",
        type=Path,
        nargs="*",
        default=None,
        help="Archive sidecars are recorded, not verified without the archives",
    )
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        parser.error("choose an empty output directory to preserve previous evidence")
    args.output.mkdir(parents=True, exist_ok=True)
    catalogue = tv.catalogue.from_gcmeta(
        args.metadata,
        md5=args.md5,
        source_url=args.source_url,
        release=args.release,
        conflicts="preserve",
    )
    result = tv.catalogue.compare_biomes(catalogue, missing="exclude")
    summary = result.summary.copy()
    if "catalogue_species_cluster" in catalogue.memberships:
        summary["catalogue_local_species_clusters"] = catalogue.memberships.groupby(
            "catalogue_name"
        ).catalogue_species_cluster.nunique()
    summary["paper_local_species_clusters"] = summary.index.map(PAPER_LOCAL_SPECIES)
    summary["matches_paper_local_count"] = (
        summary.catalogue_local_species_clusters.eq(summary.paper_local_species_clusters)
        if "catalogue_local_species_clusters" in summary
        else False
    )
    summary.to_csv(args.output / "catalogue_summary.tsv", sep="\t")
    result.presence.to_csv(args.output / "global_species_presence.tsv", sep="\t")
    result.pairwise.to_csv(args.output / "pairwise_species_overlap.tsv", sep="\t", index=False)
    catalogue.annotation_status().to_csv(
        args.output / "annotation_status.tsv", sep="\t", index=False
    )
    catalogue.genomes.reset_index().to_csv(args.output / "genomes.tsv", sep="\t", index=False)
    catalogue.metadata_records.to_csv(args.output / "metadata_records.tsv", sep="\t", index=False)
    catalogue.metadata_conflicts.to_csv(
        args.output / "metadata_conflicts.tsv", sep="\t", index=False
    )
    pd.DataFrame({"genome_id": list(result.shared_mags)}).to_csv(
        args.output / "shared_mags_all_groups.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [(group, genome) for group, genomes in result.unique_mags.items() for genome in genomes],
        columns=["catalogue_name", "genome_id"],
    ).to_csv(args.output / "unique_mags.tsv", sep="\t", index=False)
    project = catalogue.to_mtdata()
    project_path = tv.io.save_mtdata(project, args.output / "catalogue")
    (args.output / "loss_report.json").write_text(
        json.dumps(project.validate_semantics(strict=False).to_dict(), indent=2), encoding="utf-8"
    )
    # Read back a real saved project, not merely an in-memory reconstruction.
    restored = tv.catalogue.Catalogue.from_mtdata(tv.io.load_mtdata(project_path))
    if set(restored.genomes.index) != set(catalogue.genomes.index):
        raise RuntimeError("catalogue persistence changed genome identities")
    status = {
        "schema": "thetaverse.gcmeta-extremes/v1",
        "framework_role": "interoperability_case_not_primary_scientific_case",
        "thetaspec_schema": project.schema_version,
        "n_biological_samples": len(project.samples),
        "n_shared_mags_all_groups": len(result.shared_mags),
        "formal_L3_L4_support_claimed": False,
        "runtime": {
            "python": platform.python_version(),
            "thetaverse": tv.__version__,
            "pandas": pd.__version__,
        },
        "n_genomes": len(catalogue.genomes),
        "n_catalogue_memberships": len(catalogue.memberships),
        "n_conflicting_genomes": catalogue.metadata_conflicts.genome_id.nunique(),
        "n_excluded_global_cluster_genomes": int(
            catalogue.genomes.global_species_cluster.isna().sum()
        ),
        "conflict_policy": "preserve all source records; disputed shared values missing; exclude unresolved global clusters",
        "scope": "metadata and supplied global species-cluster identities only",
        "paper_check": "Figure 4A catalogue-local species counts, not functional findings",
        "n_shared_global_clusters_all_groups": len(result.shared),
        "functions": dict.fromkeys(
            ["arg", "mge", "cazyme", "bgc", "defense", "vf", "ko"], "not_imported"
        ),
        "quantitative_environmental_measurements": "not_imported",
        "biological_superiority_validated": False,
        "sequence_archives_verified": False,
        "roundtrip_genome_ids_preserved": True,
        "source": catalogue.source,
    }
    (args.output / "analysis_scope.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
    print(summary.to_string())
    print(f"Saved {len(catalogue.genomes)} genomes and explicit scope to {args.output}")


if __name__ == "__main__":
    main()
