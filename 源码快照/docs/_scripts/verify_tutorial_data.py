#!/usr/bin/env python3
"""Verify the synthetic tutorial dataset loads through the real ThetaVerse readers.

Run from ``docs/tutorials`` (the same working directory the notebooks use, so
the relative ``data/`` paths resolve identically)::

    cd docs/tutorials
    python ../_scripts/verify_tutorial_data.py

Exits non-zero if any check fails. Regenerate the community fixtures first with
``python docs/_scripts/generate_tutorial_data.py`` and the MAG fixtures with
``python docs/_scripts/generate_mag_tutorial_data.py``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

import thetaverse as tv

FAILURES: list[str] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    status = "ok  " if condition else "FAIL"
    suffix = f" — {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")
    if not condition:
        FAILURES.append(label)


def main() -> int:
    if not Path("data/counts.tsv").exists():
        print("Run this from docs/tutorials (data/counts.tsv not found).")
        return 2

    # ------------------------------------------------------------------ #
    print("\n== 1. Abundance table + sample metadata ==")
    tdata = tv.io.read_abundance_table(
        "data/counts.tsv", sample_metadata="data/samples.tsv", assay_type="taxonomy"
    )
    check("shape is 24 samples x 60 features", tdata.shape == (24, 60), f"got {tdata.shape}")
    check(
        "obs carries group/batch/site",
        {"group", "batch", "site"} <= set(tdata.obs.columns),
        f"obs columns: {list(tdata.obs.columns)}",
    )
    check(
        "group is case x12 / ctrl x12",
        tdata.obs["group"].value_counts().to_dict() == {"case": 12, "ctrl": 12},
    )
    check("assay_type is taxonomy", tdata.assay_type == "taxonomy")

    # ------------------------------------------------------------------ #
    print("\n== 2. Per-tool readers on data/results/<tool> ==")
    readers = [
        ("read_card", tv.arg.read_card, "data/results/card"),
        ("read_dbcan", tv.enzyme.read_dbcan, "data/results/dbcan"),
        ("read_emapper", tv.enzyme.read_emapper, "data/results/emapper"),
        ("read_vfdb", tv.arg.read_vfdb, "data/results/vfdb"),
        ("read_plasmidfinder", tv.plasmid.read_plasmidfinder, "data/results/plasmidfinder"),
        ("read_gtdbtk", tv.taxonomy.read_gtdbtk, "data/results/gtdbtk"),
        ("read_bakta", tv.mag.read_bakta, "data/results/bakta"),
    ]
    for name, reader, path in readers:
        try:
            tool_tdata = reader(path)
        except Exception as exc:
            check(f"{name}({path})", False, f"{type(exc).__name__}: {exc}")
            continue
        check(
            f"{name}({path})",
            tool_tdata.n_obs > 0 and tool_tdata.n_vars > 0,
            f"shape={tool_tdata.shape}, assay_type={tool_tdata.assay_type!r}",
        )

    # raw .m8 fallback
    try:
        raw = tv.arg.read_vfdb("data/results/vfdb/raw_vfdb", table="raw")
        check(
            "read_vfdb(raw_vfdb/, table='raw')",
            raw.n_obs == 3 and raw.n_vars > 0,
            f"shape={raw.shape}, categories={list(raw.var_names)}",
        )
    except Exception as exc:
        check("read_vfdb(raw_vfdb/, table='raw')", False, f"{type(exc).__name__}: {exc}")

    # ------------------------------------------------------------------ #
    print("\n== 3. read_mtdata over the whole results directory ==")
    # Metadata shaped to the results' sample names, as in
    # tests/test_io_read_mtdata.py::metadata_frame().
    meta = pd.DataFrame(
        {
            "treatment": [
                "control",
                "antibiotic",
                "control",
                "antibiotic",
                "control",
                "antibiotic",
            ],
            "day": [0, 7, 7, 0, 7, 0],
        },
        index=pd.Index(["s1", "s2", "s3", "s4", "s5", "s6"], name="sample"),
    )
    mtdata = tv.io.read_mtdata("data/results", sample_metadata=meta)
    expected_names = ["arg", "cazyme", "cog", "gene", "plasmid", "taxonomy", "vf"]
    check(
        "all seven assays registered",
        sorted(mtdata.tdata_names) == expected_names,
        f"registered: {sorted(mtdata.tdata_names)}",
    )
    for tdata_name in mtdata.tdata_names:
        registered = mtdata[tdata_name]
        print(
            f"       {tdata_name:<10} shape={registered.shape} assay_type={registered.assay_type!r}"
        )
    check(
        "sample metadata synced only onto sample observations",
        all(
            registered.obs["treatment"].equals(meta.reindex(registered.obs_names)["treatment"])
            if registered.entity_type in {None, "Sample"}
            else "treatment" not in registered.obs
            for registered in mtdata.assays.values()
        ),
    )

    # ------------------------------------------------------------------ #
    print("\n== 4. read_mtdata over the results directory (project assembly) ==")
    project = tv.io.read_mtdata("data/results", sample_metadata=meta)
    check(
        "read_mtdata registers every assay",
        sorted(project.tdata_names) == expected_names,
        f"registered: {sorted(project.tdata_names)}",
    )
    check(
        "project metadata respects Sample versus MAG axes",
        all(
            registered.obs["treatment"].equals(meta.reindex(registered.obs_names)["treatment"])
            if registered.entity_type in {None, "Sample"}
            else "treatment" not in registered.obs
            for registered in project.assays.values()
        ),
    )

    # ------------------------------------------------------------------ #
    print("\n== 5. Downstream sanity: PERMANOVA on the counts fixture ==")
    relative = tv.pp.relative_abundance(tdata)
    tv.diversity.beta_diversity(relative, metric="braycurtis")
    result = tv.diversity.permanova(relative, group_key="group")
    print(
        f"       pseudo-F={result['test_statistic']:.2f}, "
        f"R^2={result['r_squared']:.3f}, p={result['pvalue']}"
    )
    check("PERMANOVA p < 0.05 for group", result["pvalue"] < 0.05)

    # ------------------------------------------------------------------ #
    print("\n== 6. MAG tutorial fixture universe ==")
    mag_data = Path("data/mag")
    mag_quality = tv.mag.read_mag_quality(mag_data / "mag_quality.tsv")
    mag_summary = tv.mag.summarize_mag_quality(mag_quality)
    mag_mimag = tv.mag.summarize_mimag_quality(mag_quality)
    retained_mags = tv.mag.filter_mags_by_quality(mag_quality, min_score=50.0)["genome"].tolist()
    check("MAG quality has six rows", mag_quality.shape[0] == 6, f"got {mag_quality.shape}")
    check(
        "quality tiers are 3 high / 2 medium / 1 low",
        mag_summary["quality_tier"].value_counts().to_dict()
        == {"high-screen": 3, "medium-screen": 2, "low-screen": 1},
        str(mag_summary["quality_tier"].value_counts().to_dict()),
    )
    check(
        "score filter retains MAG01, MAG02, MAG03 and MAG06",
        retained_mags == ["MAG01", "MAG02", "MAG03", "MAG06"],
        str(retained_mags),
    )
    check(
        "MIMAG marker evidence stays insufficient",
        mag_mimag["mimag_high_status"].eq("insufficient_evidence").all(),
    )

    mag_ani = tv.mag.read_ani_table(mag_data / "ani.tsv")
    mag_ani_hits = tv.mag.screen_ani_hits(mag_ani, min_ani=98.0, min_af=0.8)
    check(
        "ANI screen keeps MAG01 and MAG06",
        mag_ani_hits["query"].tolist() == ["MAG01", "MAG06"],
        str(mag_ani_hits["query"].tolist()),
    )

    mag_coverm = tv.mag.read_coverm(mag_data / "coverm_wide.tsv", method="tpm")
    mag_relative = tv.pp.relative_abundance(mag_coverm[:, retained_mags].copy(), percent=True)
    check(
        "CoverM has eight samples and six MAGs", mag_coverm.shape == (8, 6), str(mag_coverm.shape)
    )
    check("filtered abundance has eight samples and four MAGs", mag_relative.shape == (8, 4))
    check(
        "each retained sample sums to 100 percent",
        ((mag_relative.X.sum(axis=1) - 100).abs() < 1e-8).all(),
    )

    mag_taxonomy = tv.taxonomy.read_gtdbtk(mag_data / "gtdbtk.bac120.summary.tsv", rank="phylum")
    mag_bakta = tv.mag.read_bakta(mag_data / "bakta_merged.tsv", metrics=False)
    check("GTDB-Tk fixture has six MAG rows", mag_taxonomy.shape[0] == 6)
    check("Bakta fixture has six MAG rows", mag_bakta.shape[0] == 6)

    contigs = pd.read_csv(mag_data / "contigs.tsv", sep="\t")
    genes = pd.read_csv(mag_data / "genes.tsv", sep="\t")
    membership = pd.read_csv(mag_data / "membership.tsv", sep="\t")
    assemblies = pd.read_csv(mag_data / "assemblies.tsv", sep="\t")
    assembly_samples = pd.read_csv(mag_data / "assembly_samples.tsv", sep="\t")
    check("coassembly has eight contributors", len(assembly_samples) == 8)
    check(
        "contigs carry the declared assembly scope",
        set(contigs["assembly_id"]) == set(assemblies["assembly_id"]),
    )
    mags = pd.DataFrame({"genome_id": sorted(membership["genome_id"].unique())}).assign(
        assembly_id="assembly01"
    )
    evidence_parts = [
        tv.cazyme.read_dbcan_annotations(
            mag_data / "dbcan" / f"{mag}.overview.tsv",
            genome_id=mag,
            tool_version="synthetic-fixture",
            database_version="synthetic-dbcan-1",
        )
        for mag in mags["genome_id"]
    ]
    mag_evidence = pd.concat(evidence_parts, ignore_index=True)
    mag_project = tv.integrate.build_project(
        "synthetic-mag-verifier",
        samples=pd.read_csv(mag_data / "samples.tsv", sep="\t"),
        assemblies=assemblies,
        assembly_samples=assembly_samples,
        contigs=contigs,
        genes=genes,
        mags=mags,
        membership=membership,
        annotations={"cazyme": mag_evidence},
        annotation_contexts={
            "cazyme": {
                "feature_type": "FunctionConcept",
                "database": "synthetic-dbcan-fixture",
                "database_version": "synthetic-dbcan-1",
                "source_tool": "synthetic-dbcan-overview",
                "tool_version": "synthetic-fixture",
                "assay_status": "unknown",
            }
        },
    )
    mag_paths = tv.integrate.mag_feature_context(mag_project, feature_type="FunctionConcept")
    check("MAG project has twelve annotation paths", len(mag_paths) == 12, str(len(mag_paths)))
    check(
        "MAG project keeps eight samples",
        len(mag_project.samples) == 8,
        str(len(mag_project.samples)),
    )
    mag_trace = tv.integrate.trace_entity(
        mag_project, "MAG", mag_project.entities.ids("MAG")[0], max_hops=4
    )
    check(
        "MAG trace reaches assembly and samples",
        {"Assembly", "Sample"} <= set(mag_trace["entities"]["entity_type"]),
        str(sorted(mag_trace["entities"]["entity_type"].unique())),
    )

    # ------------------------------------------------------------------ #
    print()
    if FAILURES:
        print(f"{len(FAILURES)} check(s) FAILED: {FAILURES}")
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
