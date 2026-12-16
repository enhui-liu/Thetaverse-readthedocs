#!/usr/bin/env python3
"""Enzyme workflow, chained by script — a tour of ``thetaverse.enzyme``.

The library ships building blocks, not pipelines: this script is where the
chain lives. It strings the curated ``thetaverse.enzyme`` namespace and the
generic ``pp`` / ``pl`` layers into one downstream run over the CAZy
and COG functional profiles shipped with the tutorials::

    read (enzyme-family counts + functional-category counts)
      -> pp.filter_features
      -> enzyme.functional_profile -> enzyme.category_abundance
      -> enzyme.enrichment
      -> enzyme.plot_functional_profile + pl.plot_feature_heatmap
      -> tables and figures written to the output directory

Run from the repository root::

    python examples/enzyme.py --output-dir examples/output/enzyme

Deterministic: no stochastic steps — nothing in the chain consumes ``SEED`` —
and no wall-clock input.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

import thetaverse as tv

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "tutorials" / "data"
SEED = 7


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Chain the functional-profile downstream path on the shipped tutorial cohort."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "enzyme",
        help="Where tables and figures land (default: examples/output/enzyme).",
    )
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # Land — the task namespace curates the readers.
    dbcan = tv.enzyme.read_dbcan(DATA / "results" / "dbcan")
    emapper = tv.enzyme.read_emapper(DATA / "results" / "emapper")

    # Curate.
    cazy = tv.pp.filter_features(dbcan, min_prevalence=0.3)

    # Ask.
    cazy_class = tv.enzyme.functional_profile(
        cazy, cazy.var["class"], key_added="cazy_class", inplace=False
    )
    cog_group = tv.enzyme.category_abundance(emapper, category_key="cog_group", inplace=False)
    focal = emapper.X.loc["s1"]
    s1_categories = sorted(focal[focal > 0].index)
    enr = tv.enzyme.enrichment(emapper, s1_categories, category_key="cog_group")

    # See.
    tv.enzyme.plot_functional_profile(cazy_class, save=out / "cazy_class_profile.png")
    plt.close("all")
    tv.pl.plot_feature_heatmap(cazy, save=out / "cazyme_family_heatmap.png")
    plt.close("all")

    # Export.
    cazy_class.X.to_csv(out / "cazy_class_abundance.tsv", sep="\t")
    cog_group.X.to_csv(out / "cog_group_abundance.tsv", sep="\t")

    top = enr.iloc[0]
    print(f"enzyme: {cazy.n_obs} samples x {cazy.n_vars} CAZy families (of {dbcan.n_vars} read)")
    print(
        f"  CAZy classes: {cazy_class.n_vars}; COG groups: {cog_group.n_vars} "
        f"(of {emapper.n_vars} categories)"
    )
    print(
        f"  s1 COG-group enrichment top: {top['category']} "
        f"(fold={top['fold_enrichment']:.2f}, q={top['qvalue']:.3f})"
    )
    print(
        "  wrote cazy_class_abundance.tsv, cog_group_abundance.tsv, "
        f"cazy_class_profile.png, cazyme_family_heatmap.png -> {out}"
    )


if __name__ == "__main__":
    main()
