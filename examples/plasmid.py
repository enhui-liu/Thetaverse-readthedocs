#!/usr/bin/env python3
"""Plasmid workflow, chained by script — a tour of ``thetaverse.plasmid``.

The library ships building blocks, not pipelines: this script is where the
chain lives. It strings the curated ``thetaverse.plasmid`` namespace and the
generic ``pp`` / ``tl`` / ``pl`` layers into one downstream run over the
plasmid-replicon output shipped with the tutorials::

    read (plasmid-replicon hit table)
      -> pp.filter_features -> pp.presence_absence
      -> diversity.alpha_diversity (replicon richness) + pp.prevalence
      -> pl.plot_feature_heatmap + pl.plot_alpha_diversity
      -> tables and figures written to the output directory

The namespace curates only two readers: ``read_plasmidfinder`` (used here)
and ``read_genomad``, which consumes mobile-element output directories. No matching
fixture ships with the repository, so the mobile-element path is not exercised.

Run from the repository root::

    python examples/plasmid.py --output-dir examples/output/plasmid

Deterministic: no stochastic step (nothing in the chain takes a seed), no
wall-clock input.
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
        description="Chain the plasmid-replicon downstream path on the shipped tutorial cohort."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "plasmid",
        help="Where tables and figures land (default: examples/output/plasmid).",
    )
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # Land — the task namespace curates the readers.
    tdata = tv.plasmid.read_plasmidfinder(DATA / "results" / "plasmidfinder")

    # Curate.
    tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
    tdata = tv.pp.presence_absence(tdata)

    # Ask.
    tv.diversity.alpha_diversity(tdata, metric=["observed", "shannon"])
    prevalence = tv.pp.prevalence(tdata)

    # See.
    tv.pl.plot_feature_heatmap(tdata, save=out / "replicon_heatmap.png")
    plt.close("all")
    tv.pl.plot_alpha_diversity(tdata, save=out / "alpha_diversity.png")
    plt.close("all")

    # Export.
    prevalence.to_csv(out / "replicon_prevalence.tsv", sep="\t")
    tv.get_alpha_diversity(tdata).to_csv(out / "alpha_diversity.tsv", sep="\t")

    print(f"plasmid: {tdata.n_obs} samples x {tdata.n_vars} replicons")
    print(f"  replicon prevalence: {prevalence.round(3).to_dict()}")
    print(f"  replicon richness (observed): {tv.get_alpha_diversity(tdata)['observed'].to_dict()}")
    print(
        "  wrote replicon_prevalence.tsv, alpha_diversity.tsv, "
        f"replicon_heatmap.png, alpha_diversity.png -> {out}"
    )


if __name__ == "__main__":
    main()
