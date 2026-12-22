#!/usr/bin/env python3
"""Strain workflow, chained by script — a tour of ``thetaverse.strain``.

The library ships building blocks, not pipelines: this script is where the
chain lives. It strings the curated ``thetaverse.strain`` namespace and the
generic ``pp`` / ``tl`` / ``pl`` layers into one downstream run over strain
fixtures shipped with the test suite — the tutorials carry no strain results,
so reading from ``tests/data/strain`` is intentional::

    read (strain-comparison table + strain abundances)
      -> pp.relative_abundance
      -> strain.strain_distance_from_compare -> strain.strain_profile_analysis
         (popANI distance -> PCoA on the compare cohort, beta -> PCoA on the
         strain-abundance cohort)
      -> pl.distance_heatmap + pl.plot_ordination
      -> tables and figures written to the output directory

Run from the repository root::

    python examples/strain.py --output-dir examples/output/strain

Deterministic: fixed seed, no wall-clock input.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

import thetaverse as tv

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "strain"
SEED = 7


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Chain the strain-level downstream path on the shipped strain fixtures."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "strain",
        help="Where tables and figures land (default: examples/output/strain).",
    )
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # Land — the task namespace curates the readers.
    compare = tv.strain.read_instrain_compare(DATA / "comparisonsTable.tsv")
    strains = tv.strain.read_strainscan(DATA / "strainscan_abundances.tsv")

    # Curate.
    strains = tv.pp.relative_abundance(strains)

    # Ask.
    distances = tv.strain.strain_distance_from_compare(compare)
    popani = tv.strain.strain_profile_analysis(compare)
    beta = tv.strain.strain_profile_analysis(strains, metric="braycurtis")

    # See.
    tv.pl.distance_heatmap(compare, key="popANI_distance", save=out / "strain_distance_heatmap.png")
    plt.close("all")
    tv.pl.plot_ordination(strains, key="pcoa", save=out / "strain_pcoa.png")
    plt.close("all")

    # Export.
    distances.to_csv(out / "popani_distance.tsv", sep="\t")
    strains.X.to_csv(out / "strain_abundances.tsv", sep="\t")

    print(
        f"strain: {compare.n_obs} samples in the comparison table, {strains.n_vars} strains in the abundance table"
    )
    print(f"  popANI PCoA axes: {popani['pcoa'].shape[1]}; beta PCoA metric: {beta['beta_metric']}")
    print(
        f"  wrote popani_distance.tsv, strain_abundances.tsv, strain_distance_heatmap.png, strain_pcoa.png -> {out}"
    )


if __name__ == "__main__":
    main()
