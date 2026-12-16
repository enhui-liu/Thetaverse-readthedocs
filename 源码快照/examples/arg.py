#!/usr/bin/env python3
"""Resistome workflow, chained by script — a tour of ``thetaverse.arg``.

The library ships building blocks, not pipelines: this script is where the
chain lives. It strings the curated ``thetaverse.arg`` namespace and the
generic ``pp`` / ``tl`` / ``pl`` layers into one downstream run over the
resistance and virulence screens shipped with the tutorials::

    read (resistance hits via arg.read_card, virulence hits via arg.read_vfdb)
      -> arg.harmonize_arg on the raw resistance report
      -> pp.filter_features
      -> diversity.alpha_diversity -> enzyme.category_abundance -> diversity.beta_diversity -> ordination.pcoa
      -> pl.plot_feature_heatmap + pl.plot_ordination + arg.card.plot_card_summary
      -> tables and figures written to the output directory

The virulence read is the counterpart of the resistome: only a
prevalence summary is taken from it here.

Run from the repository root::

    python examples/arg.py --output-dir examples/output/arg

Deterministic: no stochastic steps, no wall-clock input.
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
        description="Chain the resistome (ARG) downstream path on the shipped tutorial cohort."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "arg",
        help="Where tables and figures land (default: examples/output/arg).",
    )
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # Land — the task namespace curates the readers and the harmonizer.
    card = tv.arg.read_card(DATA / "results" / "card")
    vfdb = tv.arg.read_vfdb(DATA / "results" / "vfdb")
    harmonized = tv.arg.harmonize_arg({"rgi": DATA / "results" / "card" / "card_hits.tsv"})

    # Curate — drop ARGs seen in a single sample only.
    card = tv.pp.filter_features(card, min_samples=2)

    # Ask.
    tv.diversity.alpha_diversity(card, metric=["shannon", "observed"])
    mech = tv.enzyme.category_abundance(card, category_key="resistance_mechanism")
    tv.diversity.beta_diversity(card, metric="braycurtis")
    tv.ordination.pcoa(card, distance_key="braycurtis")

    # See.
    tv.pl.plot_feature_heatmap(mech, save=out / "arg_mechanism_heatmap.png")
    plt.close("all")
    tv.pl.plot_ordination(card, key="pcoa", save=out / "arg_pcoa.png")
    plt.close("all")
    card_counts = tv.arg.card.load_card_counts(DATA / "results" / "card" / "card_counts.tsv")
    card_figs = tv.arg.card.plot_card_summary(card_counts, out)
    plt.close("all")

    # Export.
    harmonized.to_csv(out / "harmonized_card_hits.tsv", sep="\t", index=False)
    tv.get_alpha_diversity(card).to_csv(out / "arg_alpha_diversity.tsv", sep="\t")
    mech.X.to_csv(out / "card_mechanism_abundance.tsv", sep="\t")

    print(f"arg: {card.n_obs} samples x {card.n_vars} ARGs (post-filter)")
    print(f"  harmonized resistance hits: {len(harmonized)}")
    print(f"  virulence categories read: {vfdb.n_vars} across {vfdb.n_obs} samples")
    print(f"  resistance summary figures: {sorted(p.name for p in card_figs.values())}")
    print(
        "  wrote harmonized_card_hits.tsv, arg_alpha_diversity.tsv, "
        f"card_mechanism_abundance.tsv, arg_mechanism_heatmap.png, arg_pcoa.png -> {out}"
    )


if __name__ == "__main__":
    main()
