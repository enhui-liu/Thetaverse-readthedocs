#!/usr/bin/env python3
"""Taxonomy workflow, chained by script — a tour of ``thetaverse.taxonomy``.

The library ships building blocks, not pipelines: this script is where the
chain lives. It strings the curated ``thetaverse.taxonomy`` namespace and the
generic ``pp`` / ``tl`` / ``pl`` layers into one downstream run over the
taxonomic profile shipped with the tutorials::

    read (abundance table + taxonomy summary)
      -> pp.filter_features -> pp.relative_abundance
      -> diversity.alpha_diversity -> diversity.beta_diversity -> ordination.pcoa -> diversity.permanova
      -> pl.plot_ordination + taxonomy.plot_taxa_barplot
      -> tables and figures written to the output directory

Run from the repository root::

    python examples/taxonomy.py --output-dir examples/output/taxonomy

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
DATA = ROOT / "docs" / "tutorials" / "data"
SEED = 7


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Chain the taxonomic-profile downstream path on the shipped tutorial cohort."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "taxonomy",
        help="Where tables and figures land (default: examples/output/taxonomy).",
    )
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    # Land — the task namespace curates the readers.
    gtdbtk = tv.taxonomy.read_gtdbtk(DATA / "results" / "gtdbtk")
    tdata = tv.io.read_abundance_table(
        DATA / "counts.tsv",
        sample_metadata=DATA / "samples.tsv",
        assay_type="taxonomy",
    )
    tdata.var["taxonomy"] = tdata.var.index

    # Curate.
    tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
    tdata = tv.pp.relative_abundance(tdata)

    # Ask.
    tv.diversity.alpha_diversity(tdata, metric=["shannon", "observed"])
    beta = tv.diversity.beta_diversity(tdata, metric="braycurtis")
    tv.ordination.pcoa(tdata, distance_key="braycurtis")
    permanova = tv.diversity.permanova(
        tdata, group_key="group", distance_key="braycurtis", seed=SEED
    )

    # See.
    tv.pl.plot_ordination(tdata, key="pcoa", color="group", save=out / "pcoa.png")
    plt.close("all")
    tv.taxonomy.plot_taxa_barplot(
        tdata, rank="phylum", group_key="group", save=out / "taxa_barplot.png"
    )
    plt.close("all")

    # Export.
    tv.get_alpha_diversity(tdata).to_csv(out / "alpha_diversity.tsv", sep="\t")
    beta.to_csv(out / "braycurtis.tsv", sep="\t")
    tv.taxonomy.split_taxonomy(tdata.var.index).to_csv(out / "feature_taxonomy.tsv", sep="\t")

    print(f"taxonomy: {tdata.n_obs} samples x {tdata.n_vars} features")
    print(f"  taxonomy records read: {gtdbtk.n_obs}")
    print(f"  PERMANOVA (group): {dict(permanova)}")
    print(
        f"  wrote alpha_diversity.tsv, braycurtis.tsv, feature_taxonomy.tsv, pcoa.png, taxa_barplot.png -> {out}"
    )


if __name__ == "__main__":
    main()
