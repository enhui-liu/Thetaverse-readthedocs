#!/usr/bin/env python3
"""Synthetic MAG example over the installed tutorial fixture.

The script reads quality, abundance, annotation and ANI tables from
``tv.datasets.mag_tutorial()``, restricts downstream outputs to the same
retained MAG set, and writes joinable tables and figures. It does not construct
a MuThetaData project and does not run upstream tools.

Run from the repository root::

    python examples/mag.py --output-dir examples/output/mag

Deterministic: no step in this chain takes a seed or wall-clock input.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

import thetaverse as tv

ROOT = Path(__file__).resolve().parents[1]
MIN_QUALITY_SCORE = 50.0
MIN_ANI = 98.0
MIN_AF = 0.8


def _load_task_inputs():
    """Materialize package tables so the public task readers keep their contracts."""
    data = tv.datasets.mag_tutorial()
    with TemporaryDirectory(prefix="thetaverse-mag-example-") as temporary:
        root = Path(temporary)
        data.mag_quality.to_csv(root / "mag_quality.tsv", sep="\t", index=False)
        data.coverm_wide.to_csv(root / "coverm_wide.tsv", sep="\t", index=False)
        data.bakta.to_csv(root / "bakta_merged.tsv", sep="\t", index=False)
        data.ani.to_csv(root / "ani.tsv", sep="\t", index=False)
        return (
            tv.mag.read_mag_quality(root / "mag_quality.tsv"),
            tv.mag.read_coverm(root / "coverm_wide.tsv", method="tpm"),
            tv.mag.read_bakta(root / "bakta_merged.tsv", metrics=False),
            tv.mag.read_ani_table(root / "ani.tsv"),
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the synthetic MAG example on the installed fixture."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "examples" / "output" / "mag",
        help="Where tables and figures land (default: examples/output/mag).",
    )
    args = parser.parse_args()
    out = args.output_dir
    allowed_output_root = (ROOT / "examples" / "output").resolve()
    inside_example_outputs = out.resolve().is_relative_to(allowed_output_root)
    if out.exists() and any(out.iterdir()):
        if not inside_example_outputs:
            raise ValueError("external output directory must be empty")
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)

    # Land — materialize the package tables through the task readers.
    quality, coverm, bakta, ani = _load_task_inputs()

    # Curate — one retained MAG universe for every downstream output.
    hq = tv.mag.filter_mags_by_quality(quality, min_score=MIN_QUALITY_SCORE)
    retained_mags = hq["genome"].tolist()
    coverm = coverm[:, retained_mags].copy()
    bakta = bakta[retained_mags, :].copy()
    ani = ani.loc[ani["query"].isin(retained_mags)].copy()
    coverm = tv.pp.relative_abundance(coverm, percent=True)

    # Ask.
    summary = tv.mag.summarize_mag_quality(quality)
    mimag = tv.mag.summarize_mimag_quality(quality)
    ani_hits = tv.mag.screen_ani_hits(
        ani,
        min_ani=MIN_ANI,
        min_af=MIN_AF,
    )

    # See.
    tv.mag.plot_mag_quality(quality, label_top=3, save=out / "mag_quality.png")
    plt.close("all")
    tv.pl.abundance_bar(coverm, layer="relative", save=out / "coverm_retained_mag_percent.png")
    plt.close("all")

    # Export.
    hq.to_csv(out / "mag_quality_filtered.tsv", sep="\t", index=False)
    ani_hits.to_csv(out / "ani_af_screen_hits.tsv", sep="\t", index=False)
    coverm.X.to_csv(out / "coverm_retained_mag_percent.tsv", sep="\t", index_label="sample")
    bakta.X.to_csv(
        out / "bakta_retained_mag_feature_counts.tsv",
        sep="\t",
        index_label="bin",
    )

    print(
        "synthetic MAG example (not an end-to-end MuThetaData project): "
        f"{quality.shape[0]} genomes -> {hq.shape[0]} pass quality score >= {MIN_QUALITY_SCORE:g}"
    )
    print(f"  quality tiers: {summary['quality_tier'].value_counts().to_dict()}")
    print(
        f"  MIMAG tiers: {mimag['mimag_quality_tier'].value_counts().to_dict()} (no rRNA/tRNA evidence shipped)"
    )
    print(
        f"  ANI/AF screen (ANI >= {MIN_ANI:.2f}%, AF >= {MIN_AF:.2f}): "
        f"{ani_hits.shape[0]} of {ani.shape[0]} retained query-reference pairs pass"
    )
    print(
        f"  retained outputs: abundance {coverm.n_obs} samples x {coverm.n_vars} MAGs; "
        f"annotation {bakta.n_obs} bins x {bakta.n_vars} feature classes"
    )
    print(
        "  wrote mag_quality_filtered.tsv, coverm_retained_mag_percent.tsv, "
        "bakta_retained_mag_feature_counts.tsv, ani_af_screen_hits.tsv, "
        f"mag_quality.png, coverm_retained_mag_percent.png -> {out}"
    )


if __name__ == "__main__":
    main()
