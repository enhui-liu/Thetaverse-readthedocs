"""Synthetic microbiome-shaped assays used as drop-in demos."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..core.muthetadata import MuThetaData
from ..core.thetadata import ThetaData

__all__ = ["toy_taxonomy", "toy_mtdata", "toy_counts"]


def toy_taxonomy(
    n_samples: int = 20,
    n_features: int = 40,
    *,
    n_groups: int = 2,
    effect_size: float = 6.0,
    seed: int = 0,
    name: str = "toy_taxonomy",
) -> ThetaData:
    """Return a small taxonomy-like count tdata with a planted group signal.

    Samples are split evenly across ``n_groups`` (labelled ``group_0`` …).
    The first sixth of features are enriched in ``group_0`` by ``effect_size``,
    so diversity, ordination and differential-abundance demos have something
    real to recover.

    Parameters
    ----------
    n_samples, n_features
        Assay shape (samples × features).
    n_groups
        Number of balanced groups in ``obs["group"]``. Must divide
        ``n_samples`` evenly for a clean split; remainder samples join the
        last group.
    effect_size
        Multiplier applied to the planted features in the first group.
    seed
        RNG seed for reproducibility.
    name
        Stored on the returned :class:`~thetaverse.core.ThetaData`.

    Returns
    -------
    ThetaData
        ``assay_type="taxonomy"`` with lineage-like feature names and a
        ``group`` column in ``obs``.
    """
    if n_samples < 2:
        raise ValueError("n_samples must be at least 2")
    if n_features < 2:
        raise ValueError("n_features must be at least 2")
    if n_groups < 1:
        raise ValueError("n_groups must be at least 1")

    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_samples)]
    features = [
        f"d__Bacteria;p__P{i % 4};c__C{i % 6};o__O{i % 8};f__F{i % 10};g__G{i:03d}"
        for i in range(n_features)
    ]

    counts = pd.DataFrame(
        rng.negative_binomial(8, 0.3, size=(n_samples, n_features)).astype(float),
        index=samples,
        columns=features,
    )

    # Balanced group labels; remainder samples fall into the last group.
    base = n_samples // n_groups
    labels: list[str] = []
    for g in range(n_groups):
        size = base if g < n_groups - 1 else n_samples - base * (n_groups - 1)
        labels.extend([f"group_{g}"] * size)
    obs = pd.DataFrame({"group": labels}, index=samples)

    n_enriched = max(1, n_features // 6)
    first_group = obs.index[obs["group"] == "group_0"]
    if len(first_group) and effect_size != 1.0:
        counts.loc[first_group, features[:n_enriched]] *= effect_size

    var = pd.DataFrame(
        {
            "phylum": [f"P{i % 4}" for i in range(n_features)],
            "genus": [f"G{i:03d}" for i in range(n_features)],
        },
        index=features,
    )

    return ThetaData(
        counts,
        obs=obs,
        var=var,
        assay_type="taxonomy",
        name=name,
    )


def toy_mtdata(
    n_samples: int = 16,
    *,
    seed: int = 0,
    name: str = "toy_mtdata",
) -> MuThetaData:
    """Return a multi-assay project over a shared sample space.

    Includes a taxonomy tdata and a smaller ARG-like feature table that share
    the same samples and ``group`` labels — enough to exercise
    :func:`~thetaverse.integrate.correlate_tdata` and MuData conversion without
    real annotation output.
    """
    taxonomy = toy_taxonomy(n_samples=n_samples, n_features=30, seed=seed, name="taxonomy")
    rng = np.random.default_rng(seed + 1)
    n_arg = 12
    arg_features = [f"ARO:{1000 + i}" for i in range(n_arg)]
    arg_counts = pd.DataFrame(
        rng.poisson(2, size=(n_samples, n_arg)).astype(float),
        index=taxonomy.obs_names,
        columns=arg_features,
    )
    # Plant a weak co-signal with taxonomy group_0.
    first = taxonomy.obs.index[taxonomy.obs["group"] == "group_0"]
    arg_counts.loc[first, arg_features[:3]] += 4.0
    arg = ThetaData(
        arg_counts,
        obs=taxonomy.obs.copy(),
        var=pd.DataFrame(
            {"drug_class": (["beta-lactam", "aminoglycoside"] * (n_arg // 2 + 1))[:n_arg]},
            index=arg_features,
        ),
        assay_type="arg",
        name="arg",
    )

    mtdata = MuThetaData(name=name)
    mtdata.add_tdata("taxonomy", taxonomy)
    mtdata.add_tdata("arg", arg)
    mtdata.sample_metadata = taxonomy.obs.copy()
    mtdata.sync_sample_metadata()
    return mtdata


def toy_counts(
    n_samples: int = 24,
    n_features: int = 50,
    *,
    depth: int = 5000,
    seed: int = 0,
    name: str = "toy_counts",
) -> ThetaData:
    """Return integer count data with uneven sequencing depths.

    Useful for rarefaction demos. Depths vary around ``depth``; the first half
    of samples are ``group_0`` and are slightly richer in the first features.
    """
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_samples)]
    features = [f"OTU{i:03d}" for i in range(n_features)]
    # Dirichlet compositions, then multinomial sequencing
    base = rng.dirichlet(np.ones(n_features) * 0.5, size=n_samples)
    base[: n_samples // 2, : max(1, n_features // 8)] *= 3.0
    base = base / base.sum(axis=1, keepdims=True)
    depths = rng.integers(max(100, depth // 3), depth * 2, size=n_samples)
    counts = np.vstack([rng.multinomial(int(d), base[i]) for i, d in enumerate(depths)]).astype(
        float
    )
    obs = pd.DataFrame(
        {
            "group": ["group_0"] * (n_samples // 2) + ["group_1"] * (n_samples - n_samples // 2),
            "depth": depths,
        },
        index=samples,
    )
    return ThetaData(
        pd.DataFrame(counts, index=samples, columns=features),
        obs=obs,
        assay_type="taxonomy",
        name=name,
    )
