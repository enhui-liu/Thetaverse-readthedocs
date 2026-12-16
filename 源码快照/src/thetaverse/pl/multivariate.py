"""Multivariate / ordination plotting helpers: PCA, PCoA, NMDS.

These are small wrappers that return transformed coordinates (DataFrame)
and optionally save simple scatter plots.
"""

from __future__ import annotations

import pandas as pd


def run_pca(counts: pd.DataFrame, n_components: int = 2) -> tuple[pd.DataFrame, object]:
    try:
        import matplotlib.pyplot as plt
        from sklearn.decomposition import PCA
    except Exception as exc:
        raise RuntimeError("run_pca requires scikit-learn and matplotlib") from exc

    X = counts.fillna(0).values
    pca = PCA(n_components=n_components)
    coords = pca.fit_transform(X)
    cols = [f"PC{i + 1}" for i in range(coords.shape[1])]
    df = pd.DataFrame(coords, index=counts.index, columns=cols)

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(df.iloc[:, 0], df.iloc[:, 1])
    ax.set_xlabel(cols[0])
    ax.set_ylabel(cols[1])
    return df, fig


def run_pcoa(counts: pd.DataFrame, n_components: int = 2) -> tuple[pd.DataFrame, object]:
    # Try scikit-bio PCoA, fallback to classical MDS using sklearn
    try:
        import matplotlib.pyplot as plt
        from skbio.stats.ordination import pcoa as skbio_pcoa
    except Exception:
        # fallback
        try:
            import matplotlib.pyplot as plt
            from sklearn.manifold import MDS
        except Exception as exc:
            raise RuntimeError("run_pcoa requires scikit-bio or scikit-learn + matplotlib") from exc
    # Operate on bins (rows of `counts`) so coordinates correspond to bins
    mat = counts.fillna(0)
    try:
        res = skbio_pcoa(mat)
        coords = res.samples.iloc[:, :n_components]
    except Exception:
        mds = MDS(n_components=n_components, dissimilarity="euclidean", random_state=0)
        coords = pd.DataFrame(
            mds.fit_transform(mat.values),
            index=mat.index,
            columns=[f"PC{i + 1}" for i in range(n_components)],
        )

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(coords.iloc[:, 0], coords.iloc[:, 1])
    return coords, fig


def run_nmds(counts: pd.DataFrame, n_components: int = 2) -> tuple[pd.DataFrame, object]:
    try:
        import matplotlib.pyplot as plt
        from sklearn.manifold import MDS
    except Exception as exc:
        raise RuntimeError("run_nmds requires scikit-learn and matplotlib") from exc

    X = counts.fillna(0).values
    mds = MDS(n_components=n_components, metric=False, dissimilarity="euclidean", random_state=0)
    coords = mds.fit_transform(X)
    df = pd.DataFrame(
        coords, index=counts.index, columns=[f"NMDS{i + 1}" for i in range(n_components)]
    )
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(df.iloc[:, 0], df.iloc[:, 1])
    return df, fig
