"""Exercise optional installations in CI, including native lazy I/O and Qt."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import thetaverse as tv
from thetaverse.pl.base_plot import make_tree_style


def main() -> None:
    from ete3 import Tree
    from plotly.graph_objects import Figure, Scatter

    with TemporaryDirectory(prefix="thetaverse-optional-") as directory:
        root = Path(directory)
        table = tv.datasets.toy_taxonomy(n_samples=6, n_features=8)
        store = tv.io.write_zarr(table, root / "table.zarr")
        lazy = tv.io.open_zarr(store)
        np.testing.assert_allclose(lazy.X.compute(), table.X.to_numpy())
        tv.io.write_h5ad(table, root / "table.h5ad")
        np.testing.assert_allclose(tv.io.read_h5ad(root / "table.h5ad").X, table.X)
        tree_path = root / "tree.svg"
        Tree("(A:1,B:1);").render(str(tree_path), tree_style=make_tree_style())
        assert "<svg" in tree_path.read_text()
        html_path = root / "interactive.html"
        Figure(Scatter(x=[0, 1], y=[1, 2])).write_html(html_path)
        assert html_path.stat().st_size > 0
    print("Lazy Zarr, H5AD, headless tree SVG and interactive HTML checks passed.")


if __name__ == "__main__":
    main()
