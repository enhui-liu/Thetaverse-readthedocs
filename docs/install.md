# Installation guide

ThetaVerse `dev` is a preliminary development line. Package metadata remains
`0.4.0` (unreleased). It requires **Python 3.12**. The core package needs NumPy,
pandas and SciPy; plotting, interchange, project bundles, composition models and
external-tool bridges are optional extras. Public package-index and documentation-site entry
points are not active yet.

## Prerequisites

- Python 3.12 on Linux, macOS or Windows.
- A local checkout. During review, obtain it from the repository owner. Remote
  repository access requires permission; the base MAG tutorial is tracked, and
  the audited review changes are committed on `yuan`. Do not assume that `main`
  or the default branch contains those changes.
- On Windows, an ASCII-only checkout path. Some readers and external tools fail
  on non-ASCII or deeply nested paths; see [troubleshooting](troubleshooting/index.ipynb).

## Install from a checkout

From the checkout root, create an isolated environment and install the minimum
for the MAG report-to-bundle tutorial:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[plot,bundle]'
python -m pip check
```

On Windows, use an ASCII-only checkout path and run the complete sequence in
PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e '.[plot,bundle]'
.\.venv\Scripts\python.exe -m pip check
```

Activate the environment with `.venv\Scripts\Activate.ps1` when desired. If
PowerShell blocks activation, invoke `.venv\Scripts\python.exe` directly.

The native CI test matrix covers the stable profile on Linux, Apple Silicon,
Intel macOS and Windows. The stable constraints select a tested dependency set
for those runners; the baseline profile is Linux-only and the latest-profile
check is Linux-only. External tool executables still need their own
platform-specific installation. Dependency profiles, Pixi and conda
environments, native acceleration and GPU setup are on the
[environment page](usage/environments.ipynb).

## Verify the installation

```python
import thetaverse as tv
from thetaverse.core.spec import THETASPEC_VERSION

print(tv.__version__)
print(THETASPEC_VERSION)
print(tv.datasets.mag_tutorial().mag_quality.shape)
```

The current checkout belongs to the `dev` preliminary line. Package metadata
remains version `0.4.0` until the owner authorizes a release tag, and the
ThetaSpec contract is `1.0`. The documented install routes use a local checkout
or a local build. A public package index release and public documentation hosting site are not yet
available.

For the synthetic MAG tutorial path, install `.[plot,bundle]`. The notebooks load
their fixture through `tv.datasets.mag_tutorial()`, so the same data are available
from an editable checkout or an installed wheel. These notebooks are a
software-contract tutorial, not an L4 reference or real-workflow pilot. The
archived public genome annotation case uses the same extras and runs no external
tools; its data redistribution terms are unresolved. The native
`examples/mag_cazyme_relations.py` route additionally requires user-supplied
genome, GFF, protein, domain and database files. Use `.[full]` for the broader CPU
scientific stack.

Start with the [tutorials](tutorials/index.md), then use the
[reading guide](usage/io.ipynb) and
[troubleshooting](troubleshooting/index.ipynb) when you bring your own reports.

## Choose extras

| Extra | Adds |
| --- | --- |
| `plot` | Matplotlib and seaborn figures |
| `bundle` | PyArrow and Zarr support for portable project bundles |
| `interactive` | Plotly views and Kaleido image export |
| `scverse` | AnnData/MuData and H5AD/H5MU interchange |
| `composition` | ANCOM-BC, Dirichlet-multinomial tests and robust CLR |
| `ordination` | scikit-bio phylogenetic metrics |
| `graph` / `leiden` / `umap` | Network clustering and embeddings |
| `ml` / `longitudinal` | Classification and repeated-measures models |
| `biom` / `qza` / `zarr` / `lazy` | Additional input and storage formats |
| `full` | The broader CPU scientific stack, including `bundle` |
| `dev` | Scientific, testing and documentation dependencies |

`full` does not include `genes`, `hmmer`, `ani`, `align`, `annotate_io` or
`pyeco`. Those optional in-process bioinformatics bridges are separate from the
external executables and reference databases; installing them does not run an
external tool. The MAG notebooks require only `plot,bundle` and run no external
tools.

For example, install the core alone with
`python -m pip install -e .`. Missing optional dependencies raise an error that
names the extra to install. The
[complete extras list](usage/environments.ipynb#optional-dependencies) also covers
tree rendering, acceleration and optional Python bioinformatics bridges.

## Build a wheel

```bash
python -m pip install build
python -m build
python -m pip install dist/thetaverse-*.whl
```

Use a clean environment when checking a built wheel. An editable install can
hide packaging omissions because it imports directly from the source tree.

## External tools and reference databases

MetaPhlAn, HUMAnN, GTDB-Tk, Bakta, CARD, dbCAN, CheckM and other executables are
installed separately. ThetaVerse readers consume their outputs; optional
adapters invoke them only when explicitly requested. See {doc}`usage/execution`
for configuration and {doc}`usage/environments` for dependency profiles, Pixi,
GPU setup and rendering requirements.

If installation or import fails, start with {doc}`troubleshooting/index`.

```{toctree}
:hidden:

Environment setup <usage/environments>
troubleshooting/index
```
