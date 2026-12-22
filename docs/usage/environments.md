# Environment setup

ThetaVerse `dev` is a preliminary development line and package metadata remains
`0.4.0` (unreleased). Public package-index and documentation-site entry points are not active
yet. For the first installation, follow {doc}`../install`. This page covers
version selection, optional dependencies and advanced setup.

## Dependency profiles

Python 3.12 is required. Core dependency floors are NumPy 1.26.4,
pandas 2.2.3 and SciPy 1.13.1.

| Profile | Selection | Native CI jobs |
| --- | --- | --- |
| Stable | `constraints/python312-stable.txt`; full scientific extras | Linux, Apple Silicon, Intel macOS and Windows |
| Baseline | `constraints/python312-baseline.txt`; NumPy 1.26, pandas 2.2, AnnData 0.10 and Zarr 2 | Linux; core, plotting, ML and interchange |
| Latest | Current releases; full scientific extras | Linux dependency-drift check |

Constraints select versions; install the desired extras alongside them:

```bash
python -m pip install -c constraints/python312-stable.txt -e '.[full]'
python -m pip check
```

Use the baseline with `.[test,plot,ml,longitudinal,qza]`. Composition needs
NumPy 2 and lazy I/O needs AnnData 0.13.4+, so those features use the full
stable/latest profiles. Older AnnData/Zarr 2 and current AnnData/Zarr 3 are
tested as pairs; use the matching profile when changing versions.

On Intel macOS, stable constraints select NumPy 2.3.5, Numba 0.62.1 and
llvmlite 0.45.1. Numba stopped publishing Intel macOS wheels after 0.62;
see its [support change](https://numba.readthedocs.io/en/stable/release/0.63.0-notes.html#deprecation-of-macos-x86-64-intel-support).
The UMAP extra also bounds Numba for unconstrained Intel Mac installs.

Cross-platform CI checks dependency bounds and target wheel availability.
Native jobs check execution and preserve resolved versions and test reports.

## Optional dependencies

Extras load when their features are called. Missing dependencies report the
extra to install.

| Extra | Enables |
| --- | --- |
| `plot` | Static Matplotlib/seaborn figures |
| `bundle` | PyArrow and Zarr support for portable project bundles |
| `interactive` | Plotly views and Kaleido image export |
| `tree` | ETE3/PyQt5 tree rendering |
| `ordination` | scikit-bio phylogenetic metrics |
| `composition` | ANCOM-BC, Dirichlet-multinomial tests and robust CLR |
| `graph` | NetworkX graph clustering |
| `leiden` | igraph/Leiden clustering |
| `umap` | UMAP from sample-distance matrices |
| `ml` | scikit-learn classifiers and evaluation |
| `longitudinal` | statsmodels repeated-measures models |
| `scverse` | AnnData/MuData interchange |
| `zarr` | AnnData-compatible Zarr reads/writes |
| `lazy` | AnnData, Dask and xarray lazy Zarr access |
| `biom` | HDF5 BIOM; JSON BIOM is available in the core |
| `qza` | BIOM-backed QZA feature tables |
| `accel` | Optional Cython kernels |
| `full` | Scientific, plotting, interchange, bundle and acceleration extras above |
| `dev` | Full scientific stack, tests and documentation tools |

The MAG notebooks have an intended minimum of `plot,bundle`:

```bash
python -m pip install -e '.[plot,bundle]'
```

CI installs the broader `full` stack on several jobs to exercise interactions;
that is not the tutorial's minimum dependency set. `full` does not include
`genes`, `hmmer`, `ani`, `align`, `annotate_io` or `pyeco`.

For optional Python bioinformatics bridges (`genes`, `hmmer`, `ani`,
`align`, `annotate_io`, or their `pyeco` bundle), see {doc}`execution`.
These in-process packages are separate from external executables and databases;
installing them does not run an external tool.

## Pixi and conda

Use the checked-in Pixi lock from the repository root:

```bash
pixi install --locked
pixi run pip-check
pixi run check-imports
pixi run test-optional
```

The lock targets Linux x86-64, macOS Intel and Apple Silicon; native Windows is
covered by the pip CI matrix rather than this Pixi lock. Resolution and
native execution are separate checks. Pixi supplies Qt and its shared
libraries from conda and sets `PYTHONNOUSERSITE=1` to isolate user packages.

Alternatively, create the conda environment:

```bash
conda env create -f environment.yml
conda activate thetaverse
```

Use the conda/Pixi environment directly. Nesting a pip venv inside its Python
can mix Qt/font libraries from different prefixes.

## Native acceleration

Cython kernels use the buffer protocol and need no NumPy headers or C ABI
pin. CI exercises the same compiled wheel with NumPy 1 and 2. The library
also runs with pure Python/NumPy kernels when compilation is unavailable.

```python
from thetaverse._accel import backend

print(backend())  # "cython" or "python"
```

To rebuild in a source checkout:

```bash
python -m pip install -e '.[accel]' setuptools
python setup.py build_ext --inplace
```

## GPU setup

GPU support is an optional extension outside the dev MAG-first tutorial. It
requires separately installed CuPy and, optionally, cuML/RMM for your CUDA
driver. No target-hardware performance claim is made. Enable GPU kernels
explicitly:

```python
import thetaverse as tv
from thetaverse.core import MissingDependencyError

tdata = tv.datasets.toy_taxonomy()
try:
    tv.settings.gpu_init()
except MissingDependencyError as error:
    print(error)  # printed when CuPy is not installed, as on this machine
print(tv.settings.gpu_info())
tv.diversity.alpha_diversity(tdata, metric="shannon")
tv.settings.cpu_init()
```

Dense PCA also accepts `accelerator="gpu"` (CuPy) or `"cuml"`.
GPU UMAP needs cuML. Sparse/chunked operations use CPU paths unless a
supported GPU path is requested explicitly. Inspect `tv.settings.gpu_info()`
for the active backend.

## Rendering

On a headless machine, use `MPLBACKEND=Agg` for Matplotlib and
`QT_QPA_PLATFORM=offscreen` for ETE tree rendering. Qt still needs the OS
graphics/font libraries. Plotly HTML needs no browser; Kaleido image export
requires Chrome/Chromium, installable explicitly with `plotly_get_chrome`.

From a full source checkout, test actual I/O and rendering with:

```bash
QT_QPA_PLATFORM=offscreen python .github/scripts/check_optional_features.py
```

For dependency or import errors, see {doc}`../troubleshooting/index`.
