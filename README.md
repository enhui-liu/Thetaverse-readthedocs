# ThetaVerse tutorials

Start with the [tutorial index](docs/tasks-and-examples.md) for the core
ThetaVerse concepts, then browse the workflow tracks by research task.

The core path uses bundled synthetic fixtures and does not require an external
reference database. The [Harness guide](docs/harness.md) covers managed execution
through CLI, Web, desktop, and MCP. The [task library](docs/task-library.md)
preserves the original input-oriented notebooks and shotgun workflow guides.

## Run the notebooks locally

Use Python 3.12. Run these commands from the `tutorials/` directory inside the
ThetaVerse checkout:

```bash
python -m pip install -e "..[plot]" jupyterlab
python -m jupyterlab
```

Select the kernel for the Python environment where ThetaVerse is installed.
Each notebook writes to its own directory under `output/`. To install the extras
used by the full task library:

```bash
python -m pip install -e "..[plot,composition,scverse,graph,longitudinal,ml]"
```

## Files and data

| Input | Contents |
| --- | --- |
| `data/counts.tsv` and `data/samples.tsv` | Synthetic fixture with 24 samples and 60 features |
| `data/amplicon/` | Synthetic 16S fixture with 18 samples, 24 ASVs, group labels, and taxonomy |
| `data/zeller_crc_*` and `data/mmuphin_crc_*` | Tables derived from published Zeller and MMUPHin data |
| `data/results/` and `data/bins/` | Synthetic annotation outputs and example bins |
| `data/metagenome-workflows/` | Synthetic reports for testing shotgun readers and summaries |
| `data/public-mag-cazyme/` | Checksummed archived CAZyme tables from one public activated-sludge MAG |

The count and annotation fixtures are synthetic. The public-MAG CAZyme fixture
is a small archived subset with recorded provenance, not a new biological
validation.

## Build the documentation preview

The site uses the existing red-and-white Alabaster theme. When `thetaverse` is
available in the build environment, `myst-nb` executes all notebook and MyST
code cells (including generated tables and figures) with caching in
`.jupyter_cache/`.

```bash
python -m pip install sphinx myst-nb
python -m sphinx -n -W -b html docs _build/html
python -m http.server 8767 --bind 127.0.0.1 --directory _build/html
```

Open <http://127.0.0.1:8767/>. Generated files stay local under `_build/`.
