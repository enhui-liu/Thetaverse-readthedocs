# ThetaVerse tutorials

Use the [tutorial index](docs/index.md) to find an example by input or research question. Notebooks contain runnable code; run them locally to generate figures. Committed notebooks are stripped of outputs.

| Topic | Start here |
| --- | --- |
| Observation types, units, layers, and provenance | [ThetaData](docs/ThetaData/index.md) |
| Explicit relations, evidence, and exchange formats | [MuThetaData](docs/MuThetaData/index.md) |
| Shotgun workflow plans, sample profiles, MAG results and genomic evidence | [Shotgun metagenomics](docs/Metagenome-Workflows/index.md) |
| ASV tables, public cohorts, and community statistics | [Community statistics](docs/Community-Statistics/index.md) |
| Visualizing results stored in ThetaData | [Plotting](docs/Plotting/index.md) |
| Repeated measurements, co-occurrence, and classification | [Analysis extensions](docs/Analysis-Extensions/index.md) |

## Run the notebooks locally

Use Python 3.12. Run these commands from the `tutorials/` directory in the ThetaVerse checkout.

```powershell
python -m pip install -e "..[plot]" jupyterlab
python -m jupyterlab
```

Select the kernel for the Python environment where ThetaVerse is installed. If necessary, check the interpreter with `sys.executable`. Each notebook lists its requirements and writes to a separate directory under `output/`. To install the extras for the whole collection in the same environment, run:

```powershell
python -m pip install -e "..[plot,composition,scverse,graph,longitudinal,ml]"
```

The supported installation target is Python 3.12. Use the same Python 3.12 environment for the package and the notebook kernel.

## Files and data

Notebook filenames use hyphenated task names or the name of a published case. Each notebook sits under its ThetaVerse topic. For example, `profile-community-from-asv-counts.ipynb` starts from an existing ASV count table.

| Input | Contents |
| --- | --- |
| `data/counts.tsv` and `data/samples.tsv` | Synthetic fixture with 24 samples and 60 features |
| `data/amplicon/` | Synthetic 16S fixture with 18 samples, 24 ASVs, group labels, and taxonomy |
| `data/zeller_crc_*` and `data/mmuphin_crc_*` | Tables derived from published [Zeller](data/zeller_crc_UPSTREAM.md) and [MMUPHin](data/mmuphin_crc_UPSTREAM.md) data |
| `data/results/` and `data/bins/` | Existing annotation outputs and example bins |
| `data/metagenome-workflows/` | [Synthetic reports](data/metagenome-workflows/README.md) for testing shotgun result readers and summaries |
| `data/public-mag-cazyme/` | Small, checksummed tables derived from archived CAZyme annotation of one public activated-sludge MAG |

## Build the documentation preview

MyST-NB executes notebooks during the build to render their figures. Build the local HTML pages with:

```powershell
python -m pip install sphinx myst-nb
python -m sphinx -b html docs _build/html
```
