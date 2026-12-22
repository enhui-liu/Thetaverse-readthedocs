# Example dataset

The tutorials run on data that ship with the repository or with the package.
Four kinds are used, and each notebook names the one it reads. Synthetic tables
were composed for the tutorials and were not produced by the tools whose report
formats they follow. Published-cohort tables are attributed on this page and in
the note beside each file. This page loads every group and prints its size, so a
result in a tutorial can be traced back to its input.

```python
from pathlib import Path

import pandas as pd
import thetaverse as tv

ROOT = next(
    (
        folder
        for folder in (Path.cwd(), *Path.cwd().parents)
        if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
    ),
    None,
)
if ROOT is None:
    raise RuntimeError("Run this notebook from inside the ThetaVerse checkout.")
DATA = ROOT / "docs" / "tutorials" / "data"
FLOW = ROOT / "tutorials" / "data" / "metagenome-workflows"
NATIVE = ROOT / "tests" / "data" / "annotations"

tables = sorted(path.name for path in DATA.iterdir() if path.is_file())
print(f"tutorial tables: {len(tables)} files in docs/tutorials/data")
print("\n".join(f"  {name}" for name in tables))
```

## Synthetic count table

The community tutorials share one count table with lineage-named features and a
sample sheet with a group, a batch and a site label. It is generated with a
fixed seed by `docs/_scripts/generate_tutorial_data.py`, so the table can be
regenerated and checked.

```python
counts = pd.read_csv(DATA / "counts.tsv", sep="\t", index_col=0)
samples = pd.read_csv(DATA / "samples.tsv", sep="\t", index_col=0)
print(
    f"counts: {counts.shape[0]} features by {counts.shape[1]} samples, "
    f"smallest value {counts.min().min()}, zeros {int((counts == 0).to_numpy().sum())}"
)
print(
    samples["group"].value_counts().to_dict(),
    samples["batch"].value_counts().to_dict(),
    samples["site"].value_counts().to_dict(),
)
counts.iloc[:4, :4]
```

## Synthetic tool-output reports

The `results` folder holds small tables in the layout of seven report types.
The generic directory reader finds each table and returns one assay per report
type on six shared samples.

```python
reports = tv.io.read_mtdata(DATA / "results")
for name, assay in reports.mod.items():
    print(f"{name:<10} {assay.shape}  assay_type={assay.assay_type}")
reports.mod["arg"]
```

## Packaged MAG fixture

The MAG report-to-bundle tutorials read `tv.datasets.mag_tutorial()`. The
loader returns one dataclass whose tables share consistent identifiers, and it
verifies every file against the checksums in the manifest before returning.

```python
mag = tv.datasets.mag_tutorial()
print("manifest status:", mag.manifest["status"])
for name in (
    "samples",
    "assemblies",
    "assembly_samples",
    "mag_quality",
    "coverm_wide",
    "taxonomy",
    "ani",
    "contigs",
    "genes",
    "membership",
    "bakta",
):
    print(f"{name:<18} {getattr(mag, name).shape}")
print("dbcan", {key: value.shape for key, value in mag.dbcan.items()})
mag.mag_quality
```

## Toy objects

Three loaders build small objects in memory for smoke checks and short examples.

```python
toy = tv.datasets.toy_taxonomy()
print("toy_taxonomy", toy.shape, toy.obs["group"].value_counts().to_dict(), list(toy.var.columns))
print("toy_mtdata", {name: assay.shape for name, assay in tv.datasets.toy_mtdata().mod.items()})
print("toy_counts", tv.datasets.toy_counts().shape)
```

## Published cohorts

Two tables come from published studies and are redistributed with attribution.
`zeller_crc_features.tsv` holds the species-level stool profiles of the Zeller
2014 colorectal cancer study, with its sample metadata. `mmuphin_crc_*` holds
species-level relative abundance and metadata for five public colorectal cancer
studies. The notes `zeller_crc_UPSTREAM.md` and `mmuphin_crc_UPSTREAM.md` beside
the tables record the source, the licence and the primary publication.

```python
zeller = tv.io.read_abundance_table(
    DATA / "zeller_crc_features.tsv", sample_metadata=DATA / "zeller_crc_samples.tsv"
)
print("Zeller 2014:", zeller.shape, zeller.obs["study_condition"].value_counts().to_dict())

five_samples = pd.read_csv(DATA / "mmuphin_crc_samples.tsv", sep="\t")
five_features = pd.read_csv(DATA / "mmuphin_crc_features.tsv", sep="\t", index_col=0)
print("five studies:", five_features.shape, "features by samples")
print(five_samples["study_id"].value_counts().to_string())
five_samples["study_condition"].value_counts()
```

## Shotgun workflow fixtures

The repository-root tutorial collection reads a second fixture folder. Its
manifest marks every file as synthetic teaching data.

```python
for path in sorted(FLOW.rglob("*.tsv")):
    frame = pd.read_csv(path, sep="\t")
    print(f"{path.relative_to(FLOW).as_posix():<45} {frame.shape[0]:>2} rows  {len(frame.columns)} columns")
```

## Native annotation fixtures

Three small upstream test outputs check file-layout compatibility of the
annotation readers. Their README records the upstream commit of each file.

```python
for name in ("defensefinder.systems.tsv", "gecco.clusters.tsv"):
    frame = pd.read_csv(NATIVE / name, sep="\t")
    print(name, frame.shape, list(frame.columns)[:6])
lines = (NATIVE / "eggnog_native.annotations").read_text(encoding="utf-8").splitlines()
print("eggnog_native.annotations:", len(lines), "lines;", lines[4][:60], "...")
```

## What the data can and cannot show

A synthetic table demonstrates a format, an object contract and an analysis
path. A passing reader or a reproducible figure on these tables is a software
result. It is not real-tool equivalence, genome recovery quality or biological
validation. The published cohorts support the analyses shown in their notebooks
and are not redistributed as a study dataset of their own.

```{toctree}
:hidden:

External resources <external_resources>
```
