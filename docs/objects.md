---
jupytext:
  formats: md:myst
  text_representation:
    extension: .md
    format_name: myst
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# Data model and objects

`ThetaData` is the single-assay container. `MuThetaData` is the project container
for several assays plus entities, relations, evidence, and file artifacts.
Understanding these slots makes every later analysis easier to inspect.

```{code-cell} ipython3
:tags: [remove-cell]

import os
from pathlib import Path

from IPython.display import display

cwd = Path.cwd().resolve()
ROOT = next(
    p
    for p in (cwd, *cwd.parents)
    if (p / "data" / "counts.tsv").is_file() and (p / "docs").is_dir()
)
os.chdir(ROOT)
```

## ThetaData slots

| Slot | Shape | Purpose |
| --- | --- | --- |
| `X` | observations × features | Active matrix used by the next operation |
| `obs` | one row per observation | Observation metadata and per-observation results such as alpha diversity |
| `var` | one row per feature | Feature metadata such as taxonomy or gene function |
| `layers` | observations × features | Alternative matrices: raw counts, relative abundance, CLR, and more |
| `obsm` | one row per observation | Observation embeddings such as PCoA coordinates |
| `obsp` | observations × observations | Pairwise matrices such as Bray–Curtis distances |
| `uns` | named entries | Test tables, variance explained, settings, and other unstructured results |
| `provenance` | ordered records | Operation names, parameters, timestamps, and software versions |

The matrix is always oriented observations × features inside `ThetaData`. For
sample-level assays, the observations are samples; genome-resolved assays may
instead use MAGs or other declared entity types.

## Load and inspect the fixture

```{code-cell} ipython3
import thetaverse as tv
from thetaverse.pp import RAW_LAYER

taxa = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
)

print(taxa)
print(taxa.shape)
display(taxa.X.iloc[:3, :3])
display(taxa.obs.head(3))
display(taxa.var.head(3))
```

`obs_names` are observation IDs and `var_names` are feature IDs. Both must be
unique. Axis-checked assignments fail loudly when a layer or result table is
misaligned.

## Layers preserve the analysis history

Transforms in `thetaverse.pp` return a new object by default. The first transform
stores the input matrix under the reserved layer name `RAW_LAYER` (`"counts"`).

```{code-cell} ipython3
taxa = tv.pp.relative_abundance(taxa)
taxa = tv.pp.clr(taxa)

print(sorted(taxa.layers))
print(taxa.X.equals(taxa.get_matrix(layer="clr")))
display(taxa.get_matrix(layer="relative").sum(axis=1).head().to_frame("row_sum"))
display(taxa.get_matrix(layer=RAW_LAYER).loc["S01"].iloc[:3].to_frame())
```

Use `get_matrix(layer=...)` rather than reaching into a representation
implicitly. The active matrix `X` changes; the raw counts remain available.

## Derived results live next to the matrix

```{code-cell} ipython3
tv.diversity.beta_diversity(taxa, metric="braycurtis", layer=RAW_LAYER)
tv.ordination.pcoa(taxa)
tv.differential.differential_abundance(taxa, group_key="group", layer="relative")

print(taxa.obsp["braycurtis"].shape)
display(taxa.obsm["pcoa"].head())
print(sorted(taxa.uns))
```

Bray–Curtis needs non-negative values, so this example uses the raw count layer.
The differential test uses relative abundance. Choosing the correct layer is
part of the method, not a formatting detail.

## Subset and copy

`subset` carries aligned fields across, including both axes of `obsp`.

```{code-cell} ipython3
case = taxa.subset(obs=taxa.obs["group"] == "case")
small = taxa.subset(obs=["S01", "S02"], var=list(taxa.var_names[:5]))

print(case.shape)
print(small.shape)
print(sorted(small.layers))
```

Use `copy()` when you need an independent deep copy. Use `record(...)` to add a
manual note to the provenance log.

## Read provenance record by record

```{code-cell} ipython3
for record in taxa.provenance:
    print(record.operation, record.parameters)

latest = taxa.provenance[-1]
print(latest.timestamp)
print(latest.thetaverse_version)
```

Provenance describes what the software did. It does not by itself validate the
biological interpretation of the result.

## Save and reload a single assay

```{code-cell} ipython3
saved = tv.io.save_tdata(taxa, "output/objects/taxa", overwrite=True)
reloaded = tv.io.load_tdata(saved)

print(reloaded.shape)
print(sorted(reloaded.layers))
print(reloaded.provenance.operations() == taxa.provenance.operations())
```

A `.tvtdata` directory contains plain TSVs plus a JSON manifest. It is readable
by other tools and diffable in version control.

## From one assay to a project

`MuThetaData` groups assays over a shared sample space and can register files
that are not matrices as `Artifact` entries.

```{code-cell} ipython3
project = tv.MuThetaData(name="toy-study")
project.add_tdata("taxonomy", taxa)
project.sample_metadata = taxa.obs.copy()
project.sync_sample_metadata()
project.add_artifact("bins", "data/bins", kind="mag")

print(project.tdata_names)
print(project.common_samples())
display(project.artifact_table())

project_path = tv.io.save_mtdata(project, "output/objects/project", overwrite=True)
reopened = tv.io.load_mtdata(project_path)
print(reopened.tdata_names)
```

Artifacts are recorded by path; saving a project does not copy large tool
outputs. The [Multi-assay projects](project.md) shows how to add explicit relations
and evidence.

## Common errors

- **`KeyError: No layer 'counts'`** — a freshly read object may not have layers
  yet. Use `X`, or run a `pp` transform to create the raw layer.
- **Duplicate sample or feature names** — aggregate or disambiguate them before
  constructing the object.
- **`Assay 'taxonomy' already exists`** — `add_tdata` refuses silent replacement;
  pass `overwrite=True` only when replacement is intended.
- **Misaligned layer or result table** — reindex it to `obs_names`/`var_names`
  before assignment.

## Next

Continue to [Data import and export](io.md) for orientation, metadata, long/wide tables, and
interchange formats.
