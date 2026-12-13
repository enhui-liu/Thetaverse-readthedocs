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

# Data import and export

Metagenomic tables arrive in different orientations and shapes. The safest
workflow is to state the orientation, align metadata explicitly, and save the
whole object when you need to preserve layers, results, and provenance.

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

## Read an abundance table

```{code-cell} ipython3
from pathlib import Path

import thetaverse as tv

OUT = Path("output/io")
OUT.mkdir(parents=True, exist_ok=True)

tdata = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
    orientation="features_are_rows",
)

print(tdata.shape)
display(tdata.obs.head())
```

`orientation` accepts `"auto"`, `"features_are_rows"`, or
`"samples_are_rows"`. Auto-detection uses labels and shape; it can silently
transpose a samples-as-rows table that has more samples than features and no
taxonomy-like labels. State the orientation for real inputs.

## Write the other orientation and read it back

```{code-cell} ipython3
wide = tv.io.tdata_to_frame(tdata)
tv.io.write_table(wide, OUT / "counts_samples_rows.tsv")

explicit = tv.io.read_abundance_table(
    OUT / "counts_samples_rows.tsv",
    orientation="samples_are_rows",
    assay_type="taxonomy",
)

print(explicit.shape)
print(explicit.obs_names.equals(tdata.obs_names))
```

`write_table` infers the delimiter from the file extension. Use `sep=` when the
extension is misleading.

## Attach sample and feature metadata

Metadata readers reject duplicate IDs. The same tables can be attached during
the abundance read with `sample_metadata=` and `feature_metadata=`.

```{code-cell} ipython3
samples = tv.io.read_sample_metadata("data/samples.tsv")
display(samples.head())
```

For the count fixture, feature lineage is already encoded in `var_names`. When
a separate feature table exists, read it with
`tv.io.read_feature_metadata(...)` or pass `feature_metadata=` to the abundance
reader. The ASV task notebooks demonstrate joining a taxonomy table with
`validate="one_to_one"`.

When writing your own feature metadata, keep the feature ID as the index and
use `tv.io.write_table(...)` to preserve it.

## Export a layer with metadata

```{code-cell} ipython3
relative = tv.pp.relative_abundance(tdata)
export = tv.io.tdata_to_frame(relative, layer="relative", with_metadata=True)
tv.io.write_table(export, OUT / "relative_with_metadata.tsv")

display(export.iloc[:3, :5])
```

This is useful for a one-file handoff. It does not replace saving the full
object when you need provenance and derived results.

## Build from long or wide DataFrames

Long hit tables have one row per sample–feature observation. `long_to_tdata`
pivots them; `wide_to_tdata` accepts an already-pivoted matrix.

```{code-cell} ipython3
import pandas as pd

hits = pd.DataFrame(
    {
        "sample": ["s1", "s1", "s2", "s3", "s3", "s3"],
        "feature": ["GH13", "GT2", "GH13", "GH13", "GT2", "PL1"],
        "value": [12.0, 3.0, 7.0, 5.0, 1.0, 2.0],
    }
)

cazyme = tv.io.long_to_tdata(
    hits,
    sample_col="sample",
    feature_col="feature",
    value_col="value",
    assay_type="cazyme",
)
display(cazyme.X)

wide_small = hits.pivot_table(
    index="sample", columns="feature", values="value", fill_value=0.0
)
from_wide = tv.io.wide_to_tdata(wide_small, assay_type="cazyme")
print(from_wide.X.sort_index(axis=1).equals(cazyme.X.sort_index(axis=1)))
```

With `value_col=None`, `long_to_tdata` counts rows instead of summing a value
column. Both constructors stash the matrix as the `counts` layer.

## Save and reload the full assay

```{code-cell} ipython3
saved = tv.io.save_tdata(relative, OUT / "relative", overwrite=True)
back = tv.io.load_tdata(saved)

print(back.shape)
print(sorted(back.layers))
print(back.provenance.operations())
```

Use `.tvtdata` for one assay and `.tvmtdata` for a multi-assay project. The
formats are directories, even though they behave like single object paths.

## Optional interchange

Install the `scverse` extra before using AnnData/MuData conversion:

```bash
python -m pip install -c ../constraints/python312-stable.txt -e "..[scverse]"
```

```{code-cell} ipython3
# Optional: requires the scverse extra.
adata = tv.io.to_anndata(relative)
back_to_tdata = tv.io.from_anndata(adata)

print(back_to_tdata.shape)
```

After conversion, verify sample order, feature order, `X`, and every required
layer. Interchange is not a substitute for checking semantics such as units
and observation type.

## Messier files

Use lower-level helpers when a table needs custom parsing:

- `tv.io.read_delimited(...)` reads a delimited file with clear parser errors.
- `tv.io.pick_column(frame, candidates)` finds a column across spelling
  variants such as `Sample`, `sample_id`, and `sample`.
- Per-tool readers are built on these helpers and remain the preferred entry
  point for known formats.

## Common errors

- **Silent transpose** — pass an explicit `orientation`.
- **Duplicate IDs** — aggregate or rename duplicates before reading.
- **Non-numeric cells** — wholly non-numeric columns are lifted into metadata;
  isolated invalid numeric cells become missing and are filled according to
  `fill_missing` (default `0.0`). Pass `None` to keep missing values visible.
- **Wrong assay semantics** — a successful parse does not prove the declared
  `assay_type`, `measurement_type`, or `unit`; verify them against the source.

## Next

Continue to [Diversity and ordination](diversity.md) to choose the correct matrix layer for
community-level questions.
