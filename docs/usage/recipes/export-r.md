# Export to MaAsLin and ALDEx2

ThetaVerse does not reimplement MaAsLin or ALDEx2. When a reviewer asks for
those designs, write the same `ThetaData` as the tables those tools already
read, then call them from R. The object stays the notebook record; the R
tools stay the reference implementations.

## What to export

MaAsLin 2/3 want a **feature-by-sample** abundance table and a sample
metadata table whose row names match. ALDEx2 wants integer **feature-by-sample**
counts and a condition vector in the same column order.

{func}`~thetaverse.io.tdata_to_frame` is the orientation switch.

```python
from pathlib import Path

import thetaverse as tv

out = Path("export-r")
out.mkdir(exist_ok=True)

tdata = tv.datasets.toy_taxonomy()
tdata = tv.pp.validate(tdata)

features_by_sample = tv.io.tdata_to_frame(
    tdata, layer="counts" if "counts" in tdata.layers else None,
    orientation="features_are_rows",
)
tv.io.write_table(features_by_sample, out / "features_by_sample.tsv")
tdata.obs.to_csv(out / "sample_metadata.tsv", sep="\t")
print(features_by_sample.shape)
print(list(tdata.obs.columns))
```

Any table already on disk reads back the same way:

```python
cohort = tv.io.read_abundance_table(out / "features_by_sample.tsv")
print(cohort.shape, cohort.obs_names[:3].tolist())
```

Use the unfiltered integer layer for ALDEx2. MaAsLin can take relative
abundances or counts; say which scale you wrote in the paper methods.

## MaAsLin 3 (R)

<!-- docs-test: skip (R; not executed) -->
```r
library(Maaslin3)

fit <- Maaslin3::maaslin3(
  input_data = "export-r/features_by_sample.tsv",
  input_metadata = "export-r/sample_metadata.tsv",
  output = "export-r/maaslin3",
  normalization = "TSS",
  transform = "LOG",
  fixed_effects = "group",
)
```

For Zeller, replace `group` with `study_condition`. Keep the ThetaVerse
Wilcoxon / ANCOM table as the exploratory screen; treat the MaAsLin fit as
the covariate-aware reference the reviewer asked for.

## ALDEx2 (R)

<!-- docs-test: skip (R; not executed) -->
```r
library(ALDEx2)

counts <- as.matrix(read.delim("export-r/features_by_sample.tsv", row.names = 1))
meta <- read.delim("export-r/sample_metadata.tsv", row.names = 1)
cond <- meta[colnames(counts), "group"]

x <- aldex.clr(counts, cond, mc.samples = 128, denom = "all")
kw <- aldex.kw(x)
effect <- aldex.effect(x)
write.csv(cbind(kw, effect), "export-r/aldex2.tsv")
```

## What not to do

Do not wrap these R calls inside a ThetaVerse namespace and present them as a new
method. The export is the contract: same sample IDs, stated orientation, stated
scale. See {doc}`../analysis` for what the Python screens already are.

## Next

- {doc}`comparison` — native capability categories and the shipped evaluation
- {doc}`../../tutorials/zeller_crc` — published CRC stool cohort
