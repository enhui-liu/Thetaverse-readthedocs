# Data & I/O Cheatsheet

The one-page form of getting tables in and out: readers, persistence and
interop. For the analysis grammar
(`pp`, the task namespaces and `pl`), see the {doc}`Analysis Cheatsheet <cheatsheet>`.

## I/O

```python
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
DATA = next(
    folder / "docs" / "tutorials" / "data"
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)

tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv", sample_metadata=DATA / "samples.tsv"
)
tdata = tv.arg.read_card(DATA / "results" / "card")
mtdata = tv.io.read_mtdata(DATA / "results")
print(tdata.shape, list(mtdata.assays))
tv.io.save_tdata(tdata, "out/taxonomy")
tv.io.save_mtdata(mtdata, "out/study")
```

## Application layers

Species ({doc}`applications/taxonomy`), function ({doc}`applications/function`),
genes / MAGs / strain ({doc}`applications/genomes`), then community
statistics ({doc}`applications/community`). Map: {doc}`applications/index`.
Native capability categories and evaluation: {doc}`recipes/comparison`.

## Interop (optional extras)

```python
# From the checkout root (public package index is not active yet):
# python -m pip install -e '.[scverse,biom]'
adata = tv.io.to_anndata(tdata)
tv.pp.relative_abundance(adata)          # dual-accept
mdata = tv.io.to_mudata(mtdata)
tv.io.write_biom(tdata, "table.biom.json")
```
