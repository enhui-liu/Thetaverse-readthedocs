# Analysis Cheatsheet

The one-page form of the analysis grammar: `pp`, the `diversity` /
`ordination` / `differential` task namespaces and `pl` on one table.
Informal names: `tdata` is one table
({class}`~thetaverse.core.ThetaData`). For loading tables and interop, see
the {doc}`Data & I/O Cheatsheet <cheatsheet_data>`.

## Import and toys

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
mtdata = tv.datasets.toy_mtdata()
print(tdata, "|", list(mtdata.assays))
```

## Preprocess

```python
tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)   # raw counts kept in layers["counts"]
print(tdata.shape, list(tdata.layers))
```

## Analyse

```python
tv.diversity.alpha_diversity(tdata, metric=["shannon", "observed"])
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
tv.diversity.permanova(tdata, group_key="group")
tv.differential.differential_abundance(tdata, group_key="group", method="wilcoxon")
clr = tv.pp.clr(tdata)  # Euclidean geometry for compositional methods
print(tdata.obsm["pcoa"].shape)
```

Results land on the object: α in `obs` / `uns`, distances in `obsp`,
ordinations in `obsm`, tests in `uns`. Read them back with getters:

```python
tv.get_alpha_diversity(tdata)
tv.get_ordination(tdata)
tv.get_differential_abundance(tdata)
```

## Multi-table

```python
mtdata = tv.datasets.toy_mtdata()  # two assays, named "taxonomy" and "arg"
mtdata.sync_sample_metadata()
result = tv.integrate.correlate_tdata(mtdata, "taxonomy", "arg")
assert mtdata.mod is mtdata.assays
result
```

## Plot

```python
tv.pl.ordination(tdata, color="group")
```
