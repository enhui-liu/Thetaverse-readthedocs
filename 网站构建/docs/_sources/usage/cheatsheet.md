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
```

## Preprocess

```python
tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)   # raw counts kept in layers["counts"]
tdata = tv.pp.clr(tdata, layer="counts")  # for Euclidean geometry
```

## Analyse

```python
tv.diversity.alpha_diversity(tdata, metric=["shannon", "observed"])
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
tv.diversity.permanova(tdata, group_key="group")
tv.differential.differential_abundance(tdata, group_key="group", method="wilcoxon")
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
mtdata = tv.MuThetaData({"taxonomy": taxa, "arg": arg})
mtdata.sync_sample_metadata()
tv.integrate.correlate_tdata(mtdata, "taxonomy", "arg")
assert mtdata.mod is mtdata.assays
```

## Plot

```python
tv.pl.ordination(tdata, color="group")
```
