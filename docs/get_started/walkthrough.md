# Install to figure

A short path from a local checkout to a composition bar and a PCoA. The
[tutorials index](../tutorials/index.md) routes to this and other task-based
paths; the [MAG quick start](../tutorials/mag/00-start-here) is the current
MAG-first route.

## Install

ThetaVerse `dev` is preliminary and package metadata remains `0.4.0`
(unreleased). Public package-index and documentation-site entry points are not active yet.
From a local checkout root, run:

```bash
python -m pip install -e '.[plot,bundle]'
```

`plot,bundle` is the minimum for the MAG notebooks and is more than this figure
walkthrough needs. A local wheel can be built with `python -m build` and
installed with `python -m pip install dist/thetaverse-*.whl` — details:
{doc}`../install`.

## Analyse

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
rel = tv.pp.relative_abundance(tdata)
tv.diversity.beta_diversity(rel, metric="braycurtis")
tv.ordination.pcoa(rel)
tv.pl.composition(rel, group_key="group", top_n=8)
tv.pl.ordination(rel, color="group")
```

To use the published Zeller CRC cohort, load both the feature table and its
sample metadata, then use `study_condition` for grouping and color:

```python
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
DATA = next(
    folder / "docs" / "tutorials" / "data"
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)

tdata = tv.io.read_abundance_table(
    DATA / "zeller_crc_features.tsv",
    sample_metadata=DATA / "zeller_crc_samples.tsv",
)
rel = tv.pp.relative_abundance(
    tv.pp.filter_features(tdata, min_prevalence=0.1)
)
print(rel.shape, rel.obs["study_condition"].value_counts().to_dict())
tv.diversity.beta_diversity(rel, metric="braycurtis")
tv.ordination.pcoa(rel)
tv.pl.ordination(rel, color="study_condition")
```

The table contains 157 samples and 663 features pinned from the Zeller 2014
cohort. The [cohort notebook](../tutorials/zeller_crc.ipynb) retains the upstream
attribution and licensing notes.

## Walkthrough recording

The recording under `docs/_static/walkthrough/` shows the same install, filtering,
Bray–Curtis and PCoA calls used above.

```{raw} html
<video controls width="90%" src="../_static/walkthrough/install-to-figure.mp4">
  <p>Install-to-figure walkthrough video.</p>
</video>
```

Text transcript. Create a Python 3.12 environment, install ThetaVerse with the
`plot` extra, load the bundled taxonomy table, apply prevalence filtering and
relative abundance, compute Bray–Curtis distances and PCoA, then draw the
composition and ordination figures. The recording uses the same calls shown in
the code block above.

Continue with the [tutorials index](../tutorials/index.md) to choose a MAG,
community, project or extension path. Use the [task router](../tutorials/task-map.md)
when you know the next decision but not the page name.

```{image} ../_static/walkthrough/03-composition.png
:alt: Composition bar from the install-to-figure walkthrough
:width: 90%
```
