# Datasets

{mod}`thetaverse.datasets` provides small synthetic datasets for tutorials,
tests and smoke checks. The data are teaching fixtures, not outputs of the named
bioinformatics tools. The public loaders are `thetaverse.datasets.mag_tutorial`,
`thetaverse.datasets.toy_taxonomy`, `thetaverse.datasets.toy_mtdata` and
`thetaverse.datasets.toy_counts`.

## When to use this namespace

Use these loaders when you want a reproducible example without downloading a
reference database or running an external tool. Use {doc}`../tutorials/mag/index`
for the full MAG workflow.

## Minimal example

```python
import thetaverse as tv

fixture = tv.datasets.mag_tutorial()
quality = fixture.mag_quality.rename(
    columns={
        "Name": "genome",
        "Completeness": "completeness",
        "Contamination": "contamination",
    }
)
retained = tv.mag.filter_mags_by_quality(quality, min_score=50.0)
print(retained[["genome", "quality_score"]])
```

## Inputs and outputs

`mag_tutorial()` takes no arguments and returns a `MagTutorialData` dataclass with
quality, taxonomy, ANI, CoverM, contig, gene, membership, Bakta and dbCAN tables.
The loader reads package data through `importlib.resources` and verifies the
recorded SHA256 values.

The `toy_*` loaders construct small in-memory `ThetaData` or `MuThetaData`
objects with declared sample axes and units.

## Limits

All loaders return synthetic data. They demonstrate formats, object semantics and
reproducible analysis only. They do not establish tool equivalence, genome
recovery quality, biological validity or L4 evidence.

```{eval-rst}
.. autosummary::
   :toctree: reference/datasets
   :nosignatures:

   ~thetaverse.datasets.mag_tutorial
   ~thetaverse.datasets.MagTutorialData
   ~thetaverse.datasets.toy_taxonomy
   ~thetaverse.datasets.toy_mtdata
   ~thetaverse.datasets.toy_counts
```
