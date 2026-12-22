# Example-cohort reading and measurement declaration

## Objective

Demonstrate data loading, measurement declaration, and the pipeline interface
using genus-level direct read counts from the shipped example cohort. This page
does not claim that full real-cohort reproduction is complete.

## Input contract

Genus-level `g__` leaf rows from the taxonomic count table (`tax_count`) fix
the genus rank and direct read-count origin. The `Group` column in metadata
supplies the example grouping. File hashes and tool versions should be recorded
in provenance.

## Minimal code

```python
from example_data import load_example_counts

import thetaverse as tv

X, meta = load_example_counts()
counts = tv.ThetaData(
    X,
    obs=meta[["Group"]],
    entity_type="Sample",
    measurement_type="read_count",
    unit="reads",
    assay_type="taxonomy",
)
assert counts.shape == (18, 132)
assert counts.obs_names.tolist() == meta.index.tolist()
assert counts.obs_names.is_unique and counts.var_names.is_unique
assert (counts.X.sum(axis=1) > 0).all()
print(counts)
```

## Expected behavior

Object shape, units, axis order, and declarations match. This page demonstrates
only the example data chain and does not report historical runs, byte-for-byte
parity, or cross-platform reruns as current results.

## Scope and limitations

This example contains only 18 samples, so the stability of clustering or module
estimates is limited. Cluster composition and differential genera are pipeline
outputs only, not disease interpretations. Historical runs previously hit
degeneration or index bugs, which the current repository does not claim as part
of this reproduction; specific method thresholds should follow the selected
manual and parameters.

## Evidence pointers

`tests/test_ecosystem_example_data.py` covers alignment, schema, and invalid-value
rejection for the example count table and metadata; `tests/test_io_anndata.py`
covers generic AnnData/MuData round-trip behavior. They do not establish
real-cohort numerical reproduction.
