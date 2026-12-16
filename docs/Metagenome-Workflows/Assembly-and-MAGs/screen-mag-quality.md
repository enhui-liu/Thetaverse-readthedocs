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

# Screen the recovered MAGs

Start with a bin FASTA directory and its membership record. The standalone quality recipe plans CheckM2 with an explicit database. Preserve the database version with the report.

```{code-cell} ipython3
:tags: [remove-cell]

import os
from pathlib import Path

from IPython.display import display
import pandas as pd

cwd = Path.cwd().resolve()
ROOT = next(
    p
    for p in (cwd, *cwd.parents)
    if (p / "data" / "counts.tsv").is_file() and (p / "docs").is_dir()
)
os.chdir(ROOT)
```

```{code-cell} ipython3
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "mag_quality",
    inputs={"genomes": "work/S01-binning/bins", "checkm2_db": "references/checkm2"},
    output_dir="work/S01-quality",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Check that each reported bin ID matches the intended FASTA. Reference B also reports results from GUNC. Keep completeness, contamination and chimerism evidence in their original fields. Record the applied thresholds and keep the exclusions when selecting a catalog.

The [quality and CoverM notebook](inspect-mag-quality-and-abundance.ipynb) exercises ThetaVerse's completeness and contamination screen using a synthetic table. Full MIMAG high-quality draft classification requires additional RNA marker evidence. See [Bowers et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28787424/).

Use the screened set to [assign MAG lineages](../Taxonomic-Profiling/plan-mag-classification.md) or [select catalog representatives](select-mag-representatives.md).
