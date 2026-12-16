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

# Classify MAGs against a GTDB release

Use this guide when the observation is an assembled genome. Start with a MAG FASTA directory and the GTDB database release to use. The recipe passes its database path to GTDB-Tk through `GTDBTK_DATA_PATH`.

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
    "mag_taxonomy",
    inputs={"genomes": "work/S01-binning/bins", "gtdb_db": "references/gtdb"},
    output_dir="work/S01-taxonomy",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Retain the lineage string, classification method, database release and MAG ID. A missing species name can occur in a report that still assigns a higher rank. Keep a missing report distinguishable from an unresolved rank. The [Bakta and GTDB-Tk notebook](../Assembly-and-MAGs/join-bakta-metrics-with-gtdbtk.ipynb) shows how to keep unmatched IDs and check the imported coordinates.

A lineage assignment describes a MAG. For sample-level abundance of the corresponding genome, use [a catalog-based abundance report](../Assembly-and-MAGs/dereplication-and-abundance.md) and join the catalog IDs explicitly.
