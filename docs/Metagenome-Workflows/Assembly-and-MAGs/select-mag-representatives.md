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

# Select a nonredundant MAG catalog

Start with the candidate FASTA files, their genome list and the quality reports used to admit them. This is a cross-sample handoff after reference B. Use the dereplication recipe to plan dRep and inspect its effective arguments, including quality filters.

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
    "dereplication",
    inputs={"genomes_list": "catalog/candidates.txt", "genomes": "catalog/candidate-fasta"},
    output_dir="work/catalog-selection",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Keep the candidate-to-representative map and the selected FASTA files under `drep/dereplicated_genomes`. Record the similarity method, its cutoffs and how the representatives were chosen. Link the original bin IDs to the catalog IDs before bringing taxonomy or annotation summaries into the catalog.

Catalog membership records which bins belong to each representative cluster. To estimate per-sample abundance, [quantify the same representative catalog](dereplication-and-abundance.md) in the samples you intend to compare.
