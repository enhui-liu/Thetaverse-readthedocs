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

# Annotate genes on assembled contigs

Start with a contig FASTA from a declared assembly. ThetaVerse's annotation recipe plans Prodigal followed by eggNOG-mapper with an explicit database. A contig-to-bin map is needed later if the question is about functions carried by a particular MAG.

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
    "annotation",
    inputs={
        "contigs": "work/S01-assembly/assembly/final.contigs.fa",
        "eggnog_db": "references/eggnog",
    },
    output_dir="work/S01-gene-annotation",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Keep the protein FASTA, gene coordinates and native eggNOG annotations. Confirm that the annotation's query ID belongs to the same gene prediction run as the coordinate table. Decide whether a summary counts hits, genes or functional labels before reporting it.

Use the [eggNOG and dbCAN summary notebook](import-dbcan-and-eggnog-summaries.ipynb) to inspect existing count tables. To follow an annotation back to a MAG, retain gene-to-contig and contig-to-bin records as in the [MuThetaData relations tutorial](../../MuThetaData/inspect-gene-contig-mag-evidence.ipynb).
