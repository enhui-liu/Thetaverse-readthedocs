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

# Estimate species profiles from prepared reads

Use this guide when the observation is a sample and the expected output is a species-level relative abundance profile. The standalone taxonomy recipe plans MetaPhlAn with a prepared profiling read file and an explicit database directory. For paired inputs, [reference A](../primary-analysis-from-paired-reads.md#read-based-reference-a) prepares the profiling input and passes the resulting taxonomy to HUMAnN.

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
    "taxonomy",
    inputs={"reads_1": "prepared/S01-profiling.fastq", "metaphlan_db": "references/metaphlan"},
    output_dir="work/S01-species",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Retain the requested database index, effective arguments, sample ID and `profile.tsv`. Inspect the taxonomic rank and preserve the reported percent scale. The [MetaPhlAn notebook](inspect-metaphlan-species-profiles.ipynb) verifies rank selection from a synthetic report. To use a pathway assay with the same samples, [reconcile the two reports by sample ID](../Functional-Profiling/audit-profile-sample-alignment.ipynb).
