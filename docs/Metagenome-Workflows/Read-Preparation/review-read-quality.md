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

# Review read quality and host filtering

Start with a validated paired FASTQ manifest. Decide which sample IDs enter the run before checking how many reads each step retained. The [paired-read example](validate-paired-fastq-manifest.ipynb) checks file integrity and mate identities.

Both reference workflows plan fastp followed by host filtering with a supplied reference. Use the fastp JSON and HTML reports for the filtering comparison. Record the denominator as reads or pairs and retain counts before and after each stage. Keep host-filter counts separate from quality-filter counts. A drop in retained reads can have several causes; inspect sample-level reports before excluding a sample.

For a standalone host-filter plan on prepared reads, declare the exact reference used by the run.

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
    "host_removal",
    inputs={
        "reads_1": "prepared/S01_R1.fastq",
        "reads_2": "prepared/S01_R2.fastq",
        "host_reference": "references/host.fa",
    },
    output_dir="work/S01-host-filter",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

Review the executable, input paths and declared outputs before execution. Retain the exact non-host R1/R2 files and their sample IDs. Use these to [assemble contigs](../Assembly-and-MAGs/assemble-contigs.md) or [plan sample-level species profiling](../Taxonomic-Profiling/plan-species-profiling.md). To include preparation in the same command graph, use [reference A or B](../primary-analysis-from-paired-reads.md).
