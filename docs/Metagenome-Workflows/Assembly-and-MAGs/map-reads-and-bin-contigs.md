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

# Map reads to contigs and recover bins

Use the contig FASTA and filtered reads from the same assembly scope. The standalone mapping recipe plans a Bowtie 2 index and alignment, followed by sorting and indexing the BAM with samtools. The standalone binning recipe uses that BAM to generate depth and plan MetaBAT2.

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

contigs = "work/S01-assembly/assembly/final.contigs.fa"
mapping = tv.workflows.build_workflow(
    "read_mapping",
    inputs={
        "contigs": contigs,
        "reads_1": "prepared/S01_R1.fastq",
        "reads_2": "prepared/S01_R2.fastq",
    },
    output_dir="work/S01-mapping",
)
binning = tv.workflows.build_workflow(
    "binning",
    inputs={"contigs": contigs, "bam": "work/S01-mapping/reads.bam"},
    output_dir="work/S01-binning",
)
mapping_plan, binning_plan = mapping.plan(), binning.plan()

steps = pd.concat(
    [
        pd.DataFrame(mapping_plan["steps"]).assign(recipe="read_mapping"),
        pd.DataFrame(binning_plan["steps"]).assign(recipe="binning"),
    ],
    ignore_index=True,
)
display(steps[["recipe", "name", "tool", "depends_on"]])
```

Review the BAM reference identifiers before using the depth table. Retain the FASTA identity, BAM and depth file, and record which assembly and bin each contig belongs to. Across samples, use the assembly and contig together as the identifier.

[Reference B](../primary-analysis-from-paired-reads.md#assembly-based-reference-b) plans MetaBAT2, MaxBin2 and CONCOCT before DAS Tool selection. The standalone binner above covers one branch. Retain the selected contig-to-bin assignments and [screen the recovered bins](screen-mag-quality.md).
