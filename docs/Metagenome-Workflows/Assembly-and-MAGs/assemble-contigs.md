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

# Assemble contigs from prepared reads

Use the paired, filtered reads for one declared sample or assembly scope. Reference B assembles each sample separately. For a standalone task, ThetaVerse's assembly recipe plans MEGAHIT followed by QUAST.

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
    "assembly",
    inputs={"reads_1": "prepared/S01_R1.fastq", "reads_2": "prepared/S01_R2.fastq"},
    output_dir="work/S01-assembly",
)
plan = workflow.plan()
display(pd.DataFrame(plan["steps"])[["name", "tool", "depends_on", "outputs"]])
```

The declaration includes `assembly/final.contigs.fa` and `quast/report.tsv` under the output directory. A plan is the record to review before a native run. If a separate assembler already produced the contigs, preserve the original FASTA, sample scope and assembler parameters.

Review total assembled bases, contig counts and the length distribution with the minimum retained length in view. N50 describes contiguity. A higher N50 does not establish correctness or completeness. Record the original FASTA identifier before passing it to [read mapping and binning](map-reads-and-bin-contigs.md).
