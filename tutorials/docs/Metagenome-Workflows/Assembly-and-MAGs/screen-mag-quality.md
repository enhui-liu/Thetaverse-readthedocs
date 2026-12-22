# Screen the recovered MAGs

Suppose a binning step has produced a FASTA directory and you need to decide which bins can enter a catalog. The standalone quality recipe plans genome-quality assessment with an explicit database. Preserve the database version with the report.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "mag_quality",
    inputs={
        "genomes": "work/S01-binning/bins",
        "checkm2_db": "references/checkm2",
    },
    output_dir="work/S01-quality",
)
plan = workflow.plan()
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

The plan should contain one `quality` step with no dependency. It does not produce a quality report. After execution, check that each reported bin ID matches the intended FASTA. Reference B also reports chimerism results.

Keep completeness, contamination and chimerism evidence in their original fields. Record the applied thresholds and keep excluded bins in the audit trail. The [quality and abundance notebook](inspect-mag-quality-and-abundance.ipynb) exercises the completeness and contamination screen on a synthetic table. Full MIMAG high-quality classification requires additional RNA marker evidence; see [Bowers et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28787424/).

Use the screened set to [assign MAG lineages](../Taxonomic-Profiling/plan-mag-classification.ipynb) or [select catalog representatives](select-mag-representatives.ipynb).
