# Annotate genes on assembled contigs

Start with a contig FASTA from a declared assembly. ThetaVerse's annotation recipe plans gene calling followed by functional annotation with an explicit database. A contig-to-bin map is needed later if the question is about functions carried by a particular MAG.

```python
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
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

Keep the protein FASTA, gene coordinates and native functional annotations. Confirm that the annotation's query ID belongs to the same gene prediction run as the coordinate table. Decide whether a summary counts hits, genes or functional labels before reporting it.

Use the [functional-annotation summary notebook](import-dbcan-and-eggnog-summaries.ipynb) to inspect existing count tables. To follow an annotation back to a MAG, retain gene-to-contig and contig-to-bin records as in the [MuThetaData relations tutorial](../../MuThetaData/inspect-gene-contig-mag-evidence.ipynb).
