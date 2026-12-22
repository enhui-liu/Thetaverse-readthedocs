# Assemble contigs from prepared reads

Suppose you have one paired, filtered read set and need a contig FASTA for the next staging step. Reference B assembles each sample separately. For a standalone task, ThetaVerse's assembly recipe plans assembly followed by assembly QC.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "assembly",
    inputs={
        "reads_1": "prepared/S01_R1.fastq",
        "reads_2": "prepared/S01_R2.fastq",
    },
    output_dir="work/S01-assembly",
)
plan = workflow.plan()
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

The plan should contain `assemble` followed by `qc`, with `qc` depending on `assemble`. Planning does not create the contigs. After a real run, the declaration includes `assembly/final.contigs.fa` and `quast/report.tsv` under the output directory.

Review total assembled bases, contig counts and the length distribution with the minimum retained length in view. N50 describes contiguity, not correctness or completeness. Preserve the original FASTA and assembler parameters before passing the contigs to [read mapping and binning](map-reads-and-bin-contigs.ipynb).
