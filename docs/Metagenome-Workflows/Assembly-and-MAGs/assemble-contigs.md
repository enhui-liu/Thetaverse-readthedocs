# Assemble contigs from prepared reads

Use the paired, filtered reads for one declared sample or assembly scope. Reference B assembles each sample separately. For a standalone task, ThetaVerse's assembly recipe plans MEGAHIT followed by QUAST.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "assembly",
    inputs={"reads_1": "prepared/S01_R1.fastq", "reads_2": "prepared/S01_R2.fastq"},
    output_dir="work/S01-assembly",
)
plan = workflow.plan()
```

The declaration includes `assembly/final.contigs.fa` and `quast/report.tsv` under the output directory. A plan is the record to review before a native run. If a separate assembler already produced the contigs, preserve the original FASTA, sample scope and assembler parameters.

Review total assembled bases, contig counts and the length distribution with the minimum retained length in view. N50 describes contiguity. A higher N50 does not establish correctness or completeness. Record the original FASTA identifier before passing it to [read mapping and binning](map-reads-and-bin-contigs.md).
