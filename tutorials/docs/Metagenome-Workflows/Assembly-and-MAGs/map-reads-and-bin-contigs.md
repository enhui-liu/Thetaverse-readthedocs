# Map reads to contigs and recover bins

Use the contig FASTA and filtered reads from the same assembly scope. The standalone mapping recipe plans read indexing and alignment, followed by sorting and indexing the BAM. The standalone binning recipe uses that BAM to generate depth and plan depth-based binning.

```python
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
print([(step["name"], step["depends_on"]) for step in mapping_plan["steps"]])
print([(step["name"], step["depends_on"]) for step in binning_plan["steps"]])
```

Review the BAM reference identifiers before using the depth table. Retain the FASTA identity, BAM and depth file, and record which assembly and bin each contig belongs to. Across samples, use the assembly and contig together as the identifier.

[Reference B](../primary-analysis-from-paired-reads.ipynb#assembly-based-reference-b) plans three binning methods before bin selection. The standalone binner above covers one branch. Retain the selected contig-to-bin assignments and [screen the recovered bins](screen-mag-quality.ipynb).
