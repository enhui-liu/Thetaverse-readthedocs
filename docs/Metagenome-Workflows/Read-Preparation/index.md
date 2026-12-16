# Read preparation and quality control

Record the sample ID and exact R1/R2 paths in a paired-read manifest. Keep sample metadata linked by sample ID. [Validate a paired FASTQ manifest](validate-paired-fastq-manifest.ipynb) checks mate identifiers, record counts and hashes before constructing an assembly command plan.

| Task | Entry point | Evidence to keep |
| --- | --- | --- |
| Start from a public run accession | `tv.workflows.build_workflow("sra", ...)` | Run accession and downloaded FASTQ hashes. Live retrieval is outside the examples here. |
| Review fastp and host filtering | [Check the reports and retained reads](review-read-quality.md) for reference A, B or a standalone host filter | fastp JSON and HTML, before/after counts, host reference identity and retained FASTQ pairs |
| Inspect reference requirements | [Audit A/B resources](check-reference-workflow-resources.ipynb) | Missing paths and outstanding validation checks |

Next, [plan a read-based or assembly-based run](../primary-analysis-from-paired-reads.md).

```{toctree}
:hidden:

validate-paired-fastq-manifest
review-read-quality
check-reference-workflow-resources
```
