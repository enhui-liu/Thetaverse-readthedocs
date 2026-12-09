# Estimate species profiles from prepared reads

Use this guide when the observation is a sample and the expected output is a species-level relative abundance profile. The standalone taxonomy recipe plans MetaPhlAn with a prepared profiling read file and an explicit database directory. For paired inputs, [reference A](../primary-analysis-from-paired-reads.md#read-based-reference-a) prepares the profiling input and passes the resulting taxonomy to HUMAnN.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "taxonomy",
    inputs={"reads_1": "prepared/S01-profiling.fastq", "metaphlan_db": "references/metaphlan"},
    output_dir="work/S01-species",
)
plan = workflow.plan()
```

Retain the requested database index, effective arguments, sample ID and `profile.tsv`. Inspect the taxonomic rank and preserve the reported percent scale. The [MetaPhlAn notebook](inspect-metaphlan-species-profiles.ipynb) verifies rank selection from a synthetic report. To use a pathway assay with the same samples, [reconcile the two reports by sample ID](../Functional-Profiling/audit-profile-sample-alignment.ipynb).
