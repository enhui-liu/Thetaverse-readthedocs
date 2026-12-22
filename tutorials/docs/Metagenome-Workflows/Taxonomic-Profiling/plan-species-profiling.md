# Estimate species profiles from prepared reads

Suppose your observation is a sample and you need a species-level relative abundance profile. The standalone taxonomy recipe plans species profiling with a prepared profiling read file and an explicit database directory. For paired inputs, [reference A](../primary-analysis-from-paired-reads.ipynb#read-based-reference-a) prepares the profiling input and passes the resulting taxonomy to the functional profiler.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "taxonomy",
    inputs={
        "reads_1": "prepared/S01-profiling.fastq",
        "metaphlan_db": "references/metaphlan",
    },
    output_dir="work/S01-species",
)
plan = workflow.plan()
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

The plan should contain one `profile` step with no dependency. It does not create `profile.tsv`. After a real run, retain the requested database index, effective arguments, sample ID and profile. Inspect the taxonomic rank and preserve the reported percent scale.

The [species-profile notebook](inspect-metaphlan-species-profiles.ipynb) verifies rank selection from a synthetic report. To use a pathway assay with the same samples, [reconcile the reports by sample ID](../Functional-Profiling/audit-profile-sample-alignment.ipynb).
