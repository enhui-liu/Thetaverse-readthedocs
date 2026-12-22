# Classify MAGs against a taxonomy reference release

Use this guide when the observation is an assembled genome. Start with a MAG FASTA directory and the taxonomy database release to use. The recipe passes its database path to the classifier through `GTDBTK_DATA_PATH`.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "mag_taxonomy",
    inputs={"genomes": "work/S01-binning/bins", "gtdb_db": "references/gtdb"},
    output_dir="work/S01-taxonomy",
)
plan = workflow.plan()
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

Retain the lineage string, classification method, database release and MAG ID. A missing species name can occur in a report that still assigns a higher rank. Keep a missing report distinguishable from an unresolved rank. The [annotation and taxonomy notebook](../Assembly-and-MAGs/join-bakta-metrics-with-gtdbtk.ipynb) shows how to keep unmatched IDs and check the imported coordinates.

A lineage assignment describes a MAG. For sample-level abundance of the corresponding genome, use [a catalog-based abundance report](../Assembly-and-MAGs/dereplication-and-abundance.md) and join the catalog IDs explicitly.
