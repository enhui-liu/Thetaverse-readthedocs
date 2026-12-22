# Select a nonredundant MAG catalog

Start with the candidate FASTA files, their genome list and the quality reports used to admit them. This is a cross-sample handoff after reference B. Use the dereplication recipe and inspect its effective arguments, including quality filters.

```python
import thetaverse as tv

workflow = tv.workflows.build_workflow(
    "dereplication",
    inputs={"genomes_list": "catalog/candidates.txt", "genomes": "catalog/candidate-fasta"},
    output_dir="work/catalog-selection",
)
plan = workflow.plan()
print([(step["name"], step["depends_on"]) for step in plan["steps"]])
```

Keep the candidate-to-representative map and the selected FASTA files under `drep/dereplicated_genomes`. Record the similarity method, its cutoffs and how the representatives were chosen. Link the original bin IDs to the catalog IDs before bringing taxonomy or annotation summaries into the catalog.

Catalog membership records which bins belong to each representative cluster. To estimate per-sample abundance, [quantify the same representative catalog](dereplication-and-abundance.md) in the samples you intend to compare.
