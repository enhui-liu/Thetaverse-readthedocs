# Plan primary shotgun analysis from paired reads

The `thetaverse.workflow` namespace builds the A and B command graphs from a paired FASTQ manifest. Both graphs start with read QC and host removal. Choose A for assays indexed by sample, or B to link annotations to loci, contigs and MAGs.

## Read-based reference A

Use A to compare taxonomic and functional profiles across samples. The workflow runs read-quality filtering and host-read removal, then passes the species profile to the functional profiler. Native species percentages and functional measurements enter separate assays before the project is written.

Use the [species profiling guide](Taxonomic-Profiling/plan-species-profiling.md) to review the species-profile handoff. The [pathway notebook](Functional-Profiling/inspect-humann-pathway-tables.ipynb) shows abundance and coverage measures separately.

Before pairing species and pathway values, check sample IDs against the manifest and record which reports were delivered. The reference A importer reads one functional-profile file per sample and merges the assays with missing values for unlisted features. The general functional-profile directory reader fills these gaps with zero. Its optional `samples` argument also adds zero rows for absent samples. The [sample alignment check](Functional-Profiling/audit-profile-sample-alignment.ipynb) reproduces both behaviors on the same inputs and shows how each changes the denominator.

## Assembly-based reference B

Use B to trace annotations to genes, contigs and MAGs. B [assembles contigs per sample](Assembly-and-MAGs/assemble-contigs.md) and [maps the sample's own reads](Assembly-and-MAGs/map-reads-and-bin-contigs.md) to its contigs. It combines three binning outputs through the selection step, [reports MAG quality](Assembly-and-MAGs/screen-mag-quality.md) and attaches taxonomy and selected annotation evidence. Downstream, [select representatives](Assembly-and-MAGs/select-mag-representatives.md) and [quantify against that catalog](Assembly-and-MAGs/dereplication-and-abundance.md).

The builder requires an ASCII output path for B to accommodate the assembly-QC output. Use a separate execution directory for each run. See [Assembly and MAGs](Assembly-and-MAGs/index.md) for the intermediate files to retain.

## Review the plan

Start in [Read preparation](Read-Preparation/index.md). Verify paired-read identities, record the tool and database versions, and keep input checksums. This example uses a local manifest and a caller-supplied JSON configuration with absolute resource paths and a separate `output_dir`.

```python
import json
from pathlib import Path

import pandas as pd
import thetaverse as tv

manifest_path = Path("paired-reads.tsv").resolve()
manifest = tv.workflow.validate_paired_manifest(
    pd.read_csv(manifest_path, sep="\t", dtype=str, keep_default_na=False),
    base_dir=manifest_path.parent,
    scan_reads=True,
    hash_files=True,
)
config = json.loads(Path("reference-config.json").read_text(encoding="utf-8"))
workflow = tv.workflow.build_reference_workflow(
    config["profile"],
    manifest=manifest,
    resources=config["resources"],
    parameters=config.get("parameters"),
    executables=config.get("executables"),
    output_dir=Path(config["output_dir"]),
)
for step in workflow.plan()["steps"]:
    print(step["name"], step["depends_on"])
```

The printed list is the review checkpoint. Each step should have a stable name and
an explicit dependency list. A plan does not execute tools or create output
files; use it to confirm that the selected profile and resources match the
intended analysis before running the graph.

For A, declare `host_reference`, `metaphlan_db`, `humann_nucleotide_db` and `humann_protein_db` in `resources`, and an immutable `metaphlan_index` in `parameters`. For B, declare `host_reference`, `checkm2_db`, `gunc_db`, `gtdb_db`, `amrfinder_db`, `genomad_db`, `dbcan_db` and `das_db`.

The source checkout contains `examples/reference_workflows.py`, local-runtime configuration examples under `docs/design/s4_ab/`, and `docs/api/workflows.md`. The [resource check](Read-Preparation/check-reference-workflow-resources.ipynb) illustrates a path check.

## Execute on the local analysis machine

Review the planned executables, reference files, effective arguments and output paths. Check those resources in the local runtime used for the run. Once they are in place, use `workflow.run(resume=True, max_workers=1)` to execute through ThetaVerse. Keep the exact manifest, configuration, reports and intermediate files required for the next stage. Inspect failed steps and their logs before handing the outputs to a downstream analysis.

A plan, a completed command graph and a comparison with reference truth supply different kinds of evidence. Full A/B public-data validation remains outstanding.
