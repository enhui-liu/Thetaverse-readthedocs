---
jupytext:
  formats: md:myst
  text_representation:
    extension: .md
    format_name: myst
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# Plan primary shotgun analysis from paired reads

The `thetaverse.workflow` namespace builds the A and B command graphs from a paired FASTQ manifest. Both graphs start with read QC and host removal. Choose A for assays indexed by sample, or B to link annotations to loci, contigs and MAGs.

```{code-cell} ipython3
:tags: [remove-cell]

import hashlib
import json
import os
from pathlib import Path

from IPython.display import display
import pandas as pd

cwd = Path.cwd().resolve()
ROOT = next(
    p
    for p in (cwd, *cwd.parents)
    if (p / "data" / "counts.tsv").is_file() and (p / "docs").is_dir()
)
OUT = ROOT / "output" / "primary-analysis-plan"
OUT.mkdir(parents=True, exist_ok=True)

rows = []
for sample in ("S01",):
    row = {"sample_id": sample}
    for mate in (1, 2):
        fastq = OUT / f"{sample}_R{mate}.fastq"
        fastq.write_text(f"@{sample}.1/{mate}\nNNNN\n+\nIIII\n", encoding="ascii")
        row[f"reads_{mate}"] = fastq.name
        row[f"sha256_{mate}"] = hashlib.sha256(fastq.read_bytes()).hexdigest()
    rows.append(row)

pd.DataFrame(rows).to_csv(OUT / "paired-reads.tsv", sep="\t", index=False)
(OUT / "reference-config.json").write_text(
    json.dumps(
        {
            "profile": "A",
            "resources": {
                "host_reference": str(OUT / "references" / "host.fa"),
                "metaphlan_db": str(OUT / "references" / "metaphlan"),
                "humann_nucleotide_db": str(OUT / "references" / "chocophlan"),
                "humann_protein_db": str(OUT / "references" / "uniref"),
            },
            "parameters": {"metaphlan_index": "mpa_vJun23_CHOCOPhlAnSGB_202307"},
            "output_dir": str(OUT / "run_A"),
        },
        indent=2,
    ),
    encoding="utf-8",
)
os.chdir(OUT)
```

## Read-based reference A

Use A to compare taxonomic and functional profiles across samples. The workflow runs fastp and host-read filtering, then passes the MetaPhlAn profile to HUMAnN. Native species percentages and functional measurements enter separate assays before the project is written.

Use the [species profiling guide](Taxonomic-Profiling/plan-species-profiling.md) to review the MetaPhlAn handoff. The [HUMAnN pathway notebook](Functional-Profiling/inspect-humann-pathway-tables.ipynb) shows abundance and coverage measures separately.

Before pairing species and pathway values, check sample IDs against the manifest and record which reports were delivered. The reference A importer reads one HUMAnN file per sample and merges the assays with missing values for unlisted features. The general HUMAnN directory reader fills these gaps with zero. Its optional `samples` argument also adds zero rows for absent samples. The [sample alignment audit](Functional-Profiling/audit-profile-sample-alignment.ipynb) reproduces both behaviors on the same inputs and shows how each changes the denominator.

## Assembly-based reference B

Use B to trace annotations to genes, contigs and MAGs. B [assembles contigs per sample](Assembly-and-MAGs/assemble-contigs.md) and [maps the sample's own reads](Assembly-and-MAGs/map-reads-and-bin-contigs.md) to its contigs. It combines MetaBAT2, MaxBin2 and CONCOCT outputs through DAS Tool, [reports MAG quality](Assembly-and-MAGs/screen-mag-quality.md) and attaches taxonomy and selected annotation evidence. Downstream, [select representatives](Assembly-and-MAGs/select-mag-representatives.md) and [quantify against that catalog](Assembly-and-MAGs/dereplication-and-abundance.md).

The builder requires an ASCII output path for B to accommodate QUAST. Use a separate execution directory for each run. See [Assembly and MAGs](Assembly-and-MAGs/index.md) for the intermediate files to retain.

## Review the plan

Start in [Read preparation](Read-Preparation/index.md). Verify paired-read identities, record the tool and database versions, and keep input checksums. This example uses a local manifest and a caller-supplied JSON configuration with absolute resource paths and a separate `output_dir`.

```{code-cell} ipython3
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
display(pd.DataFrame(workflow.plan()["steps"])[["name", "tool", "depends_on"]])
```

For A, declare `host_reference`, `metaphlan_db`, `humann_nucleotide_db` and `humann_protein_db` in `resources`, and an immutable `metaphlan_index` in `parameters`. For B, declare `host_reference`, `checkm2_db`, `gunc_db`, `gtdb_db`, `amrfinder_db`, `genomad_db`, `dbcan_db` and `das_db`.

The source checkout contains `examples/reference_workflows.py`, Linux/WSL configuration examples under `docs/design/s4_ab/`, and `docs/api/workflows.md`. The [resource audit](Read-Preparation/check-reference-workflow-resources.ipynb) illustrates a path check.

## Execute on the local analysis machine

Review the planned executables, reference files, effective arguments and output paths. Check those resources in the Linux/WSL environment used for the run. Once they are in place, use `workflow.run(resume=True, max_workers=1)` to execute through ThetaVerse. Keep the exact manifest, configuration, reports and intermediate files required for the next stage. Inspect failed steps and their logs before handing the outputs to a downstream analysis.

A plan, a completed command graph and a comparison with reference truth supply different kinds of evidence. Full A/B public-data validation remains outstanding.
