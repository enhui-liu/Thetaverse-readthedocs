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

# Multi-assay projects

A real study produces more than one feature table. Taxonomy, function, and
resistance annotations may share samples, while contigs, MAGs, genes, and
regions form a separate genome-resolved graph. `MuThetaData` keeps both kinds
of structure in one project.

This chapter uses two synthetic sources:

- `tv.datasets.toy_mtdata()` for a small sample-level taxonomy + ARG project;
- `data/results/` for parsed annotation reports with explicit entities,
  relations, and evidence.

No external database or annotation tool run is required.

```{code-cell} ipython3
:tags: [remove-cell]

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
os.chdir(ROOT)
```

## 1. Build a sample-level multi-assay project

```{code-cell} ipython3
import thetaverse as tv

project = tv.datasets.toy_mtdata(seed=0, name="toy-study")
print(project)
print(project.tdata_names)
print(project.common_samples())
display(project.obs.head())
```

`toy_mtdata()` creates taxonomy and ARG-like assays over the same samples. The
ARG features are synthetic; they are not clinical resistance calls.

Each assay keeps its own `X`, `var`, layers, and provenance. Project-level
sample metadata can be synchronized across assays with `sync_sample_metadata()`.

## 2. Ask a cross-assay association question

Mantel tests ask whether two assays imply similar sample-distance structures.
They do not show that a particular taxon causes a pathway or resistance
phenotype.

```{code-cell} ipython3
association = tv.integrate.correlate_tdata(
    project,
    "taxonomy",
    "arg",
    method="mantel",
    permutations=199,
    seed=0,
)
display(
    pd.DataFrame(
        [
            {
                "Left assay": association["left"],
                "Right assay": association["right"],
                "Test": association["test"],
                "Statistic": round(float(association["statistic"]), 3),
                "p-value": round(float(association["pvalue"]), 3),
                "Permutations": int(association["permutations"]),
            }
        ]
    )
)
```

The result is stored in project-level `uns` and the operation is recorded in
project provenance. `method="procrustes"` compares ordination shapes instead of
distance matrices.

This is a computational association between sample-distance structures in the
synthetic project, not evidence that a taxon causes an ARG phenotype.

Before running a cross-assay test, verify that rows represent the same kind of
entity. MAG-level annotation rows must not be treated as independent sample
replicates.

## 3. Save and reload the project

```{code-cell} ipython3
saved = tv.io.save_mtdata(project, "output/project/toy", overwrite=True)
restored = tv.io.load_mtdata(saved)

print(restored.tdata_names)
print(list(restored.obs_names) == list(project.obs_names))
print(restored.provenance.operations())
```

A `.tvmtdata` directory stores each assay as a nested `.tvtdata`, plus project
metadata and a manifest. Artifacts are referenced by path rather than copied.

## 4. Assemble parsed annotation reports

The bundled `data/results/` directory contains synthetic outputs from several
annotation readers. `read_mtdata` scans the directory, registers the tables it
recognizes, and skips absent tools. It also records reader-declared observation
entities. In this fixture, the source reports do not provide explicit typed
links, so the relation and evidence tables remain empty.

```{code-cell} ipython3
annotations = tv.io.read_mtdata("data/results", name="synthetic-annotations")
assay_rows = [
    {
        "Assay": name,
        "Observations": annotations[name].shape[0],
        "Features": annotations[name].shape[1],
        "Entity type": annotations[name].entity_type,
        "Assay type": annotations[name].assay_type,
    }
    for name in sorted(annotations.tdata_names)
]
display(pd.DataFrame(assay_rows))
```

A partial project is valid: a missing tool is not an error. Check which readers
ran and which inputs were found before interpreting the assay list.

The mixed entity types are intentional: `gene` and `taxonomy` are genome-level
annotations, while the other assays are sample-level summaries.

## 5. Inspect entities and relational state

```{code-cell} ipython3
display(annotations.entities.table.head())
display(annotations.relations.table.head())
display(annotations.evidence.table.head())

store_counts = pd.DataFrame(
    [
        {"Relational store": "entities", "Rows in this fixture": len(annotations.entities.table)},
        {"Relational store": "relations", "Rows in this fixture": len(annotations.relations.table)},
        {"Relational store": "evidence", "Rows in this fixture": len(annotations.evidence.table)},
    ]
)
display(store_counts)

report = annotations.validate_semantics(strict=False)
print(report.to_dict())
```

- **Entities** are typed identities such as `Sample`, `Assembly`, `Contig`,
  `MAG`, `GeneLocus`, or `ARGLocus`.
- **Relations** connect typed endpoints, for example `located_on`, `binned_into`,
  or `annotated_as`. They are populated only when the imported records provide
  those explicit links.
- **Evidence** records the source tool, score type, database context, and
  fingerprints that support a relation. Empty evidence is expected for the
  bundled summary reports.
- **Provenance** records how the object was produced.

For a populated gene–contig–MAG relation example, use
[Trace gene–contig–MAG relations in MuThetaData](MuThetaData/inspect-gene-contig-mag-evidence.ipynb).

The relational model follows draft ThetaSpec semantics. Structural validation
does not certify biological truth, and a reader import is not automatically a
strict-conformance result. Inspect `loss_report` and conflicts when present.

## 6. Register non-matrix artifacts

Contigs, bins, read sets, and reports can be attached without pretending they
are feature matrices.

```{code-cell} ipython3
annotations.add_artifact("bins", "data/bins", kind="mag")
display(annotations.artifact_table())
```

For local evidence, compute and verify content integrity:

```{code-cell} ipython3
artifact = annotations.artifacts["bins"]
artifact.record_integrity()
print(artifact.verify_integrity(require_record=True))
```

Saving the project records artifact paths and metadata; it does not duplicate
large directories.

## 7. Visualize composition only when the axis is meaningful

The bundled ASV task notebook produces composition figures from sample-level
counts. The same figure can be generated after parsing taxonomy ranks.

```{image} _static/images/phylum_composition.png
:alt: Phylum composition from the bundled ASV example
:width: 100%
```

Do not aggregate MAG-level annotations as if they were sample replicates.
Choose the unit of analysis before choosing the plot.

## Common errors

- **Cross-assay test on incompatible entities** — confirm both assays use
  sample-level observations and enough shared samples.
- **Treating correlation as contribution** — report computational association,
  not mechanism.
- **Missing assay after `read_mtdata`** — the reader may have skipped an absent
  or unrecognized tool output; inspect the directory and per-tool reader.
- **Assuming import equals validation** — review relational losses, database
  versions, and evidence completeness.
- **Duplicate sample IDs across cohorts** — namespace them before merging.

## Next

Continue to [End-to-end study](end_to_end.md) to run the complete chain and assemble
a project from a results directory.
