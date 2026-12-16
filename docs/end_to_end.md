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

# End-to-end study

This chapter combines the previous six steps into one reproducible workflow:
land the table, curate it, ask community and feature questions, visualize the
results, save the assay, assemble a multi-tool project, and hand off the
evidence.

The example is deliberately small and synthetic. It tests the full data path,
not the biological validity of a real cohort.

```{code-cell} ipython3
:tags: [remove-cell]

%matplotlib inline
import os
from pathlib import Path

from IPython.display import display
import pandas as pd

import thetaverse as tv

cwd = Path.cwd().resolve()
ROOT = next(
    p
    for p in (cwd, *cwd.parents)
    if (p / "data" / "counts.tsv").is_file() and (p / "docs").is_dir()
)
os.chdir(ROOT)
tv.pl.style("publication")
```

## Inputs

- `data/counts.tsv` and `data/samples.tsv`: 24 samples, 60 taxonomy-labelled
  features, group/batch/site metadata.
- `data/results/`: synthetic parsed annotation reports for project assembly.
- `data/bins/`: example MAG bins for artifact registration.

## Part A · Run the downstream chain

### Land

```{code-cell} ipython3
from pathlib import Path

import thetaverse as tv

SEED = 0
OUT = Path("output/end-to-end")
OUT.mkdir(parents=True, exist_ok=True)

tdata = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
    orientation="features_are_rows",
)
print(tdata.shape)
display(tdata.obs["group"].value_counts().to_frame("samples"))
```

### Curate

Compute alpha diversity before filtering rare features. Then validate, filter,
and transform. The raw count matrix is retained as a layer.

```{code-cell} ipython3
tv.diversity.alpha_diversity(
    tdata, metric=["shannon", "simpson", "observed", "chao1"]
)

tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.relative_abundance(tdata)

print(tdata.shape)
print(sorted(tdata.layers))
print(tdata.obs.filter(like="alpha_diversity").columns.tolist())
```

### Ask

Compute distances and ordination, then run a community-level test and a
feature-level screen.

```{code-cell} ipython3
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata, n_components=2)

permanova = tv.diversity.permanova(
    tdata, group_key="group", permutations=999, seed=SEED
)
da = tv.differential.differential_abundance(
    tdata, group_key="group", method="wilcoxon"
)

print(
    f"PERMANOVA pseudo-F={permanova['test_statistic']:.2f}, "
    f"R2={permanova['r_squared']:.3f}, p={permanova['pvalue']:.4f}"
)
print(f"FDR < 0.05: {int(da['significant'].sum())}/{len(da)} features")
```

Report the full tested table, not only significant rows. Keep the contrast,
method, filtering universe, and FDR scope with the result.

### See

```{code-cell} ipython3
tv.pl.ordination(tdata, color="group", save=OUT / "pcoa.png")
tv.pl.volcano(tdata, save=OUT / "volcano.png")
```

`pl` reads the slots filled by the analysis calls. If a plot reports an empty
result slot, run the matching analysis first.

### Save the assay

```{code-cell} ipython3
saved = tv.io.save_tdata(tdata, OUT / "analysis", overwrite=True)
loaded = tv.io.load_tdata(saved)

print(saved)
print(loaded.shape)
print(loaded.provenance.operations())
```

The saved object is the handoff unit for the single-assay analysis: matrices,
metadata, layers, distances, coordinates, test tables, and provenance travel
together.

### Run result

```{code-cell} ipython3
part_a_summary = pd.DataFrame(
    [
        {"Metric": "PERMANOVA pseudo-F", "Result": f"{permanova['test_statistic']:.2f}"},
        {"Metric": "PERMANOVA R²", "Result": f"{permanova['r_squared']:.3f}"},
        {"Metric": "PERMANOVA p-value", "Result": f"{permanova['pvalue']:.3f}"},
        {"Metric": "Features tested", "Result": str(len(da))},
        {"Metric": "Features with FDR < 0.05", "Result": str(int(da["significant"].sum()))},
    ]
)
display(part_a_summary)
```

## Part B · Assemble a multi-tool project

```{code-cell} ipython3
project = tv.io.read_mtdata("data/results", name="synthetic-study")
project.add_artifact("bins", "data/bins", kind="mag")

print(sorted(project.tdata_names))
print("entities:", project.entities.table.shape)
print("relations:", project.relations.table.shape)
print("evidence:", project.evidence.table.shape)
display(project.artifact_table())
```

`read_mtdata` is a discovery step. It does not mean every possible tool ran, and
it does not make all assays comparable. Inspect entity types, sample overlap,
measurement contracts, and evidence before cross-assay analysis.

## Part C · Enforce semantic guards

Annotation rows may describe MAGs rather than samples. Cross-assay sample tests
must reject that mismatch instead of silently treating genomes as replicates.

```{code-cell} ipython3
from thetaverse.core import ValidationError

try:
    tv.integrate.correlate_tdata(
        project,
        "taxonomy",
        "arg",
        method="mantel",
        permutations=99,
        seed=SEED,
    )
except ValidationError as exc:
    print("Expected semantic guard:", exc)
else:
    raise AssertionError("MAG observations must not be used for sample inference")
```

The exact assay names and entity types depend on the recognized files in
`data/results/`. The guard is the expected outcome for genome-level annotation
tables.

## Part D · Save the project and write the handoff

```{code-cell} ipython3
project_path = tv.io.save_mtdata(project, OUT / "project", overwrite=True)
reopened = tv.io.load_mtdata(project_path)

print(project_path)
print(reopened.tdata_names)
print(reopened.provenance.operations())

artifacts_summary = pd.DataFrame(
    [
        {"Artifact": "PCoA figure", "Path": str(OUT / "pcoa.png"), "Exists": (OUT / "pcoa.png").exists()},
        {"Artifact": "Volcano figure", "Path": str(OUT / "volcano.png"), "Exists": (OUT / "volcano.png").exists()},
        {"Artifact": "Saved assay", "Path": str(saved), "Exists": Path(saved).exists()},
        {"Artifact": "Saved project", "Path": str(project_path), "Exists": Path(project_path).exists()},
    ]
)
display(artifacts_summary)
```

A complete handoff should include:

| Item | Where to find it |
| --- | --- |
| Input identity and orientation | Reader provenance and source files |
| Before/after dimensions | Filter provenance and saved matrices |
| Active matrix and raw layer | `X` and `layers["counts"]` |
| Diversity metrics and distances | `obs`, `uns`, and `obsp` |
| Ordination and explained variance | `obsm` and `uns` |
| Full differential-abundance table | Returned table and `uns` |
| Group/batch design | `obs` and project sample metadata |
| Entities, relations, evidence | `MuThetaData` relational stores |
| Artifacts and integrity | Artifact table and recorded SHA-256 |
| Failures and limitations | Run logs, warnings, and handoff notes |

## Run the same path through Harness

ThetaVerse Harness exposes the backend through reviewed MCP tools and durable
jobs. A typical sequence is:

1. `thetaverse_inspect_dataset` to verify the declared table contract.
2. `thetaverse_preprocess_dataset` to save a filtered/transformed object.
3. `thetaverse_community_analysis` for diversity, ordination, and optional
   group tests.
4. `thetaverse_differential_analysis` as a separate explicit opt-in.
5. `thetaverse_integrate_cohorts` only when combining cohorts.
6. `thetaverse_job_manifest` and `thetaverse_job_artifacts` to inspect evidence.

The [Harness: managed execution for ThetaVerse](harness.md) shows the CLI and Web workflow. A dry run is not
a smoke test, and a successful smoke test is not biological validation.

## Common errors

- **Wrong orientation** — state it explicitly and inspect sample/feature IDs.
- **Richness after filtering** — compute richness on raw counts first.
- **Empty plot slot** — run the analysis that populates it.
- **Missing assay** — `read_mtdata` skips absent or unrecognized outputs.
- **Genomes treated as samples** — keep entity semantics explicit and preserve
  the guard failure.
- **Only significant rows reported** — save and report the full tested table
  with denominators and failures.

## Next

Use the [Harness: managed execution for ThetaVerse](harness.md) for managed execution, or browse the
[Task library](task-library.md) for input-specific notebooks and shotgun
workflow plans.
