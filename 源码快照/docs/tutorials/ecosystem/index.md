# ThetaVerse contract snippets

These notebooks show public API shape, input declarations and evidence boundaries for native ThetaVerse workflows. Callers provide file paths, objects and study-specific parameters. Placeholders are not runnable fixtures. The default documentation build renders the source without executing it.

| Snippet | Task | Input type and contract | Local evidence |
| --- | --- | --- | --- |
| [Example-cohort chain](real-cohort.ipynb) | Load the example cohort and declare its measurement semantics | Sample × genus read counts with explicit `reads` unit | `tests/test_ecosystem_example_data.py` |
| [Relational project round trip](relational-project.ipynb) | Save and reload a MuThetaData relation snapshot | MuThetaData with relational stores | `tests/test_io_interop.py`, `tests/test_io_anndata.py` |
| [BGC output ingest](bgc-ingest.ipynb) | Read predicted-region reports | Genome-labelled product files | `tests/test_annotation_extensions.py` |
| [Catalogue and reference resources](catalogue-resources.ipynb) | Ingest genome-catalogue records, compare clusters and summarize functional-feature prevalence | Official files, MD5 manifests and explicit annotation coverage | `tests/test_gcmeta_catalogue.py` |

## Evidence status

The local tests use constructed inputs and do not require an external analysis runtime. They establish software contracts, not real-cohort numerical reproduction or biological validation. A future real-data claim must ship the data hash, license, environment and run record.

## Execution and validation boundary

- The default documentation build excludes these notebooks through `nb_execution_mode="off"`.
- Placeholder snippets are excluded from automated notebook execution; the example-cohort notebook executes against the checked-in fixture.
- The same-stem Markdown companions are excluded from the documentation build to avoid duplicate document names; the notebooks are canonical.
- Unverified capabilities do not receive walkthroughs.
