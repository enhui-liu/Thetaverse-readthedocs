# Find a tutorial by task

Use this router when you know the next decision but not the page name. It maps a
question to the tutorial that answers it; the categories on the
[tutorial index](index.md) group the same pages by data type.

## Start or unblock a first run

| Your question | Do this first | Then inspect | Next action |
| --- | --- | --- | --- |
| I have not installed ThetaVerse | Follow {doc}`../get_started/introduction` | Environment check in the [installation guide](../install.ipynb) | Open {doc}`mag/00-start-here` |
| I have MAG reports and want one useful result | Load the packaged fixture in {doc}`mag/00-start-here` | Quality-screen table and plot | Decide which evidence to inspect in 01 |
| I have my own reports | Follow the [real-data runbook](mag/real-data-runbook.md) | Identifier map and reader acceptance checks | Build the project only after joins and units are explicit |
| Something failed | Open {doc}`../troubleshooting/index` | The failing reader or operation | Return to the runbook step that validates its input |

## Make the MAG decisions in order

| Decision | Tutorial | Table or figure to obtain | Carry forward |
| --- | --- | --- | --- |
| Which MAGs enter the downstream abundance denominator? | {doc}`mag/01-quality-taxonomy` | `quality_taxonomy_review.tsv`, `ani_af_screen_hits.tsv`, QC and ANI/AF plots | Retained MAG IDs, thresholds and missing-evidence status |
| How do retained MAGs vary across samples? | {doc}`mag/02-abundance-comparison` | `mag_retained_mag_percent.tsv`, Shannon and Bray–Curtis figures, `group_tests.tsv` | Unit, denominator, sample scope and test settings |
| Which annotation paths are actually recorded? | {doc}`mag/03-annotation-relations` | `mag_function_context.tsv`, `relations_with_evidence.tsv`, family-count figure | Typed IDs, relation status and loss report |
| What must survive export and reload? | {doc}`mag/04-export-reload` | `project.thetaverse`, `run_manifest.json`, `local_provenance.json` and result tables | Reloaded assays, tables, relations and artifact inventory |
| How do I apply this to real reports? | [Real-data runbook](mag/real-data-runbook.md) | ID map, acceptance checks, QC/abundance tables and bundle-mode decision | Separate validation gates; no automatic biological claim |

The capstone assumes the decisions in 01–03. It does not replace their scientific
interpretation with a successful export.

## Advanced and case-study questions

| Your question | Go to | Do not infer |
| --- | --- | --- |
| How is an archived public annotation projection traced? | {doc}`mag/05-public-mag-case` | A validated MAG, binning, native-file verification or enzyme activity |
| Where are longer shotgun and catalogue workflows? | [Shotgun metagenomics](index.md), [Data objects and reading](data-objects/index.md), [Preprocessing and community statistics](community-statistics/index.md) | That every planned workflow is implemented or validated |
| What evidence supports a capability claim? | {doc}`../usage/evidence` and {doc}`../usage/capability-matrix` | L3/L4 status from a reader or notebook success |
| How do I contribute or review maturity? | {doc}`../developer/index` | Release readiness from development metadata |

## Community and multi-assay tasks

| Your input or question | Start with | Product |
| --- | --- | --- |
| A sample-by-feature count table | {doc}`quickstart` | A filtered, transformed community analysis |
| A table with uncertain orientation or units | {doc}`io` | A typed assay with explicit axes |
| Counts that need filtering or transformation | {doc}`preprocess` | A documented preprocessing path |
| Questions about objects, layers or provenance | {doc}`objects` | An inspectable data model |
| Richness, evenness or sample geometry | {doc}`diversity`, {doc}`ordination` | Diversity tables and ordination results |
| Group or feature differences | {doc}`differential` | Effect estimates with multiplicity handling |
| Feature co-occurrence | {doc}`network` | A screening network, not a causal graph |
| Several assays that must stay aligned | {doc}`project` | A relational multi-assay project |
| AnnData or MuData exchange | {doc}`interop` | A checked round-trip |
| Tool-specific annotations | {doc}`annotation`, {doc}`bakta` | Normalized annotation evidence |
| Stored results that need figures | {doc}`plot` | Reproducible figures |
| Classifiers, cohorts or repeated visits | {doc}`ml`, {doc}`cross_cohort`, {doc}`longitudinal` | An evaluation design matched to the sampling unit |

## Planned routes

SAG and strain tutorials are reserved navigation slots only. No finished tutorial,
validated workflow or capability claim is implied. Until those paths exist, use
the evidence and capability pages to check what is actually implemented.
