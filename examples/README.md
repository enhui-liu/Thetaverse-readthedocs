# Workflow examples, chained by script

ThetaVerse ships building blocks, not pipelines — the chain lives in your
script. Each public file here strings curated task namespaces and generic
analysis layers into a reproducible run. The **Data** column distinguishes
installable package data from repository-only fixtures and user-supplied
native inputs.

| Script | Task chain | Requires | Data | Runtime | Output |
| --- | --- | --- | --- | --- | --- |
| `taxonomy.py` | abundance + taxonomy summary → filter/normalize → diversity, PCoA, PERMANOVA → taxa plot | `thetaverse[plot]` | **Repository-only:** `docs/tutorials/data` | Seconds | Tables and figures under `--output-dir` |
| `arg.py` | resistance + virulence reads → harmonized hits → mechanism abundance → heatmap and PCoA | `thetaverse[plot]` | **Repository-only:** `docs/tutorials/data` | Seconds | Tables and figures under `--output-dir` |
| `plasmid.py` | plasmid-replicon read → presence/absence → replicon prevalence and richness | `thetaverse[plot]` | **Repository-only:** `docs/tutorials/data` | Seconds | Tables and figures under `--output-dir` |
| `strain.py` | strain comparison + abundance reads → popANI distances → heatmap and PCoA | `thetaverse[plot]` | **Repository-only:** `tests/data/strain` | Seconds | Tables and figures under `--output-dir` |
| `enzyme.py` | enzyme-family + functional-category reads → functional profiles, COG groups, enrichment | `thetaverse[plot]` | **Repository-only:** `docs/tutorials/data` | Seconds | Tables and figures under `--output-dir` |
| `mag.py` | synthetic MAG quality + abundance + annotation + ANI → quality filtering, MIMAG summary, shared retained genomes | `thetaverse[plot]` | **Package data:** `tv.datasets.mag_tutorial()`; no checkout path | Seconds | Quality, abundance, annotation and ANI tables plus two figures |
| `mag_cazyme_relations.py` | native genome, GFF, proteins, domain hits and domain-annotation context → gene–contig–MAG–function relations and bundle | `thetaverse[bundle]` | **User-supplied:** native files and a matching context JSON | Input-dependent | TSV evidence tables, `validation.json` and a reloadable project bundle |

Run any of them from the repository root, e.g.:

```bash
python examples/taxonomy.py --output-dir examples/output/taxonomy
python examples/mag.py --output-dir examples/output/mag
```

The fixture-backed scripts are deterministic, finish in seconds, and are
exercised by `tests/test_examples.py`. `mag_cazyme_relations.py` is a separate
native-input route; it is not covered by that fixture test and must not be run
against the archived projection TSV files as if they were native domain-search output.

Developer-only validation and internal S2/S3 scenario scripts live under
`examples/developer/`. They are not public workflow examples and are not part
of the fixture-backed example contract.
