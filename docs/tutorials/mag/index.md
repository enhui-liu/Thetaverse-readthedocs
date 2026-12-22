# MAG report-to-bundle path

This page follows the MAG report-to-bundle route from quality and taxonomy
through sample-level abundance, annotation relations and a reloadable project.

ThetaVerse `dev` is preliminary and package metadata remains `0.4.0`
(unreleased). This path starts from mature MAG reports and ends with a reloadable
project. It does not run assembly, binning, taxonomy classification or annotation
search, and it is not an L4 reference or real-workflow pilot.

## Use this path

- **Learn the sequence** with notebooks 00–04 below.
- **Apply it to your reports** with the [real-data runbook](real-data-runbook.md).
- **Understand the input and claim limits** in [one data contract](#one-data-contract)
  and [scientific limits](#scientific-limits).
- **Look up a function** in the [MAG API reference](../../api/mag.ipynb).

```{figure} ../../_static/relation-evidence-flow.svg
:alt: MAG quality, abundance and annotation reports enter shared ThetaVerse objects, connect to typed entities and evidence, and remain linked to a provenance graph.

The MAG report-to-bundle path. Quality, abundance and annotation reports enter
shared ThetaVerse objects, connect to typed entities and evidence, and remain
linked to a provenance graph.
```

## Recommended path

The first five notebooks use one packaged synthetic fixture universe. Six MAGs,
eight samples, one coassembly, twelve contigs and thirty-six CDS records share
consistent identifiers. The data are teaching records, not outputs of the named
bioinformatics tools.

1. **Start with a quality decision.** {doc}`00-start-here` loads the fixture and
   produces a compact quality-screen table and plot.
2. **Inspect quality, taxonomy and redundancy.** {doc}`01-quality-taxonomy`
   reviews the evidence behind the screen, including pairwise ANI/AF and missing
   MIMAG markers.
3. **Compare retained MAGs across samples.** {doc}`02-abundance-comparison`
   reports percent-of-retained-MAG TPM, Shannon, Bray–Curtis and group tests.
4. **Add genomic context.** {doc}`03-annotation-relations` records explicit
   gene–contig–MAG–function paths and the losses that remain.
5. **Preserve the project.** {doc}`04-export-reload` writes typed assays, result
   tables, artifacts and a hash-bound manifest, then reloads them.

For the shortest route, run 00 and then open 04. For interpretation or threshold
changes, follow 01–03 in order. The capstone assumes those decisions; a successful
bundle does not replace their scientific limits.

## How to use the notebooks

Read the opening paragraph before running the first cell. It states the decision,
the input unit and the output you should obtain. Run cells in order, inspect the
embedded output, and compare it with the interpretation that follows. When you
change a threshold, rerun the notebook from a fresh kernel and keep the changed
assumption with the exported result.

## One data contract

Every synthetic notebook starts with the same package loader:

```python
import thetaverse as tv

data = tv.datasets.mag_tutorial()
print(type(data).__name__, data.mag_quality.shape, data.samples.shape)
```

The returned dataclass exposes `samples`, `assemblies`, `assembly_samples`,
`mag_quality`, `coverm_wide`, `taxonomy`, `ani`, `contigs`, `genes`, `membership`,
`bakta`, `dbcan` and `manifest`. The loader owns fixture location and checksum
verification. The notebooks do not define a second loader, read checkout-relative
fixture paths or align tables by row order.

The fixture has eight explicit contributors to one coassembly. Sample-level
abundance therefore has sample rows, while MAG definitions retain shared assembly
scope. Keep that distinction when interpreting the statistics.

## Advanced and case studies

{doc}`05-public-mag-case` is an **Advanced / Case studies** path, not a step in the
synthetic decision chain. It uses a separate archived public annotation
projection, models an archived Assembly without a MAG or `binned_into` relation,
keeps native hashes separate from locally verified projection hashes, and records
the data license as unresolved.

For real reports, use the [real-data runbook](real-data-runbook.md). Its user
sections cover identifier mapping, reader acceptance, QC, abundance and bundle
mode. Preflight commands and L3/L4 gates are in its advanced appendix.

## Input contracts for your own reports

| Input | Reader | Unit and axis | Must check |
| --- | --- | --- | --- |
| Genome-quality report | `tv.mag.read_mag_quality` | One row per MAG | Duplicate IDs, percentage range, missing values |
| MIMAG marker report | `tv.mag.read_mimag_quality` | One row per MAG plus explicit markers | Marker identity, integer tRNA count, strain scale |
| Pairwise-identity table | `tv.mag.read_ani_table` | One row per query–reference pair | Counts, AF/count agreement, explicit gene fraction |
| Wide abundance TPM table | `tv.mag.read_coverm` | Samples by MAGs, TPM | Metric header, duplicate keys, unit |
| Taxonomy summary | `tv.taxonomy.read_gtdbtk` | MAGs by taxa, presence/absence | Rank, database version, unclassified rows |
| Merged annotation table | `tv.mag.read_bakta` | MAGs by feature type, annotation counts | Bin keys, feature types, coordinate system |
| Domain-family overview | `tv.cazyme.read_dbcan_annotations` | Gene-to-family evidence rows | Gene IDs, tool/database version, domain coordinates |
| Assembly and contributor tables | `tv.integrate.build_project` | Explicit coassembly scope and sample links | One assembly scope, complete contributors |
| Contig, gene and membership tables | `tv.integrate.build_project` | Explicit genomic entities and relations | Orphan keys, coordinate bounds, membership scope |

Identifiers must match exactly across reports. Preserve an explicit mapping from
original tool IDs to canonical project IDs when they do not.

## Scientific limits

- A quality score is not a complete MIMAG certification.
- ANI/AF screening does not evaluate gene fraction unless an explicit `gene_frac`
  is supplied, and it is not a clustering procedure.
- Abundance is percent of retained-MAG TPM, not percent of the original community.
- Sample-level statistics do not remove shared-coassembly dependence.
- Same-MAG membership is not a confirmed host.
- A CAZyme annotation is not enzyme activity.
- Reader compatibility and bundle round-trips are software checks, not biological
  validation.

Evidence protocols and open gaps are recorded in {doc}`../../usage/evidence` and
{doc}`../../developer/evidence-protocols`.

## Planned paths

SAG and strain routes are reserved navigation slots only. They are not implemented
tutorials and must not be read as validated workflows.

```{toctree}
:maxdepth: 1
:caption: MAG decision path

00-start-here
01-quality-taxonomy
02-abundance-comparison
03-annotation-relations
04-export-reload
```

```{toctree}
:maxdepth: 1
:caption: Apply to real reports

real-data-runbook
```

```{toctree}
:maxdepth: 1
:caption: Advanced and case studies

05-public-mag-case
```
