# Tutorials

<div class="tv-page-hero">
  <span class="tv-kicker">Learn by doing</span>
  <h1>Choose a task, then follow the evidence</h1>
  <p>
    Start with one interpretable result, make the next decision explicit, and
    carry the inputs, units and limits with every exported table or figure.
  </p>
</div>

This is the tutorial entry point. The
[MAG path overview](mag/index.md) is a focused route through the report-to-bundle
workflow. The repository-root
<a href="../../tutorials/index.html">advanced notebook collection</a> provides
additional material for maintainers and experienced users.

## Start from your question

| If you… | Open |
| --- | --- |
| have just installed the package | {doc}`mag/00-start-here` or the {doc}`count-table quickstart <quickstart>` |
| already have MAG reports | {doc}`real-data runbook <mag/real-data-runbook>` for identifier mapping and reader acceptance |
| need to change a quality threshold | {doc}`mag/01-quality-taxonomy` and keep the retained MAG list |
| want to compare samples | {doc}`mag/02-abundance-comparison` for retained-MAG TPM or {doc}`diversity` for community counts |
| need to preserve a project | {doc}`mag/04-export-reload` or {doc}`project` |
| hit a failure | {doc}`troubleshooting <../troubleshooting/index>` before changing the analysis |

<div class="tv-evidence">

ThetaVerse `dev` is preliminary and package metadata remains `0.4.0`
(unreleased). Public package and documentation entry points are not active yet.
Tutorials use synthetic teaching records, archived projections or explicitly
attributed published-cohort data. None of those data states alone establishes
real-tool equivalence or biological validation.

</div>

## MAG report-to-bundle path

The first five notebooks share one synthetic fixture universe and one data
contract: `tv.datasets.mag_tutorial()`. Six MAGs, eight samples, one coassembly,
twelve contigs and thirty-six CDS records use consistent identifiers. These are
teaching records, not outputs of the named bioinformatics tools.

| Step | Decision and output |
| --- | --- |
| 00 · First quality decision | {doc}`mag/00-start-here` produces a compact quality-screen table and plot. |
| 01 · Evidence behind the screen | {doc}`mag/01-quality-taxonomy` reviews quality, taxonomy and pairwise ANI/AF without hiding missing MIMAG evidence. |
| 02 · Retained MAGs across samples | {doc}`mag/02-abundance-comparison` reports percent-of-retained-MAG TPM, Shannon, Bray–Curtis and group tests with their assumptions visible. |
| 03 · Genomic context | {doc}`mag/03-annotation-relations` records gene–contig–MAG–function paths and the losses that remain. |
| 04 · Export and reload | {doc}`mag/04-export-reload` packages the typed state, result tables, artifacts and hash-bound manifest. |

The capstone packages the decisions made in 01–03 and verifies that a fresh
reload retains the recorded matrices, tables and provenance topology. A
successful bundle does not replace the scientific limits of those decisions.

### Bring your own reports

Use the [real-data runbook](mag/real-data-runbook.md) when your inputs are real
quality, taxonomy, abundance or annotation reports. It covers identifier mapping,
reader acceptance, QC, abundance and bundle mode. Preflight commands and L3/L4
gates are in its advanced appendix; the runbook is not a completed real-workflow
pilot.

The {doc}`archived public genome case <mag/05-public-mag-case>` is a separate
Advanced / Case studies path. It verifies projection import and provenance only.
Local projection checks pass, but the case remains in progress pending native
files, database and redistribution terms. It models an archived Assembly without
a MAG or `binned_into` relation and keeps native hashes separate from locally
verified projection hashes.

## Other tasks

````{dropdown} Browse other task tutorials

Choose the guide that matches the object or result in front of you.

| Object or result | Tutorials |
| --- | --- |
| Counts and communities | {doc}`quickstart`, {doc}`preprocess`, {doc}`diversity`, {doc}`ordination`, {doc}`differential`, {doc}`network` |
| Objects and exchange | {doc}`objects`, {doc}`io`, {doc}`project`, {doc}`interop`, {doc}`annotation`, {doc}`bakta` |
| The whole downstream chain on one object | {doc}`end_to_end` |
| Plots and stored results | {doc}`plot` |
| Models and repeated measurements | {doc}`ml`, {doc}`longitudinal` |
| Published cohort patterns | {doc}`zeller_crc`, {doc}`cross_cohort` |
| Contract snippets | {doc}`ecosystem/index` |

````

Install only the extras required by the chosen path. The MAG notebooks need
`plot,bundle`; `full` also includes `bundle` but omits the separate `genes`,
`hmmer`, `ani`, `align`, `annotate_io` and `pyeco` bridges. See the
[installation guide](../install.md) and
[environment guide](../usage/environments.md).

````{dropdown} Environment check: only when setup fails

Use Python 3.12 and the same environment for the package and notebook kernel.
From a local checkout root, install the minimum for the MAG path:

```bash
python -m pip install -e '.[plot,bundle]'
python -m pip check
python -m ipykernel install --user --name thetaverse-dev --display-name "ThetaVerse dev"
```

Verify the package fixture contract before debugging a notebook:

```python
import thetaverse as tv

data = tv.datasets.mag_tutorial()
print(data.mag_quality.shape)
print(data.manifest["status"])
```

The loader returns one dataclass with `samples`, `assemblies`,
`assembly_samples`, `mag_quality`, `coverm_wide`, `taxonomy`, `ani`, `contigs`,
`genes`, `membership`, `bakta`, `dbcan` and `manifest`. The notebook code uses
those attributes directly; it does not define a second loader or depend on a
checkout-relative fixture directory.

If the import or loader fails, check that the active kernel belongs to the
environment where `.[plot,bundle]` was installed. If a reader fails on your own
report, continue with the [real-data runbook](mag/real-data-runbook.md) or
[troubleshooting](../troubleshooting/index.md).
````

## Scope and evidence

Use the [evidence guide](../usage/evidence.md) for the current validation status
and the [task router](task-map.md) when you know the decision but not the page
name. SAG and strain routes are reserved navigation slots only. They are not
implemented tutorials and must not be read as validated workflows.

```{toctree}
:maxdepth: 1
:hidden:

mag/index
task-map
quickstart
objects
io
preprocess
diversity
ordination
differential
network
ml
longitudinal
project
bakta
annotation
plot
end_to_end
interop
zeller_crc
cross_cohort
ecosystem/index
```
