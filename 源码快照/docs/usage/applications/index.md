# Application layers

The application guides follow **what you are asking**, not Python namespaces.
{mod}`thetaverse.io` / {mod}`thetaverse.pp` and the analysis task namespaces
({mod}`thetaverse.diversity`, {mod}`thetaverse.ordination`,
{mod}`thetaverse.differential`) stay the grammar underneath; each layer lands
on the same {class}`~thetaverse.data.ThetaData` /
{class}`~thetaverse.data.MuThetaData`.

```
upstream reports and optional tool execution   ThetaVerse
──────────────────────────────────────────   ────────────────────────
QC · assembly · binning · annotation          read into tdata / mtdata
(upstream tools you run)                       then pp / task verbs / pl
```

Shannon, PERMANOVA and ANCOM are established methods, not a layer. They sit in
{doc}`community` and run on **any** table the earlier layers produced.

## The map

| Layer | What you are asking | This guide |
| --- | --- | --- |
| Quality control | Are the reads or genomes usable? | Optional fastp adapter and host-removal recipe: {doc}`../execution` |
| Read taxonomy | What is in these reads? | {doc}`taxonomy` |
| Read function | What are these reads doing? | {doc}`function` |
| Genes | Which genes, and how many? | {doc}`genomes` |
| Functional genes | What do those proteins do? | {doc}`function` |
| MAGs | Which genomes, how clean, how abundant? | {doc}`genomes` |
| Strain | Who is below species? | {doc}`genomes` |
| Community statistics | Do groups differ? | {doc}`community` |
| Several tables | Do two tables tell the same story? | {doc}`community` |

Worked readers for annotation output: {doc}`../recipes/annotation`.

## One study, several tables

A typical study is not one matrix. The same samples yield a species profile, a
HUMAnN pathway table, CARD hits, dbCAN families and a CoverM MAG abundance
matrix. `assay_type` names the **kind** of table:

```python
from thetaverse.core import known_assay_types
from thetaverse.datasets import toy_mtdata

print(known_assay_types())
mtdata = toy_mtdata()
print(mtdata["taxonomy"].assay_type, mtdata["arg"].assay_type)
```

`taxa` / `otu` / `asv` normalise to `taxonomy`; `card` / `amr` to `arg`;
`eggnog` to `cog`; `kofam` / `kegg` to `ko`; `dbcan` / `cazy` to `cazyme`;
`metaphlan` / `sgb` to `taxonomy`; `instrain` to `strain`; `coverm` to `coverage`.
Unknown labels warn and are kept.

## Explicit scope limits

These upstream steps do not have a first-class reader today. Use the upstream
tool, then {func}`~thetaverse.io.read_abundance_table` if the product is a
sample-by-feature table:

- Kraken2 + Bracken report ingestion
- KneadData-style host removal
- cd-hit gene dereplication
- MetaWRAP as a bundled binner

Species annotation that **is** first-class: MetaPhlAn (reads), GTDB-Tk
(MAGs), and generic 16S / BIOM taxonomy tables.

Native capability categories and the shipped evaluation are documented in
{doc}`../recipes/comparison`.

```{toctree}
:maxdepth: 1
:hidden:

taxonomy
function
genomes
community
```
