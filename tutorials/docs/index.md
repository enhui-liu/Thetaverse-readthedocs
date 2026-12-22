# Advanced tutorials

These notebook-first paths go deeper than the
<a href="../docs/tutorials/index.html">tutorial hub</a>.
Start there if you are choosing a task. Use the
<a href="../docs/tutorials/task-map.html">task router</a>
when you know the decision but not the page name.

ThetaVerse organizes metagenomic results into data objects with declared
observation types, measurement units and provenance. Use ThetaData for a single
assay and MuThetaData for multiple assays and explicit relations. The examples
below use their own fixtures, provenance and output directories.

## Choose a starting point

- **First MAG run:** follow the
  <a href="../docs/tutorials/mag/00-start-here.html">MAG quick start</a>.
- **Archived annotation evidence:** trace CAZyme records in a public genome
  projection with <a href="../docs/tutorials/mag/05-public-mag-case.html">the archived case</a>.
- **Published cohort:** analyze the Zeller 2014 profiles and examine group
  association and dispersion together with
  [the cohort notebook](Community-Statistics/zeller-2014-colorectal-cancer.ipynb).
- **Practice with counts:** start with
  [a synthetic count-table analysis](ThetaData/counts-to-community-overview.ipynb).

## Find an advanced example by input

| Input or research task | What to do in ThetaVerse | Example |
| --- | --- | --- |
| Sample-by-feature table | Declare observation types and count units, then inspect transformed layers. | [Import and orientation](ThetaData/import-abundance-and-metadata.ipynb) · [Measurement and provenance](ThetaData/measurement-layers-and-provenance.ipynb) |
| Gene coordinates, contig membership, MAGs and functional annotations | Build a MuThetaData project and query recorded relations and evidence. | [Gene–contig–MAG relations](MuThetaData/inspect-gene-contig-mag-evidence.ipynb) |
| Matrices to exchange with compatible annotated-data formats | Verify feature and sample order and stored layers after conversion. | [AnnData and MuData round trips](MuThetaData/exchange-anndata-and-mudata.ipynb) |
| Paired shotgun reads | Validate the read manifest and review the workflow for sample profiling or genome reconstruction. | [Primary shotgun analysis](Metagenome-Workflows/primary-analysis-from-paired-reads.ipynb) |
| Shotgun profiles, contigs, MAGs or annotation reports | Compare measurements by sample or MAG, or trace an annotation to a locus or region. | [Shotgun metagenomics](Metagenome-Workflows/index.md) |
| Existing ASV counts or cohort profiles | Choose the appropriate measurement layer for diversity, ordination or differential abundance. | [ASV community analysis](Community-Statistics/profile-community-from-asv-counts.ipynb) · [Genus-level method comparison](Community-Statistics/compare-genus-differential-abundance-tests.ipynb) · [Zeller cohort case study](Community-Statistics/zeller-2014-colorectal-cancer.ipynb) |
| Stored analysis results to visualize | Plot coordinates, distances or composition with ThetaVerse. | [Palettes and themes](Plotting/style-theta-ordination-composition-and-heatmaps.ipynb) |
| Repeated measurements, co-occurrence or cross-cohort classification | Use an evaluation design suited to the observation or split unit. | [Analysis extensions](Analysis-Extensions/index.md) |

## Capabilities and evidence

The [shotgun metagenomics section](Metagenome-Workflows/index.md) distinguishes
workflow planning, software checks on synthetic reports and analysis of archived
public data. The capability inventory documents the validation status of
additional readers and optional tools.

Consult `docs/usage/thetaspec.md` in the ThetaVerse checkout for relation fields
and measurement semantics. See `thetaverse.capabilities.framework_inventory()` and
`docs/usage/capability-matrix.md` for capability status. The A/B reference
profiles remain planning definitions. The source also contains optional native
command graphs for these routes; building or running individual steps does not
establish full reference validation.

SAG and strain routes are reserved for future tutorials. They are not implemented
paths in this collection.

```{toctree}
:maxdepth: 5
:hidden:

ThetaData/index
MuThetaData/index
Metagenome-Workflows/index
Community-Statistics/index
Plotting/index
Analysis-Extensions/index
```
