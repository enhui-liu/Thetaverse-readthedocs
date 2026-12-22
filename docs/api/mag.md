# MAG task

{mod}`thetaverse.mag` — everything a genome-resolved task needs in one place:
read Bakta, CheckM/CheckM2-style quality, bin-assignment, ANI, CoverM and
gene-TPM tables, summarise and filter MAG quality, and draw the genome
figures.

This package is the physical home of the readers and genome tools listed
below. Only the plotting names in the Plots section remain curated views over
{mod}`thetaverse.pl`. Guide: {doc}`../usage/applications/genomes`. The
{doc}`../tutorials/mag/index` shows the current dev workflow from reports to a
reloadable project.

## When to use this namespace

Use `thetaverse.mag` when the observation unit is a MAG, contig, bin or genome
and the question concerns genome quality, annotation counts, coverage,
taxonomic assignment or genome-to-reference ANI. It is not the entry point for
treating MAG rows as independent biological samples in community-level
significance tests.

Use {func}`thetaverse.datasets.mag_tutorial` when you need the small,
checksum-bound synthetic fixture without a repository checkout. The fixture
teaches readers, object semantics and reproducible joins; it is not biological
validation.

## Minimal example

```python
import thetaverse as tv

data = tv.datasets.mag_tutorial()
quality = data.mag_quality.rename(
    columns={
        "Name": "genome",
        "Completeness": "completeness",
        "Contamination": "contamination",
        "Genome size": "genome_size",
    }
)
high_quality = tv.mag.filter_mags_by_quality(quality, min_score=50.0)
print(high_quality[["genome", "quality_score"]])
```

## Inputs, outputs and limits

- **Inputs.** CheckM/CheckM2-style quality tables, MIMAG marker tables, Bakta
  feature tables, bin assignments, FastANI/pyfastANI tables, long or wide
  CoverM tables, gene-TPM tables and FASTA bin exports. The tutorial loader
  returns the raw package tables as DataFrames.
- **Outputs.** Canonical quality and ANI DataFrames, bins-by-feature
  `ThetaData` objects for CoverM/Bakta/taxonomy, quality and MIMAG summaries,
  filtered MAG sets, ANI/AF screens, FASTA exports and genome figures.
- **Limits.** Readers validate format and declared semantics; they do not run
  upstream tools or turn synthetic records into biological evidence. MAG IDs
  must agree exactly across quality, membership, abundance and annotation
  tables. Coassembly scope must be carried explicitly through assembly and
  sample-contributor tables. Missing MIMAG markers remain missing rather than
  implying low-quality or high-quality status. CoverM TPM, relative abundance,
  coverage and fraction units are not interchangeable. The tutorial fixture
  contains no rRNA/tRNA marker evidence and cannot establish MIMAG completeness.

Key semantic boundaries are intentional. `screen_ani_hits` performs an ANI/AF
screen by default; gene fraction is evaluated only when an explicit
`gene_frac` column and `min_gene_frac` are supplied, and is never inferred from
AF. Explicit AF must agree with `matches / fragments` when both are present,
counts must be non-negative integers, and missing AF fails an AF screen instead
of being treated as no hit. `assign_shared_unique_genomes` remains as a deprecated
alias that preserves the historical AF fallback for compatibility and emits
`DeprecationWarning` plus `FutureWarning`. Path-based `summarize_mimag_quality`
uses `read_mimag_quality`, which preserves recognized marker columns and leaves
absent markers missing. Long-format CoverM tables preserve legacy priority and
summing when `method` is omitted; explicit method selection rejects duplicate
sample-feature rows unless `duplicate_policy="sum"` is requested.

The packaged tutorial loader and its data contract are documented in
{doc}`datasets`.

## Readers

```{eval-rst}
.. autosummary::
   :toctree: reference/mag
   :nosignatures:

   thetaverse.mag.FastaBinExport
   thetaverse.mag.read_fasta_bins
   thetaverse.mag.read_fasta_bins_chunked
   thetaverse.mag.write_fasta_bins
   thetaverse.mag.read_bakta
   thetaverse.mag.read_mag_quality
   thetaverse.mag.read_mimag_quality
   thetaverse.mag.read_mag_assignments
   thetaverse.mag.read_ani_table
   thetaverse.mag.read_coverm
   thetaverse.mag.read_gene_tpm
```

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/mag
   :nosignatures:

   thetaverse.mag.filter_mags_by_quality
   thetaverse.mag.summarize_mag_quality
   thetaverse.mag.summarize_mimag_quality
   thetaverse.mag.parse_bin_stats_ext
   thetaverse.mag.parse_salmon_quant_sf
   thetaverse.mag.summarize_gene_tpm_matrix
   thetaverse.mag.aggregate_tpm_by_key
   thetaverse.mag.tag_contig_ids
   thetaverse.mag.list_fasta
   thetaverse.mag.write_path_list
   thetaverse.mag.screen_ani_hits
   thetaverse.mag.assign_shared_unique_genomes
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/mag
   :nosignatures:

   thetaverse.mag.bakta_circular
   thetaverse.mag.mag_quality
   thetaverse.mag.mimag_quality
   thetaverse.mag.plot_mag_quality
   thetaverse.mag.plot_mimag_quality
```
