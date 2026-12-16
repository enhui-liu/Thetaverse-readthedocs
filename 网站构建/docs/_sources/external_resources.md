# External resources

ThetaVerse sits after tables exist. These upstream tools and interchange
formats provide inputs or optional hand-offs; their availability is not a
ThetaVerse validation claim.

## Upstream profilers and annotators

- [MetaPhlAn](https://github.com/biobakery/MetaPhlAn) /
  [HUMAnN](https://github.com/biobakery/humann) — taxonomic and functional
  profilers; `read_metaphlan` and `read_humann` parse their output.
- [GTDB-Tk](https://github.com/Ecogenomics/GtdbTk),
  [CheckM2](https://github.com/chklovski/CheckM2),
  [CoverM](https://github.com/wwood/CoverM),
  [Bakta](https://github.com/oschwengers/bakta) — MAG classification, quality,
  coverage and genome annotation; `read_gtdbtk`, `read_mag_quality`,
  `read_coverm` and `read_bakta` parse their result tables.
- [CARD](https://card.mcmaster.ca/) / RGI, [dbCAN](https://bcb.unl.edu/dbCAN2/),
  [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper),
  [VFDB](https://www.mgc.ac.cn/VFDB/) — resistance, CAZyme, orthology and
  virulence annotation; dedicated readers live in the task namespaces.

## Interchange formats

- [AnnData](https://anndata.readthedocs.io/) /
  [MuData](https://mudata.readthedocs.io/) — the interchange formats behind
  `to_anndata` / `to_mudata` and the optional `scverse` extra.
- [BIOM](https://biom-format.org/) — community-table interchange through
  `read_biom` / `write_biom`.
- [Zarr](https://zarr.readthedocs.io/) — chunked array storage through the
  native and optional backed I/O boundaries.

## Reference cohorts

The tutorials use published data shapes without shipping anyone's samples:
the Zeller 2014 CRC stool cohort in {doc}`tutorials/zeller_crc`. Bring your own
cohort table and the same recipes apply — see {doc}`usage/recipes/downstream`.
