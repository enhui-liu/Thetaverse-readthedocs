# Input and output

{mod}`thetaverse.io` loads delimited tables, discovers multi-tool result
directories, persists projects and exchanges data with AnnData, MuData, BIOM
and Zarr. Readers return {class}`~thetaverse.data.ThetaData`,
{class}`~thetaverse.data.SparseThetaData` or
{class}`~thetaverse.data.MuThetaData`; they do not perform the downstream
analysis.

Tool-specific parsers live with their task namespace, such as
{mod}`thetaverse.taxonomy`, {mod}`thetaverse.arg`,
{mod}`thetaverse.enzyme`, {mod}`thetaverse.mag` and
{mod}`thetaverse.plasmid`. The generic registry below discovers those readers
when a results directory is loaded.

## Feature tables and metadata

```{eval-rst}
.. autosummary::
   :toctree: reference/io
   :nosignatures:

   thetaverse.io.read_abundance_table
   thetaverse.io.read_abundance_table_chunked
   thetaverse.io.read_sample_metadata
   thetaverse.io.read_feature_metadata
   thetaverse.io.read_gcmeta_catalogue
   thetaverse.io.verify_gcmeta_files
   thetaverse.io.read_prodigal_gene_map
   thetaverse.io.tdata_to_frame
   thetaverse.io.write_table
```

`read_abundance_table` detects table orientation by default. Pass
`orientation="samples_are_rows"` or `"features_are_rows"` when the labels and
shape are not sufficient to decide safely. Use `sparse=True` at ingestion for
zero-heavy tables that should remain in CSR.

## Project discovery and reader registry

`read_mtdata` scans a results directory, validates each discovered table and
assembles matching assays into one `MuThetaData`. Row-oriented reports can be
registered with `ReaderSpec.output_kind="table"`; they are then stored in
`MuThetaData.tables` instead of being given a fabricated assay axis.

```{eval-rst}
.. autosummary::
   :toctree: reference/io
   :nosignatures:

   thetaverse.io.read_mtdata
   thetaverse.io.available_tools
   thetaverse.io.TOOL_TDATA_NAMES
   thetaverse.io.READERS
   thetaverse.io.ReaderSpec
   thetaverse.io.ReaderCandidate
   thetaverse.io.register_reader
   thetaverse.io.get_reader
   thetaverse.io.list_readers
   thetaverse.io.unregister_reader
   thetaverse.io.MTDATA_DISCOVERABLE_READERS
   thetaverse.io.STANDALONE_READERS
```

## Persistence, integrity and migration

Native project directories contain delimited tables, sparse `.npz` payloads
where needed, JSON metadata and a SHA-256 integrity index. `backed=True` writes
mmap-compatible `.npy` payloads for large dense or sparse assays; the matching
loader returns a read-only object that should be used as a context manager.

```{eval-rst}
.. autosummary::
   :toctree: reference/io
   :nosignatures:

   thetaverse.io.write_project_bundle
   thetaverse.io.read_project_bundle
   thetaverse.io.migrate_project_schema
   thetaverse.io.save_tdata
   thetaverse.io.load_tdata
   thetaverse.io.save_mtdata
   thetaverse.io.load_mtdata
   thetaverse.io.migrate_tdata
   thetaverse.io.migrate_mtdata
   thetaverse.io.TDATA_SUFFIX
   thetaverse.io.MTDATA_SUFFIX
```

Known ThetaSpec draft artifacts migrate through the registered chain to schema
`1.0`. Migration preserves values and provenance and records lineage events; it
does not infer missing units, database versions or biological links.

## AnnData and MuData

The `scverse` extra enables AnnData/MuData interchange. Conversion preserves
sample-by-feature orientation, explicit metadata and ThetaVerse provenance.
Axis-changing operations must create a new assay or an explicit mapping before
reimport. Bulk and selected return paths may densify matrices, so sparse
storage is not promised across every boundary. Keep raw counts in an explicit
counts layer and retain the parent `MuThetaData` for project relations.

```{eval-rst}
.. autosummary::
   :toctree: reference/io
   :nosignatures:

   thetaverse.io.to_anndata
   thetaverse.io.from_anndata
   thetaverse.io.to_mudata
   thetaverse.io.from_mudata
   thetaverse.io.sync_anndata
   thetaverse.io.write_h5ad
   thetaverse.io.read_h5ad
   thetaverse.io.open_h5ad
   thetaverse.io.write_h5mu
   thetaverse.io.read_h5mu
   thetaverse.io.open_h5mu
   thetaverse.io.write_zarr
   thetaverse.io.read_zarr
   thetaverse.io.open_zarr
   thetaverse.io.write_zarr_mu
   thetaverse.io.read_zarr_mu
   thetaverse.io.THETAVERSE_UNS_KEY
   thetaverse.io.read_biom
   thetaverse.io.write_biom
   thetaverse.io.read_qza
```

## Helpers and column contracts

```{eval-rst}
.. autosummary::
   :toctree: reference/io
   :nosignatures:

   thetaverse.io.read_delimited
   thetaverse.io.pick_column
   thetaverse.io.long_to_tdata
   thetaverse.io.wide_to_tdata
   thetaverse.io.resolve_tool_output
   thetaverse.io.ANI_COLUMNS
   thetaverse.io.QUALITY_COLUMNS
   thetaverse.io.ASSIGNMENT_COLUMNS
   thetaverse.io.KEGG_HIT_COLUMNS
   thetaverse.io.GENE_TPM_INDEX
```

For input formats and streaming boundaries, continue with {doc}`../usage/io`.
For field mapping and provenance behaviour, see {doc}`../usage/interop`.
