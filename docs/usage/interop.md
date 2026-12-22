# Interop

## Project round trips

MuData exports include a versioned relational snapshot. Native external axis
filtering cannot automatically infer the appropriate project subset and is
rejected on reimport when the snapshot is present. Use the project subset/merge
operations before export. Legacy files remain readable but cannot recover
relationship information that was never saved.

The public MAG example at `examples/mag_cazyme_relations.py` instead imports
native GFF/protein and HMM-domain outputs, builds explicit MAG–contig–gene paths,
and verifies an open Parquet/Zarr bundle. It does not create sample abundance or
claim substrate activity from a single annotation method. The archived
`tutorials/data/public-mag-cazyme` TSV files are column projections, not native
HMMER output, and cannot be passed to this script as a substitute.

ThetaVerse is a library, not a destination. When you need a method that already
lives on AnnData, MuData or BIOM, convert and continue. The extras are optional
(`thetaverse[scverse]`, `thetaverse[biom]`, `thetaverse[qza]`). For large or cloud-hosted
stores, add `thetaverse[lazy]` for Dask-backed Zarr access.

## AnnData

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
mtdata = tv.datasets.toy_mtdata()
print(tdata, "|", list(mtdata.assays))
```

```python
adata = tv.io.to_anndata(tdata)
tdata = tv.io.from_anndata(adata)
tv.io.write_h5ad(tdata, "taxonomy.h5ad")

# Keep the scverse hand-off sparse for X/layers/obsp when appropriate.
# Feature embeddings/loadings in ``varm`` are transferred as labelled arrays.
adata_sparse = tv.io.to_anndata(tdata, sparse=True)
# Import H5AD directly into the native CSR-backed core when desired.
stdata = tv.io.read_h5ad("taxonomy.h5ad", sparse=True)
print(type(adata_sparse).__name__, type(stdata).__name__, stdata.shape)
```

```python
# Zarr is useful for chunked/cloud-friendly single-assay exchange.
tv.io.write_zarr(tdata, "taxonomy.zarr", chunks=(1024, 4096), sparse=True)
stdata = tv.io.read_zarr("taxonomy.zarr", sparse=True)
stdata
```

`pp` and the analysis task namespaces dual-accept AnnData when the extra is
installed: pass an `AnnData`,
get an `AnnData` back. The kernel is still `ThetaData`.

`assay_type`, `name` and provenance live under `adata.uns["thetaverse"]`.
`sparse=True` controls the exported AnnData/MuData representation. For native
CSR storage inside ThetaVerse, construct `SparseThetaData` or import with
`tv.io.from_anndata(adata, sparse=True)` / `tv.io.from_mudata(mdata,
sparse=True)`. Legacy pandas algorithms cross the explicit
`SparseThetaData.get_matrix()` boundary; this does not claim backed/lazy
compute.
When `adata.X` is already an in-memory CSR matrix, `pp` and the analysis
namespaces automatically
choose the sparse native path, including semantic checks, and preserve CSR in
both copied and in-place results.
For files too large to materialise as a `ThetaData`, use the explicit backed
boundary and keep the object in the native scverse container:

```python
adata_backed = tv.io.open_h5ad("taxonomy.h5ad", mode="r")
try:
    # Pass directly to AnnData APIs that support backed datasets.
    print(adata_backed.shape)
finally:
    adata_backed.file.close()
```
`open_h5ad` returns AnnData by design; it never pretends that a backed file is
an in-memory ThetaData. Use `read_h5ad` when ThetaVerse `pp` or
analysis-namespace operations
and their pandas/provenance contract are required.

For a multi-assay project, `open_h5mu` applies the same rule to every
modality:

```python
tv.io.write_h5mu(mtdata, "study.h5mu")
mdata_backed = tv.io.open_h5mu("study.h5mu", mode="r")
try:
    print(mdata_backed.mod["taxonomy"].shape)
finally:
    mdata_backed.file.close()
```
The returned object is native backed MuData; use `read_h5mu` for an in-memory
`MuThetaData` conversion.

## Chunked Zarr

Zarr uses a directory store, so it can be copied to object storage and read in
chunks by the scverse stack. ThetaVerse keeps the normal `read_zarr` path
explicitly in-memory, just like `read_h5ad`; use `open_zarr` when the
large-data boundary should remain a native lazy AnnData object:

```python
adata_lazy = tv.io.open_zarr("taxonomy.zarr")  # requires the [lazy] extra
print(adata_lazy.shape)
```

For a multi-assay project, use the MuData-specific names:

```python
tv.io.write_zarr_mu(mtdata, "study.zarr", sparse=True)
project = tv.io.read_zarr_mu("study.zarr", sparse=True)
print(list(project.assays))
```

Existing stores are never replaced unless `overwrite=True`; local symlinks are
rejected before any destructive replacement.

## MuData

```python
mdata = tv.io.to_mudata(mtdata)
mtdata = tv.io.from_mudata(mdata)
tv.io.write_h5mu(mtdata, "study.h5mu")

# The same option applies to every modality at export time.
mdata_sparse = tv.io.to_mudata(mtdata, sparse=True)
# The same native-CSR option applies on H5MU import.
smdata = tv.io.read_h5mu("study.h5mu", sparse=True)
print(type(mdata).__name__, type(smdata).__name__, list(smdata.assays))
```

Each `mtdata` tdata becomes a MuData modality. Study-level
`sample_metadata` maps to `mdata.obs`.

## BIOM

```python
tv.io.write_biom(tdata, "table.biom.json")
tdata = tv.io.read_biom("table.biom.json")
# Keep a zero-heavy table in native CSR storage:
sparse_tdata = tv.io.read_biom("table.biom.json", sparse=True)
print(tdata.shape, type(sparse_tdata).__name__)
```

JSON BIOM 1.0 always works. HDF5 BIOM needs the `biom` extra. With
`sparse=True`, JSON triplets and BIOM views are converted
directly to a CSR-backed `SparseThetaData`; the default remains dense for
backwards compatibility.

## QZA feature tables

`read_qza` imports BIOM-backed QZA feature tables without loading an external
artifact framework. Install `thetaverse[qza]` for PyYAML and biom-format.

```python
import hashlib
import uuid
import zipfile

import biom
import numpy as np

# Wrap the toy table in a feature-table artifact to import. The archive layout
# is fixed: a version file, metadata with the UUID, the BIOM payload and a
# checksum manifest.
root = str(uuid.uuid4())
payload = biom.Table(
    np.asarray(tdata.X, dtype=np.float64).T,
    list(tdata.var_names),
    list(tdata.obs_names),
).to_json("ThetaVerse documentation example")
blobs = {
    "VERSION": "ThetaVerse example archive\narchive: 7.1\nframework: documentation-example\n",
    "metadata.yaml": f"uuid: {root}\ntype: FeatureTable[Frequency]\nformat: BIOMV100DirFmt\n",
    "data/feature-table.biom": payload,
    "provenance/action/action.yaml": "action: {}\n",
}
blobs = {name: text.encode() for name, text in blobs.items()}
blobs["checksums.sha512"] = "".join(
    f"{hashlib.sha512(blob).hexdigest()}  {name}\n" for name, blob in blobs.items()
).encode()
with zipfile.ZipFile("feature-table.qza", "w", compression=zipfile.ZIP_DEFLATED) as archive:
    for name, blob in blobs.items():
        archive.writestr(f"{root}/{name}", blob)
print("wrote feature-table.qza")
```

```python
table = tv.io.read_qza("feature-table.qza")  # CSR storage by default
print(table.uns["qza"]["semantic_type"])
print(table.uns["qza"]["uuid"])
dense = tv.io.read_qza("feature-table.qza", sparse=False)
print(type(table).__name__, type(dense).__name__, table.shape)
```

Supported semantic types are `FeatureTable[Frequency]`,
`FeatureTable[RelativeFrequency]`, `FeatureTable[PresenceAbsence]` and
`FeatureTable[Composition]`, using `BIOMV100DirFmt` or `BIOMV210DirFmt`.
Samples become rows and features become columns; BIOM sample/feature metadata
are retained. Archive versions 0–6 and 7.x are supported.

The reader checks the UUID, VERSION and metadata, rejects ambiguous archive
paths and streams only `data/feature-table.biom` into a temporary file.
For versions 5–6 it verifies the MD5 entries for VERSION, metadata and payload;
7.x uses SHA512. Older archives have no checksum manifest and record
`payload_checksum_verified=False`. The default total uncompressed archive
limit is 2 GiB; set `max_bytes` explicitly for larger inputs. These checks
do not authenticate the archive's author or validate its full provenance graph,
signatures or every external semantic constraint.

The archive UUID, semantic type, format, versions and import source are stored
in `uns['qza']` and ThetaVerse provenance. No external provenance replay, QZV
visualization loading, arbitrary artifact conversion or QZA writing is provided.
Use the originating tool to export other artifact types into an appropriate
table format. The archive specification and version history remain the
normative references for this format.

## Input format map

| Input | Public reader | Result |
| --- | --- | --- |
| QZA feature table | `tv.io.read_qza` | `ThetaData` / `SparseThetaData` |
| BIOM JSON or HDF5 | `tv.io.read_biom` | `ThetaData` / `SparseThetaData` |
| h5ad | `tv.io.read_h5ad` | `ThetaData` / `SparseThetaData` |
| AnnData Zarr | `tv.io.read_zarr` | `ThetaData` / `SparseThetaData` |
| CAMI taxonomic profile | `tv.taxonomy.read_cami_profile` | `ThetaData` |
| HUMAnN profile | `tv.enzyme.read_humann` | `ThetaData` |
| MetaPhlAn profile | `tv.taxonomy.read_metaphlan` | `ThetaData` |

CAMI taxonomic profiles are distinct from genome/bin assignments. HUMAnN and
MetaPhlAn readers also handle supported
multi-sample result layouts; see {doc}`io` for their column and scale contracts.

## What we do not replace

External artifact execution/replay, contig databases and workflow managers are
upstream or orthogonal. ThetaVerse imports supported table payloads into its own
data model.

Tutorial: {doc}`../tutorials/interop`. Design: {doc}`principles`.
