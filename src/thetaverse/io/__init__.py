"""Input and output for ThetaVerse.

Reading and writing feature tables, sample metadata, per-tool annotation output,
and whole :class:`~thetaverse.core.ThetaData` /
:class:`~thetaverse.core.MuThetaData` objects. Specialized interchange formats
load their optional dependencies only when called.

Most per-tool readers take a file *or* the directory a workflow wrote, and
return a samples-by-features :class:`~thetaverse.core.ThetaData` carrying its
own provenance. A few post-MAG readers intentionally return canonical
DataFrames because pairwise or per-genome tables have no sample × feature
axis. :func:`read_mtdata` runs whichever readers find their input in one
results directory and stores assays in ``.assays`` and those project tables in
``.tables``.
The optional :func:`open_h5ad` boundary returns a native backed AnnData object
when a file must remain out of pandas. Zarr stores are available through
``read_zarr``/``write_zarr`` and the optional lazy ``open_zarr`` boundary.

Examples
--------
>>> import thetaverse as tv
>>> tdata = tv.io.read_abundance_table("counts.tsv")   # doctest: +SKIP
>>> args = tv.arg.read_card("results/card")            # doctest: +SKIP
>>> mtdata = tv.io.read_mtdata("results")            # doctest: +SKIP
>>> tv.io.save_tdata(tdata, "results/taxa")            # doctest: +SKIP
"""

from __future__ import annotations

from ._anndata import (
    THETAVERSE_UNS_KEY,
    from_anndata,
    from_mudata,
    open_h5ad,
    open_h5mu,
    open_zarr,
    read_h5ad,
    read_h5mu,
    read_zarr,
    read_zarr_mu,
    sync_anndata,
    to_anndata,
    to_mudata,
    write_h5ad,
    write_h5mu,
    write_zarr,
    write_zarr_mu,
)
from ._biom import read_biom, write_biom
from ._bundle import read_project_bundle, write_project_bundle
from ._gcmeta import read_gcmeta_catalogue, verify_gcmeta_files
from ._gene_map import read_prodigal_gene_map
from ._migration import migrate_project_schema
from ._qza import read_qza
from ._read_mtdata import TOOL_TDATA_NAMES, available_tools, read_mtdata
from ._serialize import (
    MTDATA_SUFFIX,
    TDATA_SUFFIX,
    load_mtdata,
    load_tdata,
    migrate_mtdata,
    migrate_tdata,
    save_mtdata,
    save_tdata,
)
from ._shared import (
    long_to_tdata,
    pick_column,
    read_delimited,
    resolve_tool_output,
    wide_to_tdata,
)
from ._tables import (
    read_abundance_table,
    read_abundance_table_chunked,
    read_feature_metadata,
    read_sample_metadata,
    tdata_to_frame,
    write_table,
)
from .registry import (
    READERS,
    ReaderCandidate,
    ReaderSpec,
    get_reader,
    list_readers,
    register_reader,
    unregister_reader,
)
from .schemas import (
    ANI_COLUMNS,
    ASSIGNMENT_COLUMNS,
    GENE_TPM_INDEX,
    KEGG_HIT_COLUMNS,
    MTDATA_DISCOVERABLE_READERS,
    QUALITY_COLUMNS,
    STANDALONE_READERS,
)

__all__ = [
    # tables
    "read_abundance_table",
    "read_abundance_table_chunked",
    "read_sample_metadata",
    "read_feature_metadata",
    "tdata_to_frame",
    "write_table",
    "read_prodigal_gene_map",
    "read_project_bundle",
    "write_project_bundle",
    "migrate_project_schema",
    # per-tool readers
    "read_mtdata",
    "available_tools",
    "TOOL_TDATA_NAMES",
    # reader registry (plugins)
    "READERS",
    "ReaderSpec",
    "ReaderCandidate",
    "register_reader",
    "get_reader",
    "list_readers",
    "unregister_reader",
    # BIOM / tree interchange
    "read_biom",
    "write_biom",
    "read_qza",
    "read_gcmeta_catalogue",
    "verify_gcmeta_files",
    # column contracts / reader surface rule
    "ANI_COLUMNS",
    "QUALITY_COLUMNS",
    "ASSIGNMENT_COLUMNS",
    "KEGG_HIT_COLUMNS",
    "GENE_TPM_INDEX",
    "MTDATA_DISCOVERABLE_READERS",
    "STANDALONE_READERS",
    # reader building blocks
    "read_delimited",
    "resolve_tool_output",
    "pick_column",
    "long_to_tdata",
    "wide_to_tdata",
    # object persistence
    "save_tdata",
    "load_tdata",
    "save_mtdata",
    "load_mtdata",
    "migrate_tdata",
    "migrate_mtdata",
    "TDATA_SUFFIX",
    "MTDATA_SUFFIX",
    # AnnData / MuData bridge
    "to_anndata",
    "from_anndata",
    "to_mudata",
    "from_mudata",
    "sync_anndata",
    "write_h5ad",
    "read_h5ad",
    "open_h5ad",
    "write_h5mu",
    "read_h5mu",
    "open_h5mu",
    "write_zarr",
    "read_zarr",
    "open_zarr",
    "write_zarr_mu",
    "read_zarr_mu",
    "THETAVERSE_UNS_KEY",
]
