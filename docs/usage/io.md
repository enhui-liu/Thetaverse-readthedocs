# Reading and writing

`io` is how tables and tool output become {class}`~thetaverse.core.ThetaData`
or {class}`~thetaverse.core.MuThetaData`. Nothing here analyses; it only
lands data on the shared objects. The per-tool readers live in the task
packages (`thetaverse.taxonomy`, `thetaverse.arg`, `thetaverse.enzyme`,
`thetaverse.mag`, …); this page covers the generic table machinery,
streaming boundaries and persistence. Which reader belongs to species,
function or MAG is {doc}`applications/index`.

## Abundance tables

{func}`~thetaverse.io.read_abundance_table` detects samples-as-rows vs
features-as-rows and returns a `ThetaData`:

```python
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the repository, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
DATA = ROOT / "docs" / "tutorials" / "data"
RESULTS = DATA / "results"
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"

tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv",
    sample_metadata=DATA / "samples.tsv",
    assay_type="taxonomy",
)
print(tdata)
```

For zero-heavy, feature-rich tables, request the native CSR variant at the
ingestion boundary:

```python
stdata = tv.io.read_abundance_table(DATA / "counts.tsv", sparse=True)
assert stdata.is_sparse
print(type(stdata).__name__, stdata.shape)
```

The parser still uses pandas while reading the delimited file, but all
downstream CSR-aware preprocessing and analysis can then avoid dense table
materialisation. Use `read_h5ad(..., sparse=True)` when the source is already
an H5AD file. For a samples-as-rows text file that is too large to retain as a
single pandas table, use the incremental reader:

```python
# The incremental reader takes a samples-as-rows file; write one here.
tdata.X.to_csv("counts-samples-as-rows.tsv", sep="\t")
stdata = tv.io.read_abundance_table_chunked(
    "counts-samples-as-rows.tsv", chunksize=20_000
)
print(type(stdata).__name__, stdata.shape)
```

It converts each chunk to CSR and rejects feature-as-rows input rather than
silently transposing a large file. This is a stable public chunked table reader.
Other `*_chunked` helpers in the codebase are advanced/internal unless their
names appear in a public namespace's `__all__`; do not import them from private
modules in user workflows.

CAMI/Bioboxes profiles use section headers rather than one rectangular TSV. The
stable public entry point is `tv.taxonomy.read_cami_profile`; it returns the
reported percentages and fractional abundances for the selected rank. An
incremental parser exists internally, but it is not a stable public import.

## Tool readers

Each annotation tool has a reader in its task package that returns the same
object shape:

| Reader | Typical `assay_type` |
| --- | --- |
| {func}`~thetaverse.arg.read_card` | `arg` |
| {func}`~thetaverse.enzyme.read_dbcan` | `cazyme` |
| {func}`~thetaverse.enzyme.read_emapper` | `gene` |
| {func}`~thetaverse.taxonomy.read_gtdbtk` | `taxonomy` |
| {func}`~thetaverse.mag.read_bakta` | `gene` |
| {func}`~thetaverse.arg.read_vfdb` | `vf` |
| {func}`~thetaverse.enzyme.read_humann` | `gene` or `pathway` |

A whole results directory becomes a `MuThetaData`:

```python
mtdata = tv.io.read_mtdata(RESULTS, name="cohort")
print(sorted(mtdata.tdata_names), sorted(mtdata.tables))
```

When the directory contains large zero-heavy assay tables, pass
`sparse=True` to promote each discovered assay to `SparseThetaData` while it
is registered in the project:

```python
mtdata = tv.io.read_mtdata(RESULTS, sparse=True)
print(type(mtdata["arg"]).__name__, type(mtdata["taxonomy"]).__name__)
```

The individual tool parsers still parse their source files first; this option
controls the shared in-memory representation used by downstream analysis.

The project registry also includes axis-free post-MAG reports. These are kept
as DataFrames in `mtdata.tables` (rather than promoted to assays), so their
pairwise/per-genome row semantics remain explicit.

For large tool outputs, start with the stable public readers below. Several
internal modules also contain `*_chunked` variants, but those are
advanced/internal implementation details rather than stable public API. Do not
import them from private modules in user workflows.

| Task | Stable public reader | Boundary to retain |
| --- | --- | --- |
| Per-sample ARG reports | `tv.arg.read_arg_reports` | Canonical hAMRonization rows; aggregate repeated features before pivoting |
| CARD/RGI | `tv.arg.read_card` | Select gene, drug-class or mechanism features explicitly |
| VFDB | `tv.arg.read_vfdb` | Keep reported hits distinct from loci and sample-level measurements |
| PlasmidFinder | `tv.plasmid.read_plasmidfinder` | Coordinates and accession annotations stay attached to each hit |
| GTDB-Tk | `tv.taxonomy.read_gtdbtk` | Select the taxonomic rank before joining quality or ANI tables |
| Bakta | `tv.mag.read_bakta` | Keep per-bin metrics separate from merged feature annotations |
| eggNOG-mapper / dbCAN | `tv.enzyme.read_emapper`, `tv.enzyme.read_dbcan` | Expand tool-specific annotations before category aggregation |
| KofamScan / geNomad | `tv.enzyme.read_kofamscan`, `tv.plasmid.read_genomad` | Preserve sample/feature keys and apply score filters explicitly |
| inStrain / StrainScan | `tv.strain.read_instrain_profile`, `tv.strain.read_instrain_compare`, `tv.strain.read_strainscan` | Keep pairwise rows distinct from sample-by-strain matrices |
| Post-MAG reports | `tv.mag.read_mag_quality`, `tv.mag.read_mimag_quality`, `tv.mag.read_ani_table`, `tv.mag.read_mag_assignments` | Keep axis-free reports as project tables; preserve explicit MIMAG markers when present |

The public readers materialise their declared result. For bounded access to an
already saved ThetaVerse object, use the public backed-loading and chunked
object methods shown under Persistence. A chunked object method bounds yielded
blocks; it does not make an arbitrary source file disk-backed.

`read_mtdata` keeps these three post-MAG outputs as project-level tables, not
assays: `mtdata.tables["mag_quality"]`, `mtdata.tables["ani"]` and
`mtdata.tables["mag_assignments"]`. They have no sample × feature axis, so the
loader never invents a dummy sample or converts an absent ANI comparison into
zero. Use `mtdata.add_table(...)` / `mtdata.get_table(...)` for custom tables;
the registry is persisted with `save_mtdata` and the MuData bridge.

The project reader also discovers HUMAnN's three table kinds as separate
assays (`humann_genefamilies`, `humann_pathabundance` and
`humann_pathcoverage`). A directory of per-sample HUMAnN files is merged only
after the reader has verified that the table kind and sample/feature keys are
consistent.

Worked examples: {doc}`recipes/annotation`.

### HUMAnN functional profiles

HUMAnN's three tabular outputs are read with an explicit unit-aware API. The
reader accepts merged files or a directory of per-sample files and keeps the
table kind in the assay metadata:

```python
pathways = tv.enzyme.read_humann(
    PROFILES / "profile-handoff" / "humann",
    table="pathabundance",
    samples=["S01", "S02", "S03"],
)
merged = tv.enzyme.read_humann(PROFILES / "demo_pathabundance.tsv")
coverage = tv.enzyme.read_humann(PROFILES / "demo_pathcoverage.tsv", table="pathcoverage")
print(pathways.assay_type, pathways.obs_names.tolist(), merged.shape, coverage.shape)
```

HUMAnN itself runs upstream (it is its own conda environment); the reader is
the entry point here. It checks that gene-family, pathway-abundance and
pathway-coverage files are complete for the declared samples.

Per-sample outputs can be merged with HUMAnN's official `humann_join_tables`
utility before reading.

For a large merged profile, `tv.enzyme.read_humann` remains the stable public
entry point. An internal chunked variant exists, but it is advanced/internal and
should not be imported from a private module. Per-sample directories use the
same public reader, which must establish a shared feature axis before returning.

By default, organism-stratified rows (identifiers containing `|`) are excluded
to avoid double-counting their unstratified parent; use `stratified="all"` or
`"stratified"` when those rows are the object of analysis. HUMAnN's
`UNMAPPED`/`UNINTEGRATED` rows are retained and marked in `var`; dropping them
requires the explicit `special="drop"` option. Invalid numbers, negative
values, duplicate identifiers and ambiguous table kinds fail fast, and every
filtering choice is recorded in provenance.

## NCBI taxonomy snapshots

NCBI taxonomy directories and tar archives are read without extraction:

```python
# A three-node taxdump written here stands in for the real archive.
dump = Path("taxdump")
dump.mkdir(exist_ok=True)
(dump / "nodes.dmp").write_text(
    "1\t|\t1\t|\tno rank\t|\t\t|\t8\t|\t0\t|\t1\t|\t0\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\n"
    "2\t|\t1\t|\tsuperkingdom\t|\t\t|\t0\t|\t0\t|\t11\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n"
    "1224\t|\t2\t|\tphylum\t|\t\t|\t0\t|\t0\t|\t11\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n",
    encoding="utf-8",
)
taxonomy = tv.taxonomy.read_ncbi_taxonomy(dump, load_names=False)
print(len(taxonomy.parents), dict(taxonomy.ranks))
```

Passing the archive reads selected members in place and never extracts
arbitrary paths. Load names when taxon labels are needed for reporting; omit
them for a compact metric-only snapshot.

For very large CoverM genome or contig tables, use the stable public
`tv.mag.read_coverm` reader. Internal feature-block helpers are
advanced/internal, not a public import contract. The public reader accepts wide
CoverM output and validates duplicate features, non-finite values and negative
measurements.

MetaPhlAn profiles similarly use `tv.taxonomy.read_metaphlan`, with an optional
taxonomic level filter. Directory discovery remains available through that
public reader; internal chunked variants are not stable user-facing API.

## Persistence

Objects serialise as a directory of TSV plus a JSON manifest (not pickle):

```python
tv.io.save_tdata(tdata, "out/taxonomy")      # out/taxonomy.tvtdata/
tv.io.save_mtdata(mtdata, "out/study")       # out/study.tvmtdata/
tdata = tv.io.load_tdata("out/taxonomy.tvtdata")
print(tdata)
```

For a large dense or sparse assay, opt into the mmap-compatible native layout.
It writes `.npy` payloads (CSR uses `data`, `indices`, `indptr` sidecars) while
leaving the default TSV/`.npz` formats unchanged. Named `obsm` coordinates are
kept in a small JSON sidecar:

```python
tv.io.save_tdata(stdata, "out/taxonomy-backed", backed=True)
with tv.io.load_tdata("out/taxonomy-backed.tvtdata", backed=True) as backed:
    for block, start, end in backed.chunked_X(chunk_size=20_000):
        print(type(block).__name__, start, end)
```

`save_mtdata(..., backed=True)` and `load_mtdata(..., backed=True)` apply the
same policy to every assay while preserving each assay's own storage type. A
backed object is read-only; call `copy()` before a mutating analysis. The
project itself is a context manager and closes every backed assay together:

```python
tv.io.save_mtdata(mtdata, "out/study-backed", backed=True)
with tv.io.load_mtdata("out/study-backed.tvmtdata", backed=True) as backed:
    for block in backed.iter_obs_chunks(chunk_size=20_000):
        print(len(block.obs_names), sorted(block.mod))
```

Portable Logistic, RandomForest, GradientBoosting and built-in-kernel SVM models can also be moved independently of an assay object:

```python
model = tv.ml.fit_classifier(tdata, group_key="group", normalization="none")
tv.ml.save_classifier(model, "out/group-model.json")
model = tv.ml.load_classifier("out/group-model.json")
predictions = tv.ml.predict_classifier(tdata, model=model, inplace=False)
print(type(predictions).__name__, predictions.shape)
```

The model file is plain JSON with a SHA-256 identity; loading never executes
serialized estimator code.

Portable artifacts are plain JSON with a SHA-256 identity, so saving and
reloading them between objects and machines needs no registry or serving
layer:

```python
tv.ml.save_classifier(model, "out/group-model-copy.json")
restored = tv.ml.load_classifier("out/group-model-copy.json")
print(type(restored).__name__)
```

The protocol exposes `GET /health`, authenticated `GET /models` and
authenticated `POST /predict`. Prediction bodies use the versioned
`thetaverse.classifier-request/v1` schema with `model`, `feature_names`,
`rows` and optional `sample_ids`. Requests are size- and row-bounded before
materialisation, and audit records never contain feature values or bearer
tokens. Non-loopback binds require an explicit opt-in and should sit behind a
TLS/rate-limiting gateway; this standard-library boundary does not claim to be a
production identity platform.

Every new save includes a SHA-256 integrity index for payload files (including
nested assay manifests). Loads verify these hashes before parsing, so a
truncated or edited table raises `ParserError` instead of silently entering an
analysis. Manifests written by older ThetaVerse releases without an integrity
field remain readable as legacy, unverified saves.

Use the migration helpers to make that upgrade explicit and reproducible:

```python
tv.io.migrate_tdata("out/taxonomy.tvtdata", "out/taxonomy-current.tvtdata")
tv.io.migrate_mtdata("out/study.tvmtdata", "out/study-current.tvmtdata")
print(sorted(path.name for path in Path("out").iterdir()))
```

Migration reads through the same parser, preserves values and provenance, and
atomically writes current suffixed directories with fresh integrity indexes.
Artifact payloads remain path references and are never copied. In-place
migration requires `overwrite=True`.

## Interchange

{doc}`interop` covers AnnData, MuData and BIOM. Those extras are optional;
the library does not require them to read a TSV.

### External file artifacts

Use `MuThetaData.add_artifact` to keep an external file reference and its
content-integrity record alongside the assays:

```python
import pandas as pd
from thetaverse import MuThetaData

path = Path("summary.tsv")
pd.DataFrame({"total": [3.0]}, index=["sample1"]).to_csv(path, sep="\t")
project = MuThetaData()
artifact = project.add_artifact("summary", path, kind="table", checksum=True)
assert artifact.verify_integrity(require_record=True)
print(artifact)
```

The artifact records a path, kind and SHA-256 evidence. Saving the project
preserves this metadata; the referenced file remains at its original path.
Read it with the appropriate table or task reader. Use `project.add_table`
when the DataFrame itself should be stored inside the project.
