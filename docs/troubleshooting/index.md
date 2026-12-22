# Troubleshooting

The errors people actually hit, each as symptom → cause → fix.

## `MissingDependencyError: 'matplotlib' is required ...`

```text
MissingDependencyError: 'matplotlib' is required for plotting.
```

**Cause.** Everything heavier than numpy/pandas/scipy is an optional extra,
imported only at call time. You called a feature whose extra is not installed.

**Fix.** From the local checkout root, install the named extra, for example
`python -m pip install -e '.[plot]'`. Registry-style `pip install
'thetaverse[...]'` commands apply only after a public release; public package index is not
active yet. Common extras are listed below; the
[environment guide](../usage/environments.ipynb#optional-dependencies) contains the
complete list.

| Extra | Enables |
| --- | --- |
| `plot` | Matplotlib/seaborn figures |
| `bundle` | PyArrow/Zarr project bundles |
| `interactive` | Interactive and static-exported plots (plotly) |
| `tree` | Phylogenetic tree rendering (ete3 and PyQt5) |
| `ordination` | Phylogeny-aware distances (scikit-bio) |
| `ml` | `ml.classify` (scikit-learn) |
| `scverse` | AnnData/MuData interchange |
| `lazy` | Native lazy Zarr access (AnnData, Dask and xarray) |
| `qza` | BIOM-backed QZA feature tables |
| `full` | Scientific, plotting and interchange extras |
| `docs` | Building the documentation |

From the checkout root, `python -m pip install -e '.[full]'` is the common fix
when you do not care about install size. `full` includes `bundle` but not
`genes`, `hmmer`, `ani`, `align`, `annotate_io` or `pyeco`; those optional
in-process bridges are separate and do not run external tools.

## Intel macOS tries to compile Numba or llvmlite

**Symptom.** Installation fails while building Numba/llvmlite, or reports a
NumPy version conflict before the tests start.

**Cause.** Numba releases after 0.62 no longer publish Intel macOS wheels.
The supported 0.62 series requires NumPy below 2.4. A version set chosen on
Linux or Apple Silicon can therefore fail on Intel Macs.

**Fix.** In a fresh Python 3.12 environment, install from the checkout using
the stable constraints file and verify the environment:

```bash
python -m pip install -c constraints/python312-stable.txt -e '.[full]'
python -m pip check
```

Platform markers select the Intel-compatible NumPy/Numba/LLVM combination.
Use the complete constraints profile when changing versions; downgrading
NumPy alone can conflict with already installed pandas/SciPy versions.

## `read_abundance_table` transposed my table

**Symptom.** The tdata loads but samples and features are swapped — or, worse,
it loads without error and every downstream number is wrong.

**Cause.** With `orientation="auto"` the reader guesses the layout from the
labels. A samples-as-rows table with **more samples than features** and no
taxonomy-like labels is indistinguishable from a features-as-rows table, and
the guess goes the wrong way.

**Fix.** State the layout explicitly:

```python
import thetaverse as tv
from pathlib import Path

# Tutorial tables that ship with the documentation, located from this page.
DATA = next(
    folder / "docs" / "tutorials" / "data"
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)

# The bundled table stores features as rows and samples as columns.
tdata = tv.io.read_abundance_table(
    DATA / "counts.tsv", orientation="features_are_rows"
)
print(tdata.shape)
```

State it whenever the file layout is known, especially when the labels do not
clearly identify samples and features.

## A reader does not find my tool output

**Symptom.** `read_card` / `read_dbcan` / … raise `FileNotFoundError` naming
the file names they tried.

**Cause.** Per-tool readers recognize specific filenames and layouts under
the path you give them. Search patterns and supported directory depth vary
by reader; renamed or unsupported reports may not match.

**Fix.** Point the reader at the tool's own output directory
(`results/card`, not `results`), or use `tv.io.read_mtdata` on the results
root to run every registered reader that finds its input.

## Jupyter kernel and installed environment disagree

**Symptom.** A notebook cannot import `thetaverse`, reports an older version, or
raises `AttributeError: module 'thetaverse.datasets' has no attribute
'mag_tutorial'` even though the terminal can import it.

**Cause.** The kernel has its own Python executable and site-packages. Installing
with a shell `pip` does not necessarily update the selected kernel, and an old
editable install can keep pointing at another checkout.

**Fix.** Install into the interpreter that runs the kernel, then restart it:

```python
import sys
from pathlib import Path

print(Path(sys.executable).name, "runs this kernel")
print("virtual environment active:", sys.prefix != sys.base_prefix)
```

`sys.executable` in the notebook is the path to use for `python -m pip install
-e '.[plot]'`; `%pip install -e '.[plot]'` in the notebook does the same. After
restart, verify both `thetaverse.__file__` and `thetaverse.__version__` before
running the MAG cells.

## Non-ASCII or deeply nested paths fail

**Symptom.** A reader raises `FileNotFoundError` or an external tool cannot open
an otherwise existing file under a path containing non-ASCII characters or many
nested directories.

**Cause.** Some upstream tools and older binary dependencies do not handle
Windows path encoding or Windows path-length limits consistently.

**Fix.** Copy the inputs to a short ASCII path such as `C:\tv-work\mag`, pass
`pathlib.Path` objects rather than hand-quoted shell strings, and keep outputs
in a separate short directory. Do not rename only the parent directory while a
bundle or tool run is active.

## MAG tutorial fixture is missing or fails its checksum

**Symptom.** `tv.datasets.mag_tutorial()` raises `FileNotFoundError` for a
package resource or `ValueError` for a SHA256 mismatch.

**Cause.** The installation is incomplete or stale, the wheel was built without
`thetaverse.datasets` package data, or a resource was modified after packaging.
The loader intentionally fails closed when bytes do not match `manifest.json`.

**Fix.** Reinstall from the checkout with `python -m pip install --force-reinstall
-e .` and call the loader again. Do not copy individual TSV files into the
source tree or edit packaged fixtures. For a wheel, inspect that
`thetaverse/datasets/data/mag/manifest.json` and the TSV files are present, then
reinstall the corrected wheel. The manifest must keep
`"status": "synthetic_teaching_data"`.

## MAG identifiers differ across tables

**Symptom.** Quality filtering, CoverM slicing, Bakta slicing or membership
joins return empty or partial results even though each table looks valid.

**Cause.** One report uses `MAG01`, another `MAG01.fa`, a directory name, or a
different case. The MAG readers preserve identifiers and do not guess aliases.

**Fix.** Build one explicit canonical MAG-ID crosswalk before joining. Compare
`set(quality["genome"])`, CoverM columns, Bakta rows and membership
`genome_id` values, then apply the same mapping everywhere. Keep IDs as strings,
strip only known surrounding whitespace, and avoid fuzzy matching.

## Coassembly scope is ambiguous

**Symptom.** A coassembled cohort has the wrong number of samples, duplicated
read support, or MAGs that cannot be traced back to their contributing samples.

**Cause.** A MAG table alone does not encode which samples were coassembled.
Treating each MAG as a sample or assigning every sample to every assembly
changes the experimental unit.

**Fix.** Carry `assemblies` and `assembly_samples` explicitly. Each contig and
membership row must name its `assembly_id`, and that ID must resolve to the
actual contributor samples. The synthetic fixture uses one `assembly01` with
eight contributors; replace it with the real scope rather than inferring scope
from filenames.

## MIMAG marker evidence is missing

**Symptom.** `summarize_mimag_quality` reports `insufficient_evidence` or leaves
marker fields missing.

**Cause.** The input contains only completeness and contamination. MIMAG also
requires explicit 5S/16S/23S rRNA and tRNA evidence; ANI, genome size or a high
quality score cannot substitute for those markers.

**Fix.** Use `tv.mag.read_mimag_quality` with the real marker columns or its
explicit column-name arguments, then pass that table to
`tv.mag.summarize_mimag_quality`. Keep absent markers missing and report the
insufficient-evidence status. The bundled synthetic fixture intentionally ships
no rRNA/tRNA evidence.

## CoverM units or table direction are wrong

**Symptom.** Relative abundance sums to `1` where the plot says percent, sums to
`100` where a fraction is expected, or samples and MAGs appear transposed.

**Cause.** CoverM can report TPM, relative abundance, mean coverage, covered
fraction and other metrics. The wide fixture stores MAGs as rows and samples as
columns; `read_coverm` returns samples as rows and MAGs as columns.

**Fix.** Select the metric explicitly, for example
`tv.mag.read_coverm(path, method="tpm")`, and inspect the resulting `unit`.
Convert fractions to percent only when requested, and do not relabel TPM or
coverage as relative abundance. If a table is transposed, reshape it before
calling the reader rather than swapping axis labels afterward.

## Bundle or Zarr reload fails

**Symptom.** `read_project_bundle` cannot find a component, raises a missing
PyArrow/Zarr dependency error, or reloads a different schema.

**Cause.** Only part of a bundle was copied, the output was moved while writing,
the `bundle` extra is absent, or the reader and writer versions are incompatible.

**Fix.** Install `thetaverse[bundle]`, finish the write, and keep the complete
returned bundle path together. Reload from that path with the same ThetaVerse
environment; do not rename or remove inner Zarr/metadata files. If moving a
bundle between environments, upgrade or migrate it explicitly instead of
silently mixing schema versions.

## Output directory is not empty

**Symptom.** An example raises `ValueError` because the requested output
directory already contains files.

**Cause.** The examples protect review outputs from accidental overwrite. The
MAG example only clears managed paths under `examples/output`; external paths
must be empty.

**Fix.** Choose a new empty directory, archive the previous run, or remove the
old outputs yourself. For the managed MAG example directory, rerun
`python examples/mag.py --output-dir examples/output/mag`; for any other path,
create a fresh directory before passing it with `--output-dir`.

## MAG pilot tool or database version/structure is wrong

**Symptom.** Preflight reports `probe_failed`, a database is `missing`/`invalid`,
P1a-G1 remains blocked, or a pilot comparison uses a different version from the
preregistration.

**Cause.** A command name resolves to another installation, a version probe
fails, a database environment variable points to an empty or incompatible tree,
the database release changed after preregistration, or no successful
`structure_check` was recorded.

**Fix.** Pin explicit `--tool NAME=PATH` and `--database NAME=PATH` values, record
version-probe output and SHA256, and run the database-specific structure check.
For P1a the required set is thirteen tools and GTDB-Tk, CheckM2 and GUNC
databases. A non-empty path or successful `--version` is inventory evidence,
not compatibility evidence. Change the preregistration and use a new output
directory when an identity changes; do not relabel an old run with the new
version.

## MAG pilot rejects `execution_mode`

**Symptom.** Validation reports an invalid or incompatible `execution_mode`, or
a real pilot is blocked because it declares `host`.

**Cause.** The field is missing or is not `host`/`container`, or
`data_state="real_workflow_pilot"` was paired with host execution.

**Fix.** Set `execution_mode="container"` for every real pilot. Reserve `host`
for an explicitly marked `synthetic_contract_test`; it cannot support a real
workflow or container-reproducibility claim. If you change execution mode, issue
a new preregistration and output directory rather than editing a started run.

## MAG pilot container runtime is missing or not actually used

**Symptom.** P1a-G1/P1a-G3 is blocked, the runtime cannot start, or the report
contains an image digest but no runtime launch evidence.

**Cause.** No immutable image was selected, a mutable tag such as `latest` was
used, the digest is a placeholder, WSL/container runtime is unavailable, or the
harness only recorded container metadata while executing a host subprocess.

**Fix.** Record a real `sha256:` image digest and set `container.image` to the
exact `<repository>@sha256:<digest>` reference. Verify that the declared runtime
can inspect and execute that image. Container mode must launch the positive paths
through that runtime and retain the runtime version, image probe, launched
command, logs and exit codes. Do not invent a digest, treat a tag as immutable, or
call a digest-only or host-subprocess run container reproducibility. The harness
mounts inputs, tools and databases read-only and rechecks their identities after
execution. Missing runtime enforcement keeps the real pilot blocked; in the
current environment WSL, Docker, Podman, Singularity and Apptainer are unavailable.

## MAG preflight output is inside a protected database

**Symptom.** Preflight refuses an output directory beneath a declared database,
or a post-write identity recheck fails.

**Cause.** Report writes would mutate the database inventory after its entries
were hashed, or the output path collides with a protected input/tool/database.

**Fix.** Choose a new output directory outside every declared input, tool file
and database directory. Do not move the database into the report directory or
weaken the containment check. If a protected identity changed during the run,
record the failure and restart from verified inputs.

## FASTQ mates do not pair correctly

**Symptom.** Pair validation fails, read counts differ, a later record is
truncated, or downstream mapping uses the wrong sample even though both files
exist.

**Cause.** R1/R2 were swapped, mate identifiers do not match, one mate is
truncated, files come from different runs, or filenames were changed without
preserving the sample mapping.

**Fix.** Verify the accession, layout, expected insert size, read identifiers and
per-mate read counts before pilot execution. P1a-G1 requires full-length pairing
across every record in both files, including counts, order, mate identifiers and
truncation; checking only the first record is insufficient. Keep the original
filenames and an explicit sample-to-mate mapping. Preflight checks file identity,
not full biological pairing; an `inventory_complete` inventory cannot repair a
bad pair.

## Preflight rejects duplicate input contents

**Symptom.** Two input paths are present, but preflight reports
`duplicate_input_contents` and `blocked`.

**Cause.** The files have different paths but identical SHA256 content. A copied
R1 file cannot serve as R2.

**Fix.** Supply the actual, content-distinct mate files and verify their hashes.
Do not edit the recorded hash, append bytes to fake a difference or pass the same
file twice. Preflight intentionally deduplicates by SHA256 content rather than
by path.

## A capability contract is `declared_only`

**Symptom.** `check_capability_contract("mag.assemble", state)` or another
non-enforced contract returns `contract_not_enforced_declared_only`.

**Cause.** Only `mag.validate_inputs`, `mag.qc`, `mag.relations` and `mag.bundle`
have executable contract checkers. The other eight contracts are discovery and
preregistration metadata, not enforced runtime postconditions.

**Fix.** Do not interpret the token as a pass or a tool failure. Use the contract
to declare required tools, inputs, outputs and failure modes, then verify the
actual command, identity, output schema and comparison in the P1a pilot. An
`enforced` checker validates supplied state when called; it still does not run
external tools or establish biological validity.

## An enforced capability contract is still pending

**Symptom.** Validation reports `inventory_complete`, but `mag.qc`,
`mag.relations` or `mag.bundle` is `pending_postcondition` rather than `passed`.

**Cause.** These contracts require outputs that do not exist during validation.
G1 enforces only `mag.validate_inputs`; QC is assessed after the declared quality
table exists, and relation/bundle checks run at G5.

**Fix.** Do not edit the validation report or treat pending as passed. Declare
the quality-table postcondition, run only with explicit authorization, and inspect
the G4/G5 checker results. A run cannot pass while a required postcondition is
pending or failed.

## `min_gene_frac` fails because `gene_frac` is missing

**Symptom.** `screen_ani_hits(..., min_gene_frac=...)` raises a validation error
naming `gene_frac`.

**Cause.** The input contains AF but no explicit gene-fraction measurement, or
one or more rows have missing/invalid `gene_frac`.

**Fix.** Import the real `gene_frac` column and validate finite fractions in
`[0, 1]` for every screened row. Do not substitute AF: aligned fraction and gene
fraction answer different questions. If gene fraction was not measured, omit
the threshold and report that the gene-fraction screen was not assessed. The
deprecated `assign_shared_unique_genomes` alias retains its historical fallback,
but that fallback is not the new API's scientific default.

## MAG pilot stops in a partial state

**Symptom.** Some stages have outputs, the run has no final `passed` report, and
the directory contains a partial execution record.

**Cause.** The process was interrupted, a stage failed, or required outputs were
not produced.

**Fix.** Treat `partial` as progress, not success. Inspect the P1a-G3/P1a-G4 gate
records, stage manifest, raw logs and output hashes. Resume only through the
harness's declared mechanism and only when the full execution identity and
artifact hashes still match. If safe resume is not available, use a new output
directory and record a fresh run. If the run cannot be completed, record
`failed`; never promote partial outputs to `passed`.

## MAG pilot resume rejects changed identity or tampered artifacts

**Symptom.** `--resume` refuses the run after a specification, input, tool,
database, container, `execution_mode`, terminal report or artifact change, or
after a report/gate/execution record was edited.

**Cause.** Resume is fail-closed. It compares the complete execution identity,
terminal-report integrity and execution records, and recomputes artifact hashes
before reuse. A checksum or report mismatch is treated as tampering, not as a
cache miss to repair silently.

**Fix.** Preserve the original report and inspect the reported mismatch. If the
change is legitimate, create a new preregistration and output directory and run
again with explicit authorization. Do not edit hashes, replace cached files in
place or force a resume. P1a-G6 must include a tamper-resume negative control
that is rejected for the expected reason.

## MAG pilot cache misses or reuses stale output

**Symptom.** A rerun does not hit the expected cache, or a cached result appears
after an input/tool/database/container/execution-mode/parameter change.

**Cause.** The execution identity changed, the cache was populated by a different
specification, an output was deleted or modified, or the cached record is stale.

**Fix.** Compare input SHA256, tool/database hashes and versions, container
runtime/digest, `execution_mode`, argv and specification identity. A miss after a
legitimate change is expected. Missing or tampered outputs must invalidate reuse
and trigger a verified rerun; do not copy files into the cache or edit hashes to
force a hit.

## Self-contained MAG bundle fails after moving

**Symptom.** P1a-G5 reports `missing_payload`, an integrity mismatch, or a bundle
that reloads only from its original directory.

**Cause.** The bundle was written as `metadata-only`, an artifact was not
registered, a payload was not copied, the bundle was moved while writing, an
absolute path was retained, or the payload changed after its checksum was
recorded.

**Fix.** Register every payload, record checksums, and write with
`bundle_mode="self-contained"`. Keep the complete returned bundle directory, move
or copy it to a temporary directory, reload it there and compare artifact sets,
relative paths, hashes, relations and provenance. P1a-G5 requires this relocated
reload; a same-path reload is insufficient. Do not call a metadata-only bundle
portable or self-contained; its paths are labels, not payload references.

## `tools.evidence.mag_pilot` is unavailable

**Symptom.** Python reports `No module named tools.evidence.mag_pilot`.

**Cause.** The command is being run outside the repository root, from an
installation that does not include the source-tree evidence tools, or from a
checkout that predates the harness.

**Fix.** Run from the repository root with the source tree importable, or use the
delivered source snapshot. Confirm `python -m tools.evidence.mag_pilot --help`
works. The harness validates preregistrations, runs declared commands and
collects evidence; it is not a MAG workflow executor and does not install missing
tools or turn an `inventory_complete` report into an authorized real pilot. Keep
the current state `blocked` until real inputs, tools, databases, container
runtime/digest and an independent baseline are available.
