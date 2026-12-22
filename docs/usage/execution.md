# Optional tool execution

ThetaVerse can read existing results or explicitly run separately installed
tools. The optional `external`, `workflows` and `capabilities` namespaces add
execution without adding tool binaries or reference databases to core imports.
The [capability inventory](capability-matrix.md) distinguishes these forms of support.

The reference workflow orchestration currently targets Linux or WSL. Native
Windows support covers the package, readers and tests; it is not a claim that
the complete reference workflows have been executed on Windows.

## Inspect before running

```python
import thetaverse as tv

plan = tv.capabilities.plan_tool(
    "megahit", {"reads_1": "reads.fastq.gz", "output_dir": "assembly"}
)
assert plan["dry_run"] and not plan["executed"]
print(plan["argv"])

workflow = tv.workflows.build_workflow(
    "assembly", inputs={"reads_1": "reads.fastq.gz"},
    output_dir="analysis", threads=4,
)
# Step names and programs; the plan also holds absolute paths of this machine.
print([(step["name"], step["argv"][0]) for step in workflow.plan()["steps"]])
preview = workflow.run(dry_run=True)
assert not preview.verified
print("verified:", preview.verified)
```

Planning constructs argument lists without launching programs or making output
directories. Database paths provided during planning are preserved even when
the databases are not yet installed. Inspect plans before executing them.

A real run needs the input reads and the installed programs. Without them the
workflow stops before launching anything:

```python
from thetaverse.core.exceptions import ValidationError

project = tv.datasets.toy_mtdata()  # your ThetaData or MuThetaData
try:
    result = workflow.run(resume=True, max_workers=2, timeout=3600)
    result.attach_provenance(project)
except ValidationError as error:
    print(str(error).split(": [")[0])  # the missing input is named in the full message
```

`max_workers` limits simultaneous programs; `threads` controls each tool.
Choose their product to fit the allocated CPU budget. A failure stops new
dependent work; already running independent commands finish. Per-step logs and
manifests remain in the workflow directory so successful work can resume.

## Workflow recipes

| Recipe | Required input keys | Commands |
| --- | --- | --- |
| `sra` | `accession` (SRR/ERR/DRR run ID) | SRA Toolkit prefetch → fasterq-dump |
| `host_removal` | `host_reference`, `reads_1` (optional `reads_2`) | Bowtie 2 index → align → samtools unmapped selection → name sort → FASTQ |
| `assembly` | `reads_1` (optional `reads_2`) | MEGAHIT → QUAST |
| `read_mapping` | `contigs`, `reads_1` (optional `reads_2`) | Bowtie 2 index → map → samtools sort → index |
| `binning` | `contigs`, `bam` | Coverage depth → MetaBAT 2 |
| `mag_quality` | `genomes`, `checkm2_db` | CheckM2 |
| `dereplication` | `genomes_list`, `genomes` | dRep |
| `taxonomy` | `reads_1`, `metaphlan_db` | MetaPhlAn |
| `functional` | `reads_1`, `nucleotide_db`, `protein_db` | HUMAnN |
| `annotation` | `contigs`, `eggnog_db` | Prodigal → eggNOG-mapper |
| `cazy` | `proteins`, `dbcan_db` | dbCAN |
| `mag_taxonomy` | `genomes`, `gtdb_db` | GTDB-Tk |
| `strain` | `bam`, `contigs` | inStrain |
| `phylogeny` | `alignment` | IQ-TREE |

These are explicit command recipes, not biological benchmarks. Use `options`
to supply tool-builder options by step name, visible in `workflow.plan()`.
Other supported tools can be composed using `Step.from_runner` and `Workflow`.
No workflow chooses a biological reference database or downloads one implicitly.
Current recipes target the command interfaces in their adapters: in particular,
HUMAnN 3 table names, the legacy `run_dbcan` CLI, and a large Bowtie 2 index.
Verify your installed tool versions before running production data.

## Read QC and trimming

`external.FastpRunner` runs separately installed fastp for single-end or
paired-end read filtering and trimming. Set `FASTP_EXE` or expose `fastp` on
`PATH`. Named parameters specify input/output paths, reports and threads;
additional fastp filtering options can be passed as a dictionary.

```python
from thetaverse.external import FastpRunner

qc = FastpRunner(dry_run=True, resume=True, manifest_dir="qc/manifests")
preview = qc.filter(
    "sample_R1.fastq.gz", "qc/sample_R1.clean.fastq.gz",
    reads_2="sample_R2.fastq.gz", output_2="qc/sample_R2.clean.fastq.gz",
    html="qc/reports/sample.html", json="qc/reports/sample.json", threads=4,
)
assert preview.dry_run and len(preview.outputs) == 4
print(preview.dry_run, len(preview.outputs), "declared outputs")
```

Set `dry_run=False` to execute. Both read inputs and all four paired-end
outputs are tracked by the manifest, so changing either mate or losing a
report invalidates resume. For single-end input, omit both `reads_2` and
`output_2`. Without explicit report paths, fastp writes `fastp.html` and
`fastp.json` in the current directory; use separate paths for each sample.
Empty cleaned-read files are allowed when every read is filtered out; report
files must exist and be nonempty. Adapter regression tests use simulated
executables; real-tool validation remains separate.

## Host read removal

`host_removal` builds a Bowtie 2 index from an explicitly supplied host FASTA,
aligns reads and exports the unmapped subset with samtools. The reference can
contain multiple host sequences. The recipe does not fetch or construct a
human pangenome; its coverage depends on the reference you supply. Install
Bowtie 2 and samtools separately (`BOWTIE2_EXE`, `BOWTIE2_BUILD_EXE`,
`SAMTOOLS_EXE` or `PATH`).

```python
from thetaverse.workflows import build_workflow

host_filter = build_workflow(
    "host_removal",
    inputs={
        "host_reference": "host.fa",
        "reads_1": "sample_R1.fastq.gz", "reads_2": "sample_R2.fastq.gz",
    },
    output_dir="host-filtered", threads=4,
    options={"map": {"mode": "local", "sensitivity": "sensitive"}},
)
assert not host_filter.run(dry_run=True).verified
print([step["name"] for step in host_filter.plan()["steps"]])
```

An explicit `host_filter.run(resume=True)` executes the plan. Omit `reads_2`
for single-end data. Mapping defaults to the shown local/sensitive preset;
`mode="end-to-end"` and the standard Bowtie 2 sensitivity presets are supported.
The recipe restricts step overrides to those two mapping options so unmapped
records, mate checks and output declarations remain consistent.

For paired input, samtools requires both UNMAP and MUNMAP flags (`-f 12`),
excludes secondary/supplementary records (`-F 2304`), then sorts by query name
before FASTQ conversion. Only complete pairs go to
`fastq/nonhost_R1.fastq` and `fastq/nonhost_R2.fastq`; any orphan or other records
go to separate `singletons.fastq`/`other.fastq` files. Single-end input uses
`-f 4` and writes `fastq/nonhost.fastq`. Empty FASTQ outputs are valid when no
reads remain. All intermediate outputs and six index components are declared
for content-verified resume.

Bowtie 2's `--un-conc` output means failure to align concordantly; this is not
equivalent to requiring both mates unmapped. See the [Bowtie 2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml),
[samtools filtering](https://www.htslib.org/doc/samtools-view.html) and
[FASTQ conversion](https://www.htslib.org/doc/samtools-fasta.html).
An unmapped read is relative to the chosen reference and alignment settings,
not proof that it has no host origin. Contract tests simulate the toolchain;
the optional real-samtools test checks flags/export on artificial SAM records.
Full host-reference alignment validation remains deployment-specific.

`SortmernaRunner` is a separate adapter for [rRNA depletion](https://sortmerna.readthedocs.io/en/stable/).
It is not a substitute for whole-host filtering and is not automatically added
to this workflow.

## SRA retrieval

The `sra` recipe downloads one explicitly selected SRR, ERR or DRR run and
exports uncompressed FASTQ. It does not implement metadata retrieval or
study/query search.
Install SRA Toolkit separately; discovery uses `PATH`, `PREFETCH_EXE` and
`FASTERQ_DUMP_EXE`.

```python
from thetaverse.workflows import build_workflow

sra = build_workflow(
    "sra", inputs={"accession": "SRR000001"},  # example ID; preview only
    output_dir="sra-analysis", threads=4,
    options={"fetch": {"max_size": "20G"}},
)
assert not sra.run(dry_run=True).verified  # no download and no files created
print([step["name"] for step in sra.plan()["steps"]])
```

An explicit `sra.run()` performs the download. The recipe preserves
`sra-analysis/sra/<accession>/`, including sidecar files, and passes that whole
directory to `fasterq-dump`. FASTQ files appear in
`sra-analysis/fastq/<accession>/`. Toolkit's default split-3 mode preserves paired
and unpaired reads; `options={"fastq": {"split_files": True}}` selects split-files.
`temp_dir` and `force` are optional FASTQ-step settings. Overwrite requires
explicit `force=True`. Prefetch's default size limit remains in force when
`max_size` is omitted. See the [SRA Toolkit guide](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)
for disk-space planning and [FASTQ options](https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump).

Standalone adapters provide `SraPrefetchRunner.fetch` and
`FasterqDumpRunner.export`; both place results under `output_dir/<accession>`.
Export requires an existing local accession directory. Workflow manifests hash
the entire archive and FASTQ directories. Output checks require a nonempty SRA
archive and inspect the first record of each nonempty FASTQ; they are not a full
archive-integrity or FASTQ validation. The first-record check limits each line
to less than 1 MiB. Tests use simulated executables and
artificial files. A real remote download has not been verified.

## Resume and provenance

Workflow resume requires a successful manifest matching the command, working
directory, explicit environment overrides, tool version, and SHA256 content of
every declared input and output. Changed, missing or damaged results rerun.
Directories are fingerprinted recursively; this can be expensive for reference
databases. Ambient environment changes are not fully captured: record dependency
versions and supply relevant variables explicitly through `env`.

Declare reference assets as inputs so changing them invalidates cached results.
For custom commands, a database prefix is not the database files: declare the
actual index files or their directory. Reference and output symlinks are rejected
by strict manifests. One work directory supports one active workflow; after a
process crash, check it has stopped before removing a stale `.running` lock.

Some programs refuse to overwrite an existing output directory. A stale result
is never deleted automatically; such tools may require a new output directory
or an explicit tool-specific overwrite option. Invalidate or preserve the old
run deliberately rather than assuming `resume` makes every program restartable.

Direct adapters retain legacy existence-based `resume=True` when no manifest
directory is supplied. For content-verified direct execution, pass both
`resume=True` and `manifest_dir="run-manifests"`. Workflows always use manifests.

## Installation, references and real verification

Install CLI programs in an environment of your choice and expose their
executables through `PATH` or the adapter's `*_EXE` variable. Python bridges
have optional extras: `genes`, `hmmer`, `ani`, `align`, `annotate_io`, `pyeco`.
They are separate from `full`, which remains the downstream analysis stack.

`tv.settings.set_database(name, path)` and documented database environment
variables provide reference discovery. `external.fetch_reference` accepts a
caller-selected HTTPS URL and required SHA256 digest, downloads atomically and
reuses matching files. It does not extract archives. `MakeBlastDbRunner` and
`DiamondRunner` provide separate database-building commands.

```python
from thetaverse.external import available_tools, list_bridges

print(available_tools())  # discovery only; no programs run
print([entry["package"] for entry in list_bridges()])
print(sum(bool(found) for found in available_tools().values()), "programs found on this machine")
```

`external.verification_matrix` distinguishes `missing_executable`,
`missing_package`, `ready_not_verified`, `smoke_failed` and `verified`.
A version/help response cannot establish functional verification. Supply a
`SmokeSpec` with real inputs and fresh output destinations to verify a CLI tool, or a
callable running an actual bridge operation for a Python package.

The optional live tests exercise pyrodigal 3.7.1, pyhmmer 0.12.3, pySkani 0.2.0,
pyFastANI 0.6.2 and pySylph 0.1.3 on artificial sequences. They check actual API
compatibility, genetic-code handling, self-ANI and HMM self-matches. They do not
validate biological sensitivity or database-backed annotation accuracy.

## Agent discovery

```python
import json
from thetaverse.capabilities import agent_catalog, capability_matrix

catalog_json = json.dumps(agent_catalog())
comparison = capability_matrix()
assert len(comparison) == 40
print(sorted(json.loads(catalog_json)), len(comparison), "capability rows")
```

The catalog contains public operation signatures and registered command builders.
`plan_tool` only invokes command builders in dry-run mode. Execution remains an
explicit call through `external` or `workflows`; there is no autonomous agent,
arbitrary dotted-path execution endpoint or hidden shell execution.
