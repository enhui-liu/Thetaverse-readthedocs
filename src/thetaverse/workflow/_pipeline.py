"""Local A/B command DAGs; scientific end-to-end validation remains separate."""

from __future__ import annotations

import json
import shutil
import sys
from dataclasses import replace
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..external import get_runner
from ..workflows import Step, Workflow, build_workflow
from ._manifest import validate_paired_manifest

_HERE = Path(__file__).resolve().parent
_B_RESOURCES = (
    "checkm2_db",
    "gunc_db",
    "gtdb_db",
    "amrfinder_db",
    "genomad_db",
    "dbcan_db",
    "das_db",
)


def build_reference_workflow(
    name,
    *,
    manifest,
    resources,
    output_dir,
    sample_metadata=None,
    threads=1,
    parameters=None,
    executables=None,
):
    """Build a shell-free, per-sample A or B Workflow without writing files.

    ``manifest`` is an explicit paired-read DataFrame. All samples must have
    metadata when supplied. Planning checks paths but full FASTQ scanning is a
    first runtime step. Output paths use ordinal keys, never untrusted IDs.

    A needs host_reference, metaphlan_db, metaphlan_index, nucleotide/protein
    HUMAnN databases. B additionally needs all seven named database resources
    in _B_RESOURCES. Resource versions in parameters are declarations, not
    independently attested database identities. Missing paths may be planned;
    execution refuses them. No software/database installation is performed.

    B assembles each sample independently and maps that sample to its assembly.
    CONCOCT follows cut/coverage/cluster/merge, not a MetaBAT depth-table alias.
    Dynamic bin annotation is deferred until real DAS Tool outputs exist.
    Zero selected bins stops the DAG, without fabricating a MAG or bundle.
    All DAS bins are quality-reported, not silently filtered as high quality.

    Returned Workflow.verified is execution evidence only, never L4 or a strict
    external-reference reproduction. Use .plan() to review or .run(dry_run=True)
    to inspect. Native execution is intended for local Linux/WSL with separately
    installed dependencies. Run once per output directory at a time.
    """
    if name not in {"A", "B"}:
        raise ValidationError(
            "only project-plan A/B can be built; archived reference profiles need their historical lock"
        )
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValidationError("threads must be a positive integer")
    if not isinstance(resources, dict):
        raise ValidationError("resources must be an explicit mapping")
    manifest = validate_paired_manifest(manifest)
    if sample_metadata is not None and not isinstance(sample_metadata, pd.DataFrame):
        raise ValidationError("sample_metadata must be a DataFrame")
    metadata = (
        pd.DataFrame({"sample_id": manifest.sample_id})
        if sample_metadata is None
        else sample_metadata.copy(deep=True)
    )
    if (
        not isinstance(metadata, pd.DataFrame)
        or "sample_id" not in metadata
        or metadata.columns.has_duplicates
    ):
        raise ValidationError("metadata needs unique columns including sample_id")
    if metadata.sample_id.duplicated().any() or set(metadata.sample_id) != set(manifest.sample_id):
        raise ValidationError("metadata sample IDs must match the complete manifest exactly")
    # JSON serialization refuses NaN instead of silently corrupting metadata.
    metadata_rows = metadata.to_dict("records")
    try:
        json.dumps(metadata_rows, allow_nan=False)
    except (ValueError, TypeError) as exc:
        raise ValidationError("metadata must contain finite JSON-compatible values") from exc
    params = dict(parameters or {})
    allowed = {"fastp", "assembly", "metaphlan_index", "versions", "humann_unit"}
    if set(params) - allowed:
        raise ValidationError(f"unknown reference parameters {sorted(set(params) - allowed)}")
    for label, permitted in {
        "fastp": {
            "--qualified_quality_phred",
            "--cut_tail",
            "--disable_adapter_trimming",
            "--dont_eval_duplication",
            "--length_required",
            "--detect_adapter_for_pe",
        },
        "assembly": {"min_contig_len", "memory", "preset", "--k-list"},
    }.items():
        if not isinstance(params.get(label, {}), dict) or set(params.get(label, {})) - permitted:
            raise ValidationError(
                f"unsupported {label} parameters; output/input overrides are forbidden"
            )
    versions = dict(params.get("versions", {}))
    if name == "A" and params.get("humann_unit") not in {None, "RPK"}:
        raise ValidationError(
            "this reference uses native HUMAnN abundance output, only RPK or unknown"
        )
    required = ["host_reference"] + (
        list(_B_RESOURCES)
        if name == "B"
        else ["metaphlan_db", "humann_nucleotide_db", "humann_protein_db"]
    )
    if missing := set(required) - set(resources):
        raise ValidationError(f"missing resource declarations {sorted(missing)}")
    source = {key: Path(resources[key]).expanduser().resolve() for key in required}
    if name == "A" and not isinstance(params.get("metaphlan_index"), str):
        raise ValidationError("A requires an explicit metaphlan_index; latest is not allowed")
    if name == "A" and (
        not params["metaphlan_index"].strip() or params["metaphlan_index"] == "latest"
    ):
        raise ValidationError("supply an immutable MetaPhlAn database index")
    root = Path(output_dir).expanduser().resolve()
    all_inputs = [*source.values(), *[Path(x) for c in ["reads_1", "reads_2"] for x in manifest[c]]]
    if any(p == root or root in p.parents or p in root.parents for p in all_inputs):
        raise ValidationError("reference inputs and output directory must not overlap")
    if name == "B" and not str(root).isascii():
        raise ValidationError(
            "use an ASCII B output path because native QUAST rejects non-ASCII paths"
        )
    executables = {
        k: [str(x) for x in v] if isinstance(v, (list, tuple)) else str(v)
        for k, v in dict(executables or {}).items()
    }
    valid_tools = {
        "fastp",
        "bowtie2",
        "bowtie2-build",
        "samtools",
        "megahit",
        "quast",
        "metabat2",
        "jgi_summarize_bam_contig_depths",
        "run_MaxBin.pl",
        "cut_up_fasta.py",
        "concoct_coverage_table.py",
        "concoct",
        "merge_cutup_clustering.py",
        "DAS_Tool",
        "checkm2",
        "gunc",
        "gtdbtk",
        "prodigal",
        "amrfinder",
        "run_dbcan",
        "genomad",
        "metaphlan",
        "humann",
    }
    if set(executables) - valid_tools:
        raise ValidationError(
            f"unknown executable overrides {sorted(set(executables) - valid_tools)}"
        )
    steps = []
    helper_sources = tuple(_HERE.glob("*.py"))

    def prefix(tool):
        explicit = executables.get(tool)
        if explicit is None:
            return [shutil.which(tool) or tool]
        values = [explicit] if isinstance(explicit, (str, Path)) else list(explicit)
        if not values or any(not isinstance(x, (str, Path)) or not str(x) for x in values):
            raise ValidationError("executable overrides must be nonempty argv prefixes")
        return list(map(str, values))

    def command(label, tool, argv, files, outputs, parents=(), *, prepare=(), env=()):
        actual = prefix(tool) + list(map(str, argv))
        binaries = tuple(Path(x).resolve() for x in prefix(tool) if Path(x).is_file())
        steps.append(
            Step(
                label,
                tuple(actual),
                tuple(dict.fromkeys([*files, *binaries])),
                tuple(outputs),
                tuple(parents),
                None,
                True,
                tuple(env),
                tuple(prepare),
            )
        )

    def task(label, operation, payload, files, outputs, parents=()):
        extra_binaries = []
        prefixes = [payload.get("argv", [])] + [prefix(k) for k in payload.get("executables", {})]
        for values in prefixes:
            extra_binaries.extend(
                Path(x).resolve() for x in values if isinstance(x, str) and Path(x).is_file()
            )
        steps.append(
            Step(
                label,
                (
                    sys.executable,
                    "-m",
                    "thetaverse.workflow._tasks",
                    operation,
                    json.dumps(payload, allow_nan=False),
                ),
                tuple(dict.fromkeys([*files, *helper_sources, *extra_binaries])),
                tuple(outputs),
                tuple(parents),
            )
        )

    def recipe(label, recipe_name, inputs, directory, parents=(), options=None):
        workflow = build_workflow(
            recipe_name, inputs=inputs, output_dir=directory, threads=threads, options=options
        )
        names = {s.name for s in workflow.steps}
        for step in workflow.steps:
            argv = list(step.argv)
            native_name = Path(argv[0]).name
            overridden = native_name in executables
            if overridden:
                argv = prefix(native_name) + argv[1:]
            dependencies = (
                tuple(label + "." + p for p in step.depends_on)
                if step.depends_on
                else tuple(parents)
            )
            steps.append(
                replace(
                    step,
                    name=label + "." + step.name,
                    argv=tuple(argv),
                    depends_on=dependencies,
                    tool=None if overridden else step.tool,
                    prepare_dirs=tuple(
                        dict.fromkeys(
                            [
                                *step.prepare_dirs,
                                *([workflow.work_dir] if not step.depends_on else []),
                            ]
                        )
                    ),
                )
            )
        return tuple(
            label + "." + s.name
            for s in workflow.steps
            if not any(s.name in x.depends_on for x in workflow.steps)
        ), names

    checked = root / "input_verification.json"
    input_rows = manifest.to_dict("records")
    task(
        "input_check",
        "manifest",
        {"rows": input_rows, "output": str(checked)},
        [Path(row[c]) for row in input_rows for c in ["reads_1", "reads_2"]],
        [checked],
    )
    imports, import_parents = [], []
    for position, row in enumerate(input_rows):
        key = f"s{position:04d}"
        sid = row["sample_id"]
        work = root / key
        q1, q2 = work / "qc/R1.fastq", work / "qc/R2.fastq"
        qc = get_runner("fastp", dry_run=True).build_command(
            row["reads_1"],
            q1,
            reads_2=row["reads_2"],
            output_2=q2,
            threads=threads,
            html=work / "qc/report.html",
            json=work / "qc/report.json",
            **dict(params.get("fastp", {})),
        )
        command(
            key + ".qc",
            "fastp",
            qc[1:],
            [Path(row["reads_1"]), Path(row["reads_2"]), checked],
            [q1, q2, work / "qc/report.html", work / "qc/report.json"],
            ["input_check"],
        )
        host_end, _ = recipe(
            key + ".host",
            "host_removal",
            {"host_reference": source["host_reference"], "reads_1": q1, "reads_2": q2},
            work / "host",
            [key + ".qc"],
        )
        r1, r2 = work / "host/fastq/nonhost_R1.fastq", work / "host/fastq/nonhost_R2.fastq"
        if name == "A":
            combined = work / "profiling_reads.fastq"
            task(
                key + ".concat",
                "concat",
                {"reads": [str(r1), str(r2)], "output": str(combined)},
                [r1, r2],
                [combined],
                host_end,
            )
            profile = work / "taxonomy/profile.tsv"
            argv = get_runner("metaphlan", dry_run=True).build_command(
                combined,
                profile,
                nproc=threads,
                bowtie2out=work / "taxonomy/mapping.bowtie2.bz2",
                **{
                    "--bowtie2db": source["metaphlan_db"],
                    "--index": params["metaphlan_index"],
                    "--offline": True,
                },
            )
            command(
                key + ".taxonomy",
                "metaphlan",
                argv[1:],
                [combined, source["metaphlan_db"]],
                [profile, work / "taxonomy/mapping.bowtie2.bz2"],
                [key + ".concat"],
            )
            functional = work / "humann"
            argv = get_runner("humann", dry_run=True).build_command(
                combined,
                functional,
                output_basename="sample",
                threads=threads,
                nucleotide_database=source["humann_nucleotide_db"],
                protein_database=source["humann_protein_db"],
                taxonomic_profile=profile,
            )
            # The output directory admits both unnumbered HUMAnN3 and numbered
            # table names. The import task requires exactly one of each kind.
            command(
                key + ".function",
                "humann",
                argv[1:],
                [combined, profile, source["humann_nucleotide_db"], source["humann_protein_db"]],
                [functional],
                [key + ".taxonomy"],
            )
            imports.append({"sample_id": sid, "profile": str(profile), "humann": str(functional)})
            import_parents.append(key + ".function")
            continue
        end, _ = recipe(
            key + ".assembly",
            "assembly",
            {"reads_1": r1, "reads_2": r2},
            work / "assembly",
            host_end,
            options={"assemble": dict(params.get("assembly", {}))},
        )
        contigs = work / "assembly/assembly/final.contigs.fa"
        mapped, _ = recipe(
            key + ".mapping",
            "read_mapping",
            {"contigs": contigs, "reads_1": r1, "reads_2": r2},
            work / "mapping",
            end,
        )
        bam = work / "mapping/reads.bam"
        binned, _ = recipe(
            key + ".metabat", "binning", {"contigs": contigs, "bam": bam}, work / "metabat", mapped
        )
        depth = work / "metabat/depth.tsv"
        abundance = work / "maxbin/abundance.tsv"
        task(
            key + ".maxbin_depth",
            "maxbin_depth",
            {"depth": str(depth), "output": str(abundance)},
            [depth],
            [abundance],
            [key + ".metabat.depth"],
        )
        argv = get_runner("maxbin", dry_run=True).build_command(
            contigs, work / "maxbin/bins/bin", abundance_file=abundance, threads=threads
        )
        command(
            key + ".maxbin",
            "run_MaxBin.pl",
            argv[1:],
            [contigs, abundance],
            [work / "maxbin/bins"],
            [key + ".maxbin_depth"],
            prepare=[work / "maxbin/bins"],
        )
        cut, bed = work / "concoct/contigs_10K.fa", work / "concoct/contigs_10K.bed"
        task(
            key + ".cut",
            "capture",
            {
                "argv": [
                    *prefix("cut_up_fasta.py"),
                    str(contigs),
                    "-c",
                    "10000",
                    "-o",
                    "0",
                    "--merge_last",
                    "-b",
                    str(bed),
                ],
                "output": str(cut),
            },
            [contigs],
            [cut, bed],
            end,
        )
        coverage = work / "concoct/coverage.tsv"
        task(
            key + ".coverage",
            "capture",
            {
                "argv": [*prefix("concoct_coverage_table.py"), str(bed), str(bam)],
                "output": str(coverage),
            },
            [bed, bam, Path(str(bam) + ".bai")],
            [coverage],
            [key + ".cut", *mapped],
        )
        cluster = work / "concoct/clustering"
        command(
            key + ".concoct",
            "concoct",
            [
                "--composition_file",
                str(cut),
                "--coverage_file",
                str(coverage),
                "-b",
                str(cluster) + "/",
                "--threads",
                str(threads),
                "--seed",
                "1",
            ],
            [cut, coverage],
            [cluster],
            [key + ".coverage"],
        )
        merged = work / "concoct/clustering_merged.csv"
        task(
            key + ".cluster_merge",
            "capture",
            {
                "argv": [
                    *prefix("merge_cutup_clustering.py"),
                    str(cluster / "clustering_gt1000.csv"),
                ],
                "output": str(merged),
            },
            [cluster],
            [merged],
            [key + ".concoct"],
        )
        tables = work / "bin_tables"
        task(
            key + ".bin_tables",
            "bin_tables",
            {
                "contigs": str(contigs),
                "metabat": str(work / "metabat/bins"),
                "maxbin": str(work / "maxbin/bins"),
                "concoct": str(merged),
                "output": str(tables),
            },
            [contigs, work / "metabat/bins", work / "maxbin/bins", merged],
            [tables],
            [*binned, key + ".maxbin", key + ".cluster_merge"],
        )
        das = work / "das"
        command(
            key + ".das",
            "DAS_Tool",
            [
                "-i",
                ",".join(str(tables / (x + ".tsv")) for x in ["metabat", "maxbin", "concoct"]),
                "-l",
                "metabat,maxbin,concoct",
                "-c",
                str(contigs),
                "-o",
                str(das / "sample"),
                "--write_bins",
                "--search_engine",
                "diamond",
                "--threads",
                str(threads),
                "--dbDirectory",
                str(source["das_db"]),
            ],
            [contigs, tables, source["das_db"]],
            [das],
            [key + ".bin_tables"],
            prepare=[das],
        )
        bins = work / "selected_bins"
        task(
            key + ".select_bins",
            "select_bins",
            {
                "contigs": str(contigs),
                "input": str(das / "sample_DASTool_bins"),
                "output": str(bins),
            },
            [contigs, das],
            [bins],
            [key + ".das"],
        )
        quality = work / "checkm2"
        argv = get_runner("checkm2", dry_run=True).build_command(
            bins, quality, threads=threads, database_path=source["checkm2_db"]
        )
        command(
            key + ".quality",
            "checkm2",
            argv[1:],
            [bins, source["checkm2_db"]],
            [quality],
            [key + ".select_bins"],
        )
        gunc = work / "gunc"
        argv = get_runner("gunc", dry_run=True).build_command(
            bins, gunc, db_file=source["gunc_db"], threads=threads
        )
        command(
            key + ".gunc",
            "gunc",
            argv[1:],
            [bins, source["gunc_db"]],
            [gunc],
            [key + ".select_bins"],
        )
        tax = work / "gtdbtk"
        argv = get_runner("gtdbtk", dry_run=True).build_command(bins, tax, cpus=threads)
        command(
            key + ".taxonomy",
            "gtdbtk",
            argv[1:],
            [bins, quality, gunc, source["gtdb_db"]],
            [tax],
            [key + ".quality", key + ".gunc"],
            env=[("GTDBTK_DATA_PATH", str(source["gtdb_db"]))],
        )
        annotations = work / "annotations"
        task(
            key + ".annotation",
            "annotate_bins",
            {
                "bins": str(bins),
                "output": str(annotations),
                "threads": threads,
                "resources": {
                    k: str(source[k]) for k in ["amrfinder_db", "genomad_db", "dbcan_db"]
                },
                "executables": executables,
            },
            [bins, *[source[k] for k in ["amrfinder_db", "genomad_db", "dbcan_db"]]],
            [annotations],
            [key + ".quality", key + ".gunc"],
        )
        imports.append(
            {
                "sample_id": sid,
                "key": key,
                "contigs": str(contigs),
                "bins": str(bins),
                "quality": str(quality),
                "gunc": str(gunc),
                "taxonomy": str(tax),
                "annotations": str(annotations),
                "depth": str(depth),
            }
        )
        import_parents.extend([key + ".taxonomy", key + ".annotation"])
    bundle = root / "project.thetaverse"
    files = [Path(item[k]) for item in imports for k in item if k not in {"sample_id", "key"}]
    task(
        "typed_bundle",
        "import_" + name.lower(),
        {
            "samples": imports,
            "metadata": metadata_rows,
            "output": str(bundle),
            "versions": versions,
            "humann_unit": params.get("humann_unit"),
            "execution_state": str(root / ".workflow"),
            "execution_steps": [s.name for s in steps],
        },
        files,
        [bundle],
        import_parents,
    )
    return Workflow(steps, work_dir=root / ".workflow")


def reference_subworkflow(workflow, targets):
    """Select named targets and all ancestors, retaining verified stage caches.

    The selected commands may finish while the complete reference remains
    unexecuted. This never promotes scientific maturity or claims a full run.
    Only one invocation may use the shared work_dir at any time.
    """
    if not isinstance(workflow, Workflow):
        raise ValidationError("supply a built Workflow")
    targets = [targets] if isinstance(targets, str) else list(targets)
    by_name = {s.name: s for s in workflow.steps}
    if not targets or set(targets) - set(by_name):
        raise ValidationError("targets must name existing workflow steps")
    selected = set()

    def add(name):
        if name in selected:
            return
        selected.add(name)
        for parent in by_name[name].depends_on:
            add(parent)

    for name in targets:
        add(name)
    return Workflow([s for s in workflow.steps if s.name in selected], work_dir=workflow.work_dir)
