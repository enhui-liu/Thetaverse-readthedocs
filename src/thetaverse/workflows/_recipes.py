"""Command recipes with caller-selected inputs, accessions and databases."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path
from typing import Any

from ._engine import Step, Workflow

RECIPES: dict[str, tuple[str, ...]] = {
    "sra": ("accession",),
    "host_removal": ("host_reference", "reads_1"),
    "assembly": ("reads_1",),
    "read_mapping": ("contigs", "reads_1"),
    "binning": ("contigs", "bam"),
    "mag_quality": ("genomes", "checkm2_db"),
    "dereplication": ("genomes_list", "genomes"),
    "taxonomy": ("reads_1", "metaphlan_db"),
    "functional": ("reads_1", "nucleotide_db", "protein_db"),
    "annotation": ("contigs", "eggnog_db"),
    "cazy": ("proteins", "dbcan_db"),
    "mag_taxonomy": ("genomes", "gtdb_db"),
    "strain": ("bam", "contigs"),
    "phylogeny": ("alignment",),
}


def build_workflow(
    name: str,
    *,
    inputs: Mapping[str, str | Path],
    output_dir: str | Path,
    threads: int = 1,
    options: Mapping[str, Mapping[str, Any]] | None = None,
) -> Workflow:
    """Build a recipe without executing commands or downloading databases.

    ``RECIPES`` lists required input keys. ``reads_2`` is optional for assembly
    and mapping, and for host removal. ``options`` maps step names (visible in ``plan()``) to
    adapter builder keyword arguments. External software versions and reference
    databases must be installed separately; the recipes are contract-tested,
    not a claim of real-environment validation of every supported tool.

    The dereplication recipe requires both the tool's genome-list file and
    its genome directory so changed genome contents invalidate resume.
    HUMAnN uses an explicit output basename to make its output paths stable.
    The SRA recipe accepts a run accession (SRR/ERR/DRR), not a filesystem path.
    Running it explicitly downloads that run, then exports uncompressed FASTQ.
    Host removal retains primary unmapped reads (both mates must be unmapped
    for paired input). Its only step options are ``map.mode`` and
    ``map.sensitivity``; output paths and filtering flags stay fixed.
    """
    if name not in RECIPES:
        raise KeyError(f"Unknown workflow {name!r}; choose from {sorted(RECIPES)}")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    missing = set(RECIPES[name]) - set(inputs)
    if missing:
        raise ValueError(f"{name}: missing input keys: {sorted(missing)}")
    allowed = set(RECIPES[name])
    if name in {"assembly", "read_mapping", "host_removal"}:
        allowed.add("reads_2")
    if set(inputs) - allowed:
        raise ValueError(f"{name}: unknown input keys: {sorted(set(inputs) - allowed)}")
    source = {k: Path(v).expanduser().absolute() for k, v in inputs.items() if k != "accession"}
    root = Path(output_dir).expanduser().absolute()
    if any(p == root or root in p.parents for p in source.values()):
        raise ValueError("recipe inputs must be outside the output directory")
    steps: list[Step] = []
    options = dict(options or {})
    if name == "host_removal" and (
        set(options) - {"map"} or set(options.get("map", {})) - {"mode", "sensitivity"}
    ):
        raise ValueError("host_removal options only support map.mode and map.sensitivity")

    def add(
        label: str,
        tool: str,
        *args: Any,
        files: tuple[Path, ...],
        outputs: tuple[Path, ...],
        parents: tuple[str, ...] = (),
        builder: str = "build_command",
        create_parents: bool = True,
        **kwargs: Any,
    ) -> None:
        kwargs.update(options.pop(label, {}))
        steps.append(
            Step.from_runner(
                label,
                tool,
                *args,
                inputs=files,
                outputs=outputs,
                depends_on=parents,
                builder=builder,
                create_output_parents=create_parents,
                **kwargs,
            )
        )

    if name == "sra":
        from ..external._sra import _run_accession

        accession = _run_accession(inputs["accession"])
        archive = root / "sra" / accession
        fastq = root / "fastq" / accession
        add(
            "fetch",
            "prefetch",
            accession,
            archive.parent,
            files=(),
            outputs=(archive,),
        )
        add(
            "fastq",
            "fasterq_dump",
            archive,
            fastq.parent,
            threads=threads,
            files=(archive,),
            outputs=(fastq,),
            parents=("fetch",),
        )
    elif name == "host_removal":
        prefix = root / "index" / "host"
        index = tuple(
            Path(f"{prefix}.{suffix}.bt2l") for suffix in ("1", "2", "3", "4", "rev.1", "rev.2")
        )
        sam, unmapped, grouped = (
            root / "host.sam",
            root / "unmapped.bam",
            root / "unmapped.name.bam",
        )
        paired = "reads_2" in source
        read_inputs = (source["reads_1"], *((source["reads_2"],) if paired else ()))
        host_index_options: dict[str, Any] = {"--large-index": True, "--threads": threads}
        add(
            "index",
            "bowtie2",
            source["host_reference"],
            prefix,
            builder="build_index_command",
            files=(source["host_reference"],),
            outputs=index,
            **host_index_options,
        )
        add(
            "map",
            "bowtie2",
            prefix,
            source["reads_1"],
            sam,
            builder="build_host_filter_command",
            reads_2=source.get("reads_2"),
            threads=threads,
            files=(*index, *read_inputs),
            outputs=(sam,),
            parents=("index",),
        )
        add(
            "select_unmapped",
            "samtools",
            sam,
            unmapped,
            builder="build_unmapped_command",
            paired=paired,
            threads=threads,
            files=(sam,),
            outputs=(unmapped,),
            parents=("map",),
        )
        add(
            "name_sort",
            "samtools",
            unmapped,
            grouped,
            builder="build_name_sort_command",
            threads=threads,
            files=(unmapped,),
            outputs=(grouped,),
            parents=("select_unmapped",),
        )
        output_1 = root / "fastq" / ("nonhost_R1.fastq" if paired else "nonhost.fastq")
        fastq_options: dict[str, Any] = {}
        outputs: tuple[Path, ...] = (output_1,)
        if paired:
            fastq_options = {
                "output_2": root / "fastq" / "nonhost_R2.fastq",
                "other": root / "fastq" / "other.fastq",
                "singletons": root / "fastq" / "singletons.fastq",
            }
            outputs = (output_1, *fastq_options.values())
        add(
            "fastq",
            "samtools",
            grouped,
            output_1,
            builder="build_fastq_command",
            threads=threads,
            **fastq_options,
            files=(grouped,),
            outputs=outputs,
            parents=("name_sort",),
        )
    elif name == "assembly":
        contigs = root / "assembly" / "final.contigs.fa"
        add(
            "assemble",
            "megahit",
            source["reads_1"],
            contigs.parent,
            reads_2=source.get("reads_2"),
            threads=threads,
            files=tuple(source.values()),
            outputs=(contigs,),
            create_parents=False,
        )
        add(
            "qc",
            "quast",
            contigs,
            root / "quast",
            threads=threads,
            files=(contigs,),
            outputs=(root / "quast" / "report.tsv",),
            parents=("assemble",),
        )
    elif name == "read_mapping":
        prefix, sam, bam = root / "index" / "reference", root / "reads.sam", root / "reads.bam"
        index = tuple(
            Path(f"{prefix}.{suffix}.bt2l") for suffix in ("1", "2", "3", "4", "rev.1", "rev.2")
        )
        index_options: dict[str, Any] = {"--large-index": True, "--threads": threads}
        add(
            "index",
            "bowtie2",
            source["contigs"],
            prefix,
            builder="build_index_command",
            files=(source["contigs"],),
            outputs=index,
            **index_options,
        )
        add(
            "map",
            "bowtie2",
            prefix,
            source["reads_1"],
            sam,
            reads_2=source.get("reads_2"),
            threads=threads,
            files=(
                *index,
                source["reads_1"],
                *((source["reads_2"],) if "reads_2" in source else ()),
            ),
            outputs=(sam,),
            parents=("index",),
        )
        add(
            "sort",
            "samtools",
            sam,
            bam,
            threads=threads,
            files=(sam,),
            outputs=(bam,),
            parents=("map",),
        )
        add(
            "bam_index",
            "samtools",
            bam,
            builder="build_index_command",
            files=(bam,),
            outputs=(Path(f"{bam}.bai"),),
            parents=("sort",),
        )
    elif name == "binning":
        depth, prefix = root / "depth.tsv", root / "bins" / "bin"
        add(
            "depth",
            "metabat2",
            [source["bam"]],
            depth,
            builder="build_depth_command",
            files=(source["bam"],),
            outputs=(depth,),
        )
        add(
            "bin",
            "metabat2",
            source["contigs"],
            prefix,
            depth_file=depth,
            threads=threads,
            files=(source["contigs"], depth),
            outputs=(prefix.parent,),
            parents=("depth",),
        )
        steps[-1] = replace(steps[-1], prepare_dirs=(prefix.parent,))
    elif name == "mag_quality":
        add(
            "quality",
            "checkm2",
            source["genomes"],
            root / "checkm2",
            threads=threads,
            database_path=source["checkm2_db"],
            files=tuple(source.values()),
            outputs=(root / "checkm2" / "quality_report.tsv",),
        )
    elif name == "dereplication":
        add(
            "dereplicate",
            "drep",
            source["genomes_list"],
            root / "drep",
            processors=threads,
            files=tuple(source.values()),
            outputs=(root / "drep" / "dereplicated_genomes",),
        )
    elif name == "taxonomy":
        taxonomy_options: dict[str, Any] = {"--bowtie2db": source["metaphlan_db"]}
        add(
            "profile",
            "metaphlan",
            source["reads_1"],
            root / "profile.tsv",
            nproc=threads,
            files=tuple(source.values()),
            outputs=(root / "profile.tsv",),
            **taxonomy_options,
        )
    elif name == "functional":
        add(
            "profile",
            "humann",
            source["reads_1"],
            root / "humann",
            threads=threads,
            output_basename="sample",
            nucleotide_database=source["nucleotide_db"],
            protein_database=source["protein_db"],
            files=tuple(source.values()),
            outputs=tuple(
                root / "humann" / f"sample_{kind}.tsv"
                for kind in ("genefamilies", "pathabundance", "pathcoverage")
            ),
        )
    elif name == "annotation":
        prefix, proteins = root / "genes", root / "genes.faa"
        add(
            "genes",
            "prodigal",
            source["contigs"],
            prefix,
            meta=True,
            files=(source["contigs"],),
            outputs=(proteins, root / "genes.fna", root / "genes.gff"),
        )
        add(
            "annotate",
            "emapper",
            proteins,
            root / "eggnog",
            prefix="sample",
            cpu=threads,
            data_dir=source["eggnog_db"],
            files=(proteins, source["eggnog_db"]),
            outputs=(root / "eggnog" / "sample.emapper.annotations",),
            parents=("genes",),
        )
    elif name == "cazy":
        add(
            "annotate",
            "dbcan",
            source["proteins"],
            root / "dbcan",
            db_dir=source["dbcan_db"],
            dia_cpu=threads,
            hmm_cpu=threads,
            files=tuple(source.values()),
            outputs=(root / "dbcan" / "overview.txt",),
        )
    elif name == "mag_taxonomy":
        add(
            "classify",
            "gtdbtk",
            source["genomes"],
            root / "gtdbtk",
            cpus=threads,
            files=tuple(source.values()),
            outputs=(root / "gtdbtk",),
        )
        steps[-1] = replace(steps[-1], env=(("GTDBTK_DATA_PATH", str(source["gtdb_db"])),))
    elif name == "strain":
        add(
            "profile",
            "instrain",
            source["bam"],
            source["contigs"],
            root / "instrain",
            processes=threads,
            files=tuple(source.values()),
            outputs=(root / "instrain",),
        )
    elif name == "phylogeny":
        prefix = root / "tree"
        add(
            "tree",
            "iqtree",
            source["alignment"],
            threads=threads,
            prefix=prefix,
            files=tuple(source.values()),
            outputs=(root / "tree.treefile",),
        )
    if options:
        raise ValueError(f"unknown recipe step options: {sorted(options)}")
    return Workflow(steps, work_dir=root)
