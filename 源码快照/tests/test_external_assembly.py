"""Tests for :mod:`thetaverse.external._assembly` — assembly, binning and MAG QC.

None of these tests require megahit, SPAdes, MetaBAT2, MaxBin2, CheckM, bowtie2
or samtools to be installed. Every runner is constructed with an injected
``executable=`` path, so discovery never runs and command construction is
entirely offline; nothing here executes a child process.
"""

from __future__ import annotations

import shutil
import stat
from collections.abc import Callable
from pathlib import Path

import pytest

from thetaverse.core.config import settings
from thetaverse.core.exceptions import ExecutableNotFoundError
from thetaverse.external import RUNNERS, ToolRunner
from thetaverse.external import _assembly as assembly_module
from thetaverse.external._assembly import (
    ASSEMBLY_RUNNERS,
    Bowtie2Runner,
    CheckmRunner,
    MaxbinRunner,
    MegahitRunner,
    MetabatRunner,
    SamtoolsRunner,
    SpadesRunner,
)

# ---------------------------------------------------------------------------
# Fixtures of the hostile kind: every path below contains a space and at least
# one shell metacharacter. If a shell ever saw them the result would be either
# a mangled filename or arbitrary code execution, so they double as the
# regression test for the no-shell design.
# ---------------------------------------------------------------------------

READS_1 = "/data/my reads/R1 & 2.fq.gz"
READS_2 = "/data/my reads/R2 & 2.fq.gz"
CONTIGS = "/data/my asm/contigs; rm -rf $(whoami).fa"
OUT_DIR = "/data/my out/run `id`"
DEPTH = "/data/my out/depth | cat.txt"
ABUND = "/data/my out/abund > x.tsv"
SAM = "/data/my out/aln & sort.sam"
BAM = "/data/my out/aln & sort.bam"
INDEX = "/data/my idx/pre fix"
BIN_DIR = "/data/my bins; ls"
TABLE = "/data/my out/checkm & table.tsv"

#: The annotation adapters that predate the assembly module. The merged
#: registry must keep every one of them.
ANNOTATION_NAMES = frozenset(
    {
        "bakta",
        "rgi",
        "dbcan",
        "emapper",
        "gtdbtk",
        "plasmidfinder",
        "diamond",
        "blastp",
        "makeblastdb",
        "hmmsearch",
    }
)


def fake_exe(name: str) -> str:
    """Return a path that is injected as the executable but never executed."""
    return f"/opt/thetaverse-test-bin/{name}"


def make_runner(name: str, **kwargs: object) -> ToolRunner:
    """Instantiate an assembly runner with a fake, non-existent executable."""
    return ASSEMBLY_RUNNERS[name](executable=fake_exe(name), **kwargs)


def make_stub_executable(path: Path) -> Path:
    """Create a real, harmless executable so version() has something to call."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


#: One representative build_command call per registered assembly adapter, using
#: only metacharacter-laden paths.
BUILDERS: dict[str, Callable[[ToolRunner], list[str]]] = {
    "megahit": lambda r: r.build_command(
        READS_1, OUT_DIR, reads_2=READS_2, threads=4, memory=0.9, preset="meta-large"
    ),
    "spades": lambda r: r.build_command(READS_1, OUT_DIR, reads_2=READS_2, threads=4, memory_gb=64),
    "bowtie2": lambda r: r.build_command(INDEX, READS_1, SAM, reads_2=READS_2, threads=4),
    "samtools": lambda r: r.build_sort_command(SAM, BAM, threads=4),
    "metabat2": lambda r: r.build_command(CONTIGS, OUT_DIR, depth_file=DEPTH, threads=4),
    "maxbin": lambda r: r.build_command(
        CONTIGS, OUT_DIR, abundance_file=ABUND, reads=READS_1, threads=4
    ),
    "checkm": lambda r: r.build_command(BIN_DIR, OUT_DIR, table_file=TABLE, threads=4),
}

#: The caller-supplied paths that must reappear verbatim in each argv above.
SUPPLIED: dict[str, tuple[str, ...]] = {
    "megahit": (READS_1, READS_2, OUT_DIR),
    "spades": (READS_1, READS_2, OUT_DIR),
    "bowtie2": (INDEX, READS_1, READS_2, SAM),
    "samtools": (SAM, BAM),
    "metabat2": (CONTIGS, OUT_DIR, DEPTH),
    "maxbin": (CONTIGS, OUT_DIR, ABUND, READS_1),
    "checkm": (BIN_DIR, OUT_DIR, TABLE),
}


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------


def test_builder_table_covers_every_assembly_runner() -> None:
    """The per-adapter test tables stay in sync with ASSEMBLY_RUNNERS."""
    assert set(BUILDERS) == set(ASSEMBLY_RUNNERS)
    assert set(SUPPLIED) == set(ASSEMBLY_RUNNERS)


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_assembly_runner_is_a_declared_tool_runner(name: str) -> None:
    """Every assembly adapter subclasses ToolRunner and names its executable."""
    cls = ASSEMBLY_RUNNERS[name]
    assert issubclass(cls, ToolRunner)
    assert isinstance(cls.exe_name, str) and cls.exe_name, f"{name} has no exe_name"
    assert isinstance(cls.exe_env_var, str) and cls.exe_env_var
    assert isinstance(cls.version_args, tuple) and cls.version_args


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_assembly_runner_is_in_the_merged_registry(name: str) -> None:
    """Each assembly adapter is reachable through thetaverse.external.RUNNERS."""
    assert name in RUNNERS
    assert RUNNERS[name] is ASSEMBLY_RUNNERS[name]


@pytest.mark.parametrize("name", sorted(ANNOTATION_NAMES))
def test_merged_registry_keeps_every_annotation_runner(name: str) -> None:
    """Merging the assembly adapters in dropped none of the annotation ones."""
    assert name in RUNNERS


def test_merged_registry_is_union_of_all_adapter_families() -> None:
    """RUNNERS is the union of every adapter family, with no name collisions."""
    from thetaverse.external import (
        ARG_RUNNERS,
        CALLER_RUNNERS,
        EXPRESSION_RUNNERS,
        FUNCTIONAL_RUNNERS,
        MAG_RUNNERS,
        PREPROCESS_RUNNERS,
        SRA_RUNNERS,
        STRAIN_RUNNERS,
    )

    families = [
        ANNOTATION_NAMES,
        set(ASSEMBLY_RUNNERS),
        set(CALLER_RUNNERS),
        set(ARG_RUNNERS),
        set(FUNCTIONAL_RUNNERS),
        set(STRAIN_RUNNERS),
        set(MAG_RUNNERS),
        set(EXPRESSION_RUNNERS),
        set(PREPROCESS_RUNNERS),
        set(SRA_RUNNERS),
    ]
    union: set[str] = set()
    for family in families:
        assert not union & family, f"adapter name collision: {sorted(union & family)}"
        union |= family

    assert set(RUNNERS) == union
    assert len(RUNNERS) == sum(len(f) for f in families)


# ---------------------------------------------------------------------------
# The no-shell invariant
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_every_argv_element_is_a_plain_string(name: str) -> None:
    """build_command returns list[str]: no Path, no int, nothing left to coerce."""
    argv = BUILDERS[name](make_runner(name, dry_run=True))

    assert isinstance(argv, list) and argv
    offenders = [part for part in argv if not isinstance(part, str)]
    assert not offenders, f"{name} emitted non-str argv elements: {offenders}"
    assert argv[0] == fake_exe(name)


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_paths_with_spaces_and_metacharacters_survive_as_single_elements(
    name: str,
) -> None:
    """A hostile path stays one unquoted, unsplit argv element — the no-shell rule."""
    argv = BUILDERS[name](make_runner(name, dry_run=True))

    # Windows renders caller paths with native separators inside argv; the
    # no-shell intent is about single unsplit unquoted elements, not the
    # separator character.
    # Adapters may pass caller paths through verbatim or native-render them;
    # the invariant is the path surviving as one unsplit, unquoted element.
    for supplied in SUPPLIED[name]:
        candidates = {supplied, str(Path(supplied))}
        assert candidates & set(argv), f"{name} mangled or split {supplied!r}"
        assert sum(argv.count(c) for c in candidates) >= 1
    # No element was shell-escaped: nothing acquired quoting characters.
    assert not any(part.startswith(("'", '"')) for part in argv)


def test_assembly_source_never_mentions_shell_true() -> None:
    """The literal 'shell=True' appears nowhere in the assembly module source."""
    source = Path(assembly_module.__file__).read_text(encoding="utf-8")
    assert "shell=True" not in source
    assert "os.system(" not in source


# ---------------------------------------------------------------------------
# MegahitRunner.build_command
# ---------------------------------------------------------------------------


def test_megahit_paired_mode_emits_both_read_flags() -> None:
    """Supplying reads_2 puts the pair on -1/-2 and never on --read."""
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(
        READS_1, OUT_DIR, reads_2=READS_2
    )
    assert argv[argv.index("-1") + 1] in {READS_1, str(Path(READS_1))}
    assert argv[argv.index("-2") + 1] in {READS_2, str(Path(READS_2))}
    assert "--read" not in argv


def test_megahit_single_end_mode_uses_read_and_no_pair_flags() -> None:
    """Omitting reads_2 switches to --read and drops -1/-2 entirely."""
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(READS_1, OUT_DIR)
    assert argv[argv.index("--read") + 1] in {READS_1, str(Path(READS_1))}
    assert "-1" not in argv
    assert "-2" not in argv


def test_megahit_carries_threads_length_memory_and_preset() -> None:
    """Each tuning option lands next to its own flag, stringified."""
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(
        READS_1, OUT_DIR, threads=12, min_contig_len=500, memory=0.75, preset="meta-large"
    )
    assert argv[argv.index("--out-dir") + 1] in {OUT_DIR, str(Path(OUT_DIR))}
    assert argv[argv.index("--num-cpu-threads") + 1] == "12"
    assert argv[argv.index("--min-contig-len") + 1] == "500"
    assert argv[argv.index("--memory") + 1] == "0.75"
    assert argv[argv.index("--presets") + 1] == "meta-large"


@pytest.mark.parametrize(("option", "flag"), [("memory", "--memory"), ("preset", "--presets")])
def test_megahit_omits_options_left_as_none(option: str, flag: str) -> None:
    """An option left at None contributes neither its flag nor a value."""
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(
        READS_1, OUT_DIR, **{option: None}
    )
    assert flag not in argv


def test_megahit_threads_default_to_settings_n_jobs(monkeypatch: pytest.MonkeyPatch) -> None:
    """Without threads= the global settings.n_jobs supplies the worker count."""
    monkeypatch.setattr(settings, "n_jobs", 9)
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(READS_1, OUT_DIR)
    assert argv[argv.index("--num-cpu-threads") + 1] == "9"


def test_megahit_min_contig_len_defaults_to_1000() -> None:
    """The documented 1000 bp default is actually emitted."""
    argv = MegahitRunner(executable=fake_exe("megahit")).build_command(READS_1, OUT_DIR)
    assert argv[argv.index("--min-contig-len") + 1] == "1000"


# ---------------------------------------------------------------------------
# SpadesRunner.build_command
# ---------------------------------------------------------------------------


def test_spades_paired_mode_emits_both_read_flags() -> None:
    """Supplying reads_2 puts the pair on -1/-2 and never on -s."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(
        READS_1, OUT_DIR, reads_2=READS_2
    )
    assert argv[argv.index("-1") + 1] in {READS_1, str(Path(READS_1))}
    assert argv[argv.index("-2") + 1] in {READS_2, str(Path(READS_2))}
    assert "-s" not in argv


def test_spades_single_end_mode_uses_dash_s() -> None:
    """Omitting reads_2 routes the reads to -s and drops -1/-2."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(READS_1, OUT_DIR)
    assert argv[argv.index("-s") + 1] in {READS_1, str(Path(READS_1))}
    assert "-1" not in argv and "-2" not in argv


def test_spades_meta_defaults_to_a_bare_switch() -> None:
    """meta defaults to True and emits --meta with no accompanying value."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(READS_1, OUT_DIR)
    assert "--meta" in argv
    assert argv[argv.index("--meta") + 1] != "True"


def test_spades_meta_false_is_dropped_entirely() -> None:
    """meta=False removes the flag rather than emitting '--meta False'."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(READS_1, OUT_DIR, meta=False)
    assert "--meta" not in argv
    assert "False" not in argv


@pytest.mark.parametrize(("only_assembler", "present"), [(True, True), (False, False)])
def test_spades_only_assembler_is_a_boolean_switch(only_assembler: bool, present: bool) -> None:
    """--only-assembler appears exactly when the flag is requested."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(
        READS_1, OUT_DIR, only_assembler=only_assembler
    )
    assert ("--only-assembler" in argv) is present


def test_spades_output_memory_and_threads() -> None:
    """-o, --threads and --memory carry the caller's values verbatim."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(
        READS_1, OUT_DIR, threads=8, memory_gb=250
    )
    assert argv[argv.index("-o") + 1] in {OUT_DIR, str(Path(OUT_DIR))}
    assert argv[argv.index("--threads") + 1] == "8"
    assert argv[argv.index("--memory") + 1] == "250"


def test_spades_omits_memory_when_unset() -> None:
    """memory_gb=None leaves SPAdes to pick its own limit."""
    argv = SpadesRunner(executable=fake_exe("spades")).build_command(READS_1, OUT_DIR)
    assert "--memory" not in argv


# ---------------------------------------------------------------------------
# MetabatRunner.build_command
# ---------------------------------------------------------------------------


def test_metabat_includes_abd_file_when_depth_is_supplied() -> None:
    """A coverage table is passed through --abdFile as a single element."""
    argv = MetabatRunner(executable=fake_exe("metabat2")).build_command(
        CONTIGS, OUT_DIR, depth_file=DEPTH
    )
    assert argv[argv.index("--abdFile") + 1] in {DEPTH, str(Path(DEPTH))}


def test_metabat_omits_abd_file_when_depth_is_none() -> None:
    """Composition-only binning emits no --abdFile flag at all."""
    argv = MetabatRunner(executable=fake_exe("metabat2")).build_command(CONTIGS, OUT_DIR)
    assert "--abdFile" not in argv
    assert "None" not in argv


def test_metabat_defaults_seed_and_min_contig() -> None:
    """Binning is reproducible by default: seed 0 and the documented 2500 bp floor."""
    argv = MetabatRunner(executable=fake_exe("metabat2")).build_command(CONTIGS, OUT_DIR)
    assert argv[argv.index("--seed") + 1] == "0"
    assert argv[argv.index("--minContig") + 1] == "2500"
    assert argv[argv.index("--inFile") + 1] in {CONTIGS, str(Path(CONTIGS))}
    assert argv[argv.index("--outFile") + 1] in {OUT_DIR, str(Path(OUT_DIR))}


def test_metabat_seed_zero_is_kept_not_treated_as_false() -> None:
    """Seed 0 is a value, not a disabled flag — it must survive the None/False filter."""
    argv = MetabatRunner(executable=fake_exe("metabat2")).build_command(CONTIGS, OUT_DIR, seed=0)
    assert argv[argv.index("--seed") + 1] == "0"


def test_metabat_seed_none_is_dropped() -> None:
    """seed=None hands the choice back to MetaBAT2 rather than emitting an empty flag."""
    argv = MetabatRunner(executable=fake_exe("metabat2")).build_command(CONTIGS, OUT_DIR, seed=None)
    assert "--seed" not in argv


# ---------------------------------------------------------------------------
# MaxbinRunner.build_command
# ---------------------------------------------------------------------------


def test_maxbin_emits_abund_and_reads_when_given() -> None:
    """Both coverage sources are forwarded on their MaxBin2-specific flags."""
    argv = MaxbinRunner(executable=fake_exe("maxbin")).build_command(
        CONTIGS, OUT_DIR, abundance_file=ABUND, reads=READS_1
    )
    assert argv[argv.index("-abund") + 1] in {ABUND, str(Path(ABUND))}
    assert argv[argv.index("-reads") + 1] in {READS_1, str(Path(READS_1))}
    assert argv[argv.index("-contig") + 1] in {CONTIGS, str(Path(CONTIGS))}
    assert argv[argv.index("-out") + 1] in {OUT_DIR, str(Path(OUT_DIR))}


@pytest.mark.parametrize("flag", ["-abund", "-reads"])
def test_maxbin_omits_unsupplied_coverage_flags(flag: str) -> None:
    """An unsupplied abundance file or read set leaves its flag out entirely."""
    argv = MaxbinRunner(executable=fake_exe("maxbin")).build_command(CONTIGS, OUT_DIR)
    assert flag not in argv


def test_maxbin_min_contig_length_and_threads() -> None:
    """The length floor and thread count use MaxBin2's single-dash spellings."""
    argv = MaxbinRunner(executable=fake_exe("maxbin")).build_command(
        CONTIGS, OUT_DIR, min_contig_length=750, threads=6
    )
    assert argv[argv.index("-min_contig_length") + 1] == "750"
    assert argv[argv.index("-thread") + 1] == "6"


# ---------------------------------------------------------------------------
# CheckmRunner.build_command
# ---------------------------------------------------------------------------


def test_checkm_lineage_wf_is_the_first_argument() -> None:
    """The subcommand immediately follows the executable, before any flag."""
    argv = CheckmRunner(executable=fake_exe("checkm")).build_command(BIN_DIR, OUT_DIR)
    assert argv[0] == fake_exe("checkm")
    assert argv[1] == "lineage_wf"


def test_checkm_table_file_emits_both_tab_table_and_file() -> None:
    """Requesting a table turns on --tab_table as well as pointing --file at it."""
    argv = CheckmRunner(executable=fake_exe("checkm")).build_command(
        BIN_DIR, OUT_DIR, table_file=TABLE
    )
    assert "--tab_table" in argv
    assert argv[argv.index("--file") + 1] in {TABLE, str(Path(TABLE))}


def test_checkm_without_table_file_emits_neither_flag() -> None:
    """No table requested means neither --tab_table nor --file is present."""
    argv = CheckmRunner(executable=fake_exe("checkm")).build_command(BIN_DIR, OUT_DIR)
    assert "--tab_table" not in argv
    assert "--file" not in argv


def test_checkm_bin_dir_and_output_dir_are_the_trailing_positionals() -> None:
    """The two directories are the final arguments, bins first then output."""
    argv = CheckmRunner(executable=fake_exe("checkm")).build_command(
        BIN_DIR, OUT_DIR, table_file=TABLE
    )
    assert argv[-2:] == [BIN_DIR, OUT_DIR]


def test_checkm_extension_and_reduced_tree() -> None:
    """--extension defaults to fa and --reduced_tree is a switch that defaults off."""
    default = CheckmRunner(executable=fake_exe("checkm")).build_command(BIN_DIR, OUT_DIR)
    assert default[default.index("--extension") + 1] == "fa"
    assert "--reduced_tree" not in default

    reduced = CheckmRunner(executable=fake_exe("checkm")).build_command(
        BIN_DIR, OUT_DIR, extension="fna", reduced_tree=True
    )
    assert reduced[reduced.index("--extension") + 1] == "fna"
    assert "--reduced_tree" in reduced


# ---------------------------------------------------------------------------
# Bowtie2Runner and SamtoolsRunner
# ---------------------------------------------------------------------------


def test_bowtie2_paired_alignment_command() -> None:
    """Paired alignment names the index, both mates and the SAM destination."""
    argv = Bowtie2Runner(executable=fake_exe("bowtie2")).build_command(
        INDEX, READS_1, SAM, reads_2=READS_2, threads=3
    )
    assert argv[0] == fake_exe("bowtie2")
    assert argv[argv.index("-x") + 1] in {INDEX, str(Path(INDEX))}
    assert argv[argv.index("-S") + 1] in {SAM, str(Path(SAM))}
    assert argv[argv.index("-1") + 1] in {READS_1, str(Path(READS_1))}
    assert argv[argv.index("-2") + 1] in {READS_2, str(Path(READS_2))}
    assert argv[argv.index("--threads") + 1] == "3"
    assert "-U" not in argv


def test_bowtie2_single_end_alignment_uses_dash_u() -> None:
    """Unpaired alignment routes the reads to -U and drops the mate flags."""
    argv = Bowtie2Runner(executable=fake_exe("bowtie2")).build_command(INDEX, READS_1, SAM)
    assert argv[argv.index("-U") + 1] in {READS_1, str(Path(READS_1))}
    assert "-1" not in argv and "-2" not in argv


def test_samtools_sort_command_shape() -> None:
    """samtools sort puts the subcommand first and the input last."""
    argv = SamtoolsRunner(executable=fake_exe("samtools")).build_sort_command(SAM, BAM, threads=5)
    assert argv[0] == fake_exe("samtools")
    assert argv[1] == "sort"
    assert argv[argv.index("-o") + 1] in {BAM, str(Path(BAM))}
    assert argv[argv.index("-@") + 1] == "5"
    assert argv[-1] in {SAM, str(Path(SAM))}


def test_samtools_index_command_shape() -> None:
    """samtools index is exactly the executable, the subcommand and the BAM."""
    argv = SamtoolsRunner(executable=fake_exe("samtools")).build_index_command(BAM)
    assert argv == [fake_exe("samtools"), "index", BAM]


# ---------------------------------------------------------------------------
# dry_run on the high-level methods
# ---------------------------------------------------------------------------


def test_megahit_assemble_dry_run_touches_nothing(tmp_path: Path) -> None:
    """assemble(dry_run=True) reports the command without creating any output."""
    out_dir = tmp_path / "asm"
    runner = MegahitRunner(executable=fake_exe("megahit"), dry_run=True, resume=False)

    result = runner.assemble(tmp_path / "r1.fq.gz", out_dir, reads_2=tmp_path / "r2.fq.gz")

    assert result.dry_run is True
    assert result.returncode == 0 and result.ok is True
    assert result.skipped is False
    assert not out_dir.exists()
    assert list(tmp_path.iterdir()) == []
    assert result.outputs == [out_dir / "final.contigs.fa"]

    assert len(runner.provenance) == 1
    assert runner.provenance[0].operation == "external.megahit"
    assert runner.provenance[0].notes == "dry-run"


def test_spades_assemble_dry_run_touches_nothing(tmp_path: Path) -> None:
    """SPAdes' dry run declares contigs.fasta without creating the run directory."""
    out_dir = tmp_path / "spades"
    runner = SpadesRunner(executable=fake_exe("spades"), dry_run=True, resume=False)

    result = runner.assemble(tmp_path / "r1.fq.gz", out_dir)

    assert result.dry_run is True and result.returncode == 0
    assert result.outputs == [out_dir / "contigs.fasta"]
    assert list(tmp_path.iterdir()) == []
    assert len(runner.provenance) == 1
    assert runner.provenance[0].operation == "external.spades.py"


def test_metabat_bin_contigs_dry_run_touches_nothing(tmp_path: Path) -> None:
    """MetaBAT2's dry run declares the first bin but writes nothing."""
    prefix = tmp_path / "bins" / "bin"
    runner = MetabatRunner(executable=fake_exe("metabat2"), dry_run=True, resume=False)

    result = runner.bin_contigs(tmp_path / "contigs.fa", prefix)

    assert result.dry_run is True and result.returncode == 0
    assert result.outputs == [tmp_path / "bins" / "bin.1.fa"]
    assert not (tmp_path / "bins").exists()
    assert list(tmp_path.iterdir()) == []
    assert len(runner.provenance) == 1
    assert runner.provenance[0].operation == "external.metabat2"


def test_maxbin_bin_contigs_dry_run_touches_nothing(tmp_path: Path) -> None:
    """MaxBin2's dry run declares the summary file but writes nothing."""
    prefix = tmp_path / "mb" / "bin"
    runner = MaxbinRunner(executable=fake_exe("maxbin"), dry_run=True, resume=False)

    result = runner.bin_contigs(tmp_path / "contigs.fa", prefix)

    assert result.dry_run is True and result.returncode == 0
    assert result.outputs == [tmp_path / "mb" / "bin.summary"]
    assert list(tmp_path.iterdir()) == []
    assert len(runner.provenance) == 1
    assert runner.provenance[0].operation == "external.run_MaxBin.pl"


def test_checkm_assess_dry_run_touches_nothing(tmp_path: Path) -> None:
    """CheckM's dry run defaults the table to <output_dir>/checkm.tsv and creates nothing."""
    out_dir = tmp_path / "qc"
    runner = CheckmRunner(executable=fake_exe("checkm"), dry_run=True, resume=False)

    result = runner.assess(tmp_path / "bins", out_dir)

    assert result.dry_run is True and result.returncode == 0
    assert result.outputs == [out_dir / "checkm.tsv"]
    assert not out_dir.exists()
    assert list(tmp_path.iterdir()) == []
    assert len(runner.provenance) == 1
    assert runner.provenance[0].operation == "external.checkm"


def test_checkm_assess_honours_an_explicit_table_file(tmp_path: Path) -> None:
    """An explicit table_file becomes the declared output and the --file value."""
    table = tmp_path / "reports" / "checkm & qc.tsv"
    runner = CheckmRunner(executable=fake_exe("checkm"), dry_run=True, resume=False)

    result = runner.assess(tmp_path / "bins", tmp_path / "qc", table_file=table)

    assert result.outputs == [table]
    assert result.argv[result.argv.index("--file") + 1] == str(table)
    assert list(tmp_path.iterdir()) == []


# ---------------------------------------------------------------------------
# resume
# ---------------------------------------------------------------------------


def test_resume_skips_when_the_declared_output_already_exists(tmp_path: Path) -> None:
    """An existing final.contigs.fa makes assemble() a no-op with skipped=True."""
    out_dir = tmp_path / "asm"
    out_dir.mkdir()
    (out_dir / "final.contigs.fa").write_text(">c1\nACGT\n", encoding="utf-8")
    stub = make_stub_executable(tmp_path / "bin" / "megahit")
    runner = MegahitRunner(executable=stub, dry_run=False, resume=True)

    result = runner.assemble(tmp_path / "r1.fq.gz", out_dir)

    assert result.skipped is True
    assert result.dry_run is False
    assert result.returncode == 0 and result.ok is True
    assert result.duration_s == 0.0
    assert (out_dir / "final.contigs.fa").read_text(encoding="utf-8") == ">c1\nACGT\n"
    assert runner.provenance[0].notes == "skipped (resume)"


def test_resume_does_not_skip_when_the_output_is_missing(tmp_path: Path) -> None:
    """With the output absent, resume falls through (here into dry_run, so nothing runs)."""
    out_dir = tmp_path / "asm"
    runner = MegahitRunner(executable=fake_exe("megahit"), dry_run=True, resume=True)

    result = runner.assemble(tmp_path / "r1.fq.gz", out_dir)

    assert result.skipped is False
    assert result.dry_run is True
    assert not out_dir.exists()


def test_resume_skips_binning_when_the_first_bin_exists(tmp_path: Path) -> None:
    """MetaBAT2 resume keys off <prefix>.1.fa, matching what bin_contigs declares."""
    prefix = tmp_path / "bin"
    Path(f"{prefix}.1.fa").write_text(">b\nACGT\n", encoding="utf-8")
    stub = make_stub_executable(tmp_path / "bin_dir" / "metabat2")
    runner = MetabatRunner(executable=stub, dry_run=False, resume=True)

    result = runner.bin_contigs(tmp_path / "contigs.fa", prefix)

    assert result.skipped is True
    assert runner.provenance[0].notes == "skipped (resume)"


def test_resume_skips_checkm_when_the_table_exists(tmp_path: Path) -> None:
    """CheckM resume keys off the declared table file."""
    out_dir = tmp_path / "qc"
    out_dir.mkdir()
    (out_dir / "checkm.tsv").write_text(
        "Bin Id\tCompleteness\tContamination\nMAG1\t95.0\t2.0\n", encoding="utf-8"
    )
    stub = make_stub_executable(tmp_path / "bin" / "checkm")
    runner = CheckmRunner(executable=stub, dry_run=False, resume=True)

    result = runner.assess(tmp_path / "bins", out_dir)

    assert result.skipped is True
    assert result.outputs == [out_dir / "checkm.tsv"]


# ---------------------------------------------------------------------------
# Executable discovery failures
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_require_executable_raises_when_the_tool_is_absent(
    name: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """With an empty PATH and no override, require_executable() raises."""
    cls = ASSEMBLY_RUNNERS[name]
    monkeypatch.setenv("PATH", str(tmp_path))
    assert cls.exe_env_var is not None
    monkeypatch.delenv(cls.exe_env_var, raising=False)

    with pytest.raises(ExecutableNotFoundError, match=cls.exe_env_var):
        cls().require_executable()


@pytest.mark.parametrize("name", sorted(ASSEMBLY_RUNNERS))
def test_is_available_is_false_for_an_absent_tool(
    name: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """is_available() reports False rather than raising when nothing is installed."""
    cls = ASSEMBLY_RUNNERS[name]
    monkeypatch.setenv("PATH", str(tmp_path))
    assert cls.exe_env_var is not None
    monkeypatch.delenv(cls.exe_env_var, raising=False)

    assert cls().is_available() is False


class _NonsenseRunner(ToolRunner):
    """An assembly-shaped runner whose executable cannot possibly exist."""

    exe_name = "thetaverse-no-such-assembler-zzz"
    exe_env_var = "THETAVERSE_NO_SUCH_ASSEMBLER_EXE"
    version_args = ()


def test_is_available_is_false_for_a_nonsense_exe_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A nonsense exe_name resolves to unavailable, never to an exception."""
    monkeypatch.delenv("THETAVERSE_NO_SUCH_ASSEMBLER_EXE", raising=False)
    assert _NonsenseRunner().is_available() is False


def test_require_executable_names_the_nonsense_tool(monkeypatch: pytest.MonkeyPatch) -> None:
    """The error identifies the tool that could not be located."""
    monkeypatch.delenv("THETAVERSE_NO_SUCH_ASSEMBLER_EXE", raising=False)
    with pytest.raises(ExecutableNotFoundError, match="thetaverse-no-such-assembler-zzz"):
        _NonsenseRunner().require_executable()


# ---------------------------------------------------------------------------
# Helpers that look up a *second* executable
# ---------------------------------------------------------------------------


def test_bowtie2_build_index_raises_when_bowtie2_build_is_absent(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """build_index_command names bowtie2-build, not bowtie2, when the builder is missing."""
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("BOWTIE2_BUILD_EXE", raising=False)
    runner = Bowtie2Runner(executable=fake_exe("bowtie2"))

    with pytest.raises(ExecutableNotFoundError, match="bowtie2-build"):
        runner.build_index_command(CONTIGS, INDEX)


def test_bowtie2_build_index_uses_the_env_var_override(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """BOWTIE2_BUILD_EXE points build_index_command at the builder it should run."""
    echo = shutil.which("echo")
    assert echo is not None, "echo must exist for this test"
    monkeypatch.setenv("BOWTIE2_BUILD_EXE", echo)
    runner = Bowtie2Runner(executable=fake_exe("bowtie2"))

    argv = runner.build_index_command(CONTIGS, INDEX)

    assert argv[0] == str(Path(echo).resolve())
    assert argv[-2:] == [CONTIGS, INDEX]
    assert all(isinstance(part, str) for part in argv)


def test_metabat_depth_command_raises_when_the_summariser_is_absent(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """build_depth_command names jgi_summarize_bam_contig_depths when it is missing."""
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("JGI_SUMMARIZE_EXE", raising=False)
    runner = MetabatRunner(executable=fake_exe("metabat2"))

    with pytest.raises(ExecutableNotFoundError, match="jgi_summarize_bam_contig_depths"):
        runner.build_depth_command([BAM], DEPTH)


def test_metabat_depth_command_uses_the_env_var_override(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """JGI_SUMMARIZE_EXE selects the summariser, and every BAM stays a single element."""
    echo = shutil.which("echo")
    assert echo is not None, "echo must exist for this test"
    monkeypatch.setenv("JGI_SUMMARIZE_EXE", echo)
    runner = MetabatRunner(executable=fake_exe("metabat2"))

    other_bam = "/data/my out/second & aln.bam"
    argv = runner.build_depth_command([BAM, other_bam], DEPTH)

    assert argv[0] == str(Path(echo).resolve())
    assert argv[argv.index("--outputDepth") + 1] in {DEPTH, str(Path(DEPTH))}
    assert argv[-2:] == [BAM, other_bam]
    assert all(isinstance(part, str) for part in argv)
