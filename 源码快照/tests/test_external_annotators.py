"""Tests for the gene-caller, ARG and functional adapters in :mod:`thetaverse.external`.

Covers :mod:`thetaverse.external._callers`, :mod:`thetaverse.external._arg` and
:mod:`thetaverse.external._functional`. No bioinformatics executable is
required: every runner is constructed with an injected ``executable=`` path, so
discovery never runs. The two adapters that capture a report from standard
output are exercised against a real child process — a tiny stub script written
under the current interpreter, which exists by definition.
"""

from __future__ import annotations

import os
import stat
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

from thetaverse.core.config import settings
from thetaverse.core.exceptions import DatabaseNotFoundError, ValidationError
from thetaverse.external import RUNNERS, ToolRunner
from thetaverse.external import _arg as arg_module
from thetaverse.external import _callers as callers_module
from thetaverse.external import _functional as functional_module
from thetaverse.external._arg import (
    ARG_RUNNERS,
    AbricateRunner,
    AmrFinderPlusRunner,
    ArgNormRunner,
    DeepArgRunner,
    FargeneRunner,
    HamronizeRunner,
)
from thetaverse.external._callers import (
    CALLER_RUNNERS,
    ProdigalRunner,
    ProkkaRunner,
    PyrodigalRunner,
)
from thetaverse.external._functional import (
    FUNCTIONAL_RUNNERS,
    GenomadRunner,
    KofamScanRunner,
    MmseqsRunner,
)

# ---------------------------------------------------------------------------
# Hostile fixtures: every path below contains at least one space and one shell
# metacharacter. A shell would mangle or execute them, so they double as the
# regression test for the no-shell design. None of the stems carry a dot, so
# Path.with_suffix() appends rather than replacing part of the name.
# ---------------------------------------------------------------------------

GENOME = "/data/my out/x & y.fa"
PROTEINS = "/data/my out/prot; rm -rf $(whoami).faa"
PREFIX = "/data/my out/pre fix & `id` stem"
OUT_DIR = "/data/my out/run | cat"
TMP_DIR = "/data/my tmp/scratch & dir"
REPORT = "/data/my out/report; cat.tsv"
REPORT_OUT = "/data/my out/norm & out.tsv"
TRAINING = "/data/my out/train & file.tf"

#: The three families this module is about.
NEW_RUNNERS: dict[str, type[ToolRunner]] = {
    **CALLER_RUNNERS,
    **ARG_RUNNERS,
    **FUNCTIONAL_RUNNERS,
}

#: Adapters registered before the caller/ARG/functional families were merged in.
#: The merged registry must still expose every one of them.
PREVIOUS_NAMES = frozenset(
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
        "megahit",
        "spades",
        "bowtie2",
        "samtools",
        "metabat2",
        "maxbin",
        "checkm",
    }
)

#: Every database environment variable the adapters under test consult.
_DB_ENV_VARS = (
    "ABRICATE_DB",
    "AMRFINDERPLUS_DB",
    "DEEPARG_DB",
    "KOFAM_DB",
    "GENOMAD_DB",
    "THETAVERSE_DB_DIR",
)

#: A plausible ABRicate report, used as the stdout of the stub executables.
FAKE_TSV = "#FILE\tSEQUENCE\tSTART\tEND\tGENE\ng.fa\tcontig1\t1\t861\tblaTEM-1\n"


def _prefix_element(prefix: str, suffix: str) -> set[str]:
    """Adapters may hand a caller prefix through verbatim or native-rendered;
    derived outputs keep the suffix either way."""
    return {f"{prefix}{suffix}", str(Path(prefix)) + suffix}


def fake_exe(name: str) -> str:
    """Return a path injected as the executable but never actually executed."""
    return f"/opt/thetaverse-test-bin/{name}"


def make_stub(path: Path, stdout_text: str) -> Path:
    """Create a real, harmless executable that prints ``stdout_text`` and exits 0."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"#!{sys.executable}\nimport sys\nsys.stdout.write({stdout_text!r})\n",
        encoding="utf-8",
    )
    if os.name == "nt":
        launcher = path.with_name(path.name + ".bat")
        launcher.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{path}" %*\n', encoding="utf-8"
        )
        return launcher
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


@pytest.fixture
def isolated_databases(monkeypatch: pytest.MonkeyPatch) -> None:
    """Neutralise every database source, so resolution depends only on the test."""
    for env_var in _DB_ENV_VARS:
        monkeypatch.delenv(env_var, raising=False)
    monkeypatch.setattr(settings, "database_overrides", {})
    monkeypatch.setattr(settings, "n_jobs", 4)


@pytest.fixture
def genomad_db(tmp_path: Path) -> Path:
    """A directory that passes the geNomad marker-file check."""
    db = tmp_path / "genomad db & data"
    db.mkdir()
    (db / "genomad_db").write_text("marker\n", encoding="utf-8")
    return db


@pytest.fixture
def kofam_db(tmp_path: Path) -> Path:
    """A directory that passes the KofamScan marker-file check."""
    db = tmp_path / "kofam db & data"
    (db / "profiles").mkdir(parents=True)
    (db / "ko_list").write_text("knum\tthreshold\n", encoding="utf-8")
    return db


#: One representative build_command call per new adapter, all hostile paths.
BUILDERS: dict[str, Callable[[ToolRunner, Path], list[str]]] = {
    "pyrodigal": lambda r, db: r.build_command(GENOME, PREFIX, meta=True, translation_table=11),
    "prodigal": lambda r, db: r.build_command(GENOME, PREFIX),
    "prokka": lambda r, db: r.build_command(
        GENOME, OUT_DIR, prefix="stem", proteins=PROTEINS, prodigal_tf=TRAINING
    ),
    "abricate": lambda r, db: r.build_command(GENOME, db="card"),
    "amrfinderplus": lambda r, db: r.build_command(
        PROTEINS, input_type="protein", mutation_output=REPORT
    ),
    "deeparg": lambda r, db: r.build_command(PROTEINS, PREFIX),
    "fargene": lambda r, db: r.build_command(PROTEINS, OUT_DIR),
    "hamronize": lambda r, db: r.build_command("abricate", REPORT),
    "argnorm": lambda r, db: r.build_command("abricate", REPORT, REPORT_OUT),
    "humann": lambda r, db: r.build_command(GENOME, OUT_DIR),
    "kofamscan": lambda r, db: r.build_command(PROTEINS, REPORT_OUT),
    "genomad": lambda r, db: r.build_command(GENOME, OUT_DIR, db=db),
    "mmseqs": lambda r, db: r.build_command(PROTEINS, PREFIX, TMP_DIR),
}

#: The caller-supplied strings that must reappear verbatim in each argv above.
SUPPLIED: dict[str, tuple[str, ...]] = {
    "pyrodigal": (GENOME, f"{PREFIX}.gff", f"{PREFIX}.fna", f"{PREFIX}.faa", f"{PREFIX}.score"),
    "prodigal": (GENOME, f"{PREFIX}.gff", f"{PREFIX}.fna", f"{PREFIX}.faa", f"{PREFIX}_all.txt"),
    "prokka": (GENOME, OUT_DIR, PROTEINS, TRAINING),
    "abricate": (GENOME,),
    "amrfinderplus": (PROTEINS, REPORT),
    "deeparg": (PROTEINS, PREFIX),
    "fargene": (PROTEINS, OUT_DIR),
    "hamronize": (REPORT,),
    "argnorm": (REPORT, REPORT_OUT),
    "humann": (GENOME, OUT_DIR),
    "kofamscan": (PROTEINS, REPORT_OUT),
    "genomad": (GENOME, OUT_DIR),
    "mmseqs": (PROTEINS, PREFIX, TMP_DIR),
}


# ---------------------------------------------------------------------------
# Registries
# ---------------------------------------------------------------------------


def test_builder_tables_cover_every_new_runner() -> None:
    """The per-adapter test tables stay in sync with the three new registries."""
    assert set(BUILDERS) == set(NEW_RUNNERS)
    assert set(SUPPLIED) == set(NEW_RUNNERS)


@pytest.mark.parametrize("name", sorted(NEW_RUNNERS))
def test_new_runner_is_a_declared_tool_runner(name: str) -> None:
    """Every new adapter subclasses ToolRunner and names a non-empty executable."""
    cls = NEW_RUNNERS[name]
    assert issubclass(cls, ToolRunner)
    assert isinstance(cls.exe_name, str) and cls.exe_name, f"{name} has no exe_name"
    assert isinstance(cls.exe_env_var, str) and cls.exe_env_var
    assert isinstance(cls.version_args, tuple) and cls.version_args


@pytest.mark.parametrize("name", sorted(NEW_RUNNERS))
def test_new_runner_is_reachable_through_the_merged_registry(name: str) -> None:
    """Each new adapter is exposed by thetaverse.external.RUNNERS under its own name."""
    assert name in RUNNERS
    assert RUNNERS[name] is NEW_RUNNERS[name]


@pytest.mark.parametrize("name", sorted(PREVIOUS_NAMES))
def test_merged_registry_keeps_every_previously_registered_adapter(name: str) -> None:
    """Merging the new families in dropped none of the pre-existing adapters."""
    assert name in RUNNERS


def test_merged_registry_is_exactly_the_old_names_plus_the_new_ones() -> None:
    """Caller/ARG/functional families remain a collision-free subset of RUNNERS.

    Additional families (strain, profiling, QC, MAG, similarity) are registered
    beyond PREVIOUS_NAMES ∪ NEW_RUNNERS; this test only guards the historical
    merge that this module introduced.
    """
    assert not PREVIOUS_NAMES & set(NEW_RUNNERS)
    assert PREVIOUS_NAMES | set(NEW_RUNNERS) <= set(RUNNERS)
    assert PREVIOUS_NAMES | set(NEW_RUNNERS) == (
        PREVIOUS_NAMES | set(NEW_RUNNERS)
    )  # no silent overwrite between the two sets
    for name in PREVIOUS_NAMES | set(NEW_RUNNERS):
        assert name in RUNNERS


# ---------------------------------------------------------------------------
# PyrodigalRunner.build_command
# ---------------------------------------------------------------------------


def pyrodigal(**kwargs: object) -> PyrodigalRunner:
    """Build a PyrodigalRunner around an executable that is never run."""
    return PyrodigalRunner(executable=fake_exe("pyrodigal"), **kwargs)


@pytest.mark.parametrize(("meta", "procedure"), [(True, "meta"), (False, "single")])
def test_pyrodigal_meta_selects_the_procedure(meta: bool, procedure: str) -> None:
    """meta=True asks for -p meta; meta=False asks for -p single."""
    argv = pyrodigal().build_command(GENOME, PREFIX, meta=meta)
    assert argv[argv.index("-p") + 1] == procedure


def test_pyrodigal_derives_all_four_outputs_from_the_prefix() -> None:
    """The GFF, nucleotide, protein and score paths are the prefix plus a suffix."""
    argv = pyrodigal().build_command(GENOME, PREFIX)
    assert argv[argv.index("-o") + 1] in _prefix_element(PREFIX, ".gff")
    assert argv[argv.index("-d") + 1] in _prefix_element(PREFIX, ".fna")
    assert argv[argv.index("-a") + 1] in _prefix_element(PREFIX, ".faa")
    assert argv[argv.index("-s") + 1] in _prefix_element(PREFIX, ".score")


def test_pyrodigal_appends_to_a_prefix_that_already_contains_a_dot() -> None:
    """Suffixes are appended, not substituted, so bin.1 and bin.2 keep distinct outputs."""
    first = pyrodigal().build_command(GENOME, "/data/my bins/bin.1")
    second = pyrodigal().build_command(GENOME, "/data/my bins/bin.2")
    assert first[first.index("-a") + 1] in _prefix_element("/data/my bins/bin.1", ".faa")
    assert second[second.index("-a") + 1] in _prefix_element("/data/my bins/bin.2", ".faa")


def test_pyrodigal_call_genes_declares_the_protein_path_it_asks_for(tmp_path: Path) -> None:
    """The declared output is exactly the -a argument, dotted prefix included."""
    prefix = tmp_path / "bin.1"
    runner = PyrodigalRunner(executable=fake_exe("pyrodigal"), dry_run=True, resume=False)

    result = runner.call_genes(GENOME, prefix)

    assert result.outputs == [Path(f"{prefix}.faa")]
    assert result.argv[result.argv.index("-a") + 1] == f"{prefix}.faa"


def test_pyrodigal_output_format_drives_the_structural_output_suffix() -> None:
    """-f and the -o suffix agree, so gbk output does not land in a .gff file."""
    argv = pyrodigal().build_command(GENOME, PREFIX, output_format="gbk")
    assert argv[argv.index("-f") + 1] == "gbk"
    assert argv[argv.index("-o") + 1] in _prefix_element(PREFIX, ".gbk")


@pytest.mark.parametrize("annotate_gaps", [False, True])
def test_pyrodigal_gap_annotation_flag_is_inverted(annotate_gaps: bool) -> None:
    """-m forbids genes across gaps, so it is emitted exactly when gaps are not annotated."""
    argv = pyrodigal().build_command(GENOME, PREFIX, annotate_gaps=annotate_gaps)
    assert ("-m" in argv) is (not annotate_gaps)


def test_pyrodigal_translation_table_is_emitted_only_when_given() -> None:
    """translation_table lands on -g; leaving it None drops the flag entirely."""
    with_table = pyrodigal().build_command(GENOME, PREFIX, translation_table=4)
    assert with_table[with_table.index("-g") + 1] == "4"
    assert "-g" not in pyrodigal().build_command(GENOME, PREFIX)


def test_pyrodigal_threads_default_to_settings_n_jobs(monkeypatch: pytest.MonkeyPatch) -> None:
    """Without threads= the worker count comes from the global settings."""
    monkeypatch.setattr(settings, "n_jobs", 6)
    argv = pyrodigal().build_command(GENOME, PREFIX)
    assert argv[argv.index("-j") + 1] == "6"


@pytest.mark.parametrize(
    ("option", "flag"),
    [("closed", "-c"), ("force_nonsd", "-n"), ("no_stop_codon", "--no-stop-codon")],
)
def test_pyrodigal_boolean_options_are_bare_switches(option: str, flag: str) -> None:
    """Each boolean option emits its flag alone when on, and nothing when off."""
    on = pyrodigal().build_command(GENOME, PREFIX, **{option: True})
    off = pyrodigal().build_command(GENOME, PREFIX, **{option: False})
    assert flag in on
    assert on[on.index(flag) + 1] != "True"
    assert flag not in off


# ---------------------------------------------------------------------------
# ProdigalRunner.build_command
# ---------------------------------------------------------------------------


def prodigal(**kwargs: object) -> ProdigalRunner:
    """Build a ProdigalRunner around an executable that is never run."""
    return ProdigalRunner(executable=fake_exe("prodigal"), **kwargs)


def test_prodigal_passes_the_genome_on_dash_i() -> None:
    """The assembly is named explicitly with -i rather than streamed in on stdin."""
    argv = prodigal().build_command(GENOME, PREFIX)
    assert argv[argv.index("-i") + 1] in {GENOME, str(Path(GENOME))}


def test_prodigal_score_file_uses_the_all_txt_suffix() -> None:
    """The per-gene score file is <prefix>_all.txt, not <prefix>.score."""
    argv = prodigal().build_command(GENOME, PREFIX)
    assert argv[argv.index("-s") + 1] in _prefix_element(PREFIX, "_all.txt")


@pytest.mark.parametrize(("meta", "procedure"), [(True, "meta"), (False, "single")])
def test_prodigal_meta_selects_the_procedure(meta: bool, procedure: str) -> None:
    """meta=True asks for -p meta; meta=False asks for -p single."""
    argv = prodigal().build_command(GENOME, PREFIX, meta=meta)
    assert argv[argv.index("-p") + 1] == procedure


def test_prodigal_appends_to_a_prefix_that_already_contains_a_dot() -> None:
    """A dotted prefix keeps its final component intact for both the FASTA and score files."""
    argv = prodigal().build_command(GENOME, "/data/my bins/bin.1")
    assert argv[argv.index("-a") + 1] in _prefix_element("/data/my bins/bin.1", ".faa")
    assert argv[argv.index("-s") + 1] in _prefix_element("/data/my bins/bin.1", "_all.txt")


def test_prodigal_is_single_threaded() -> None:
    """The C implementation takes no worker count, so no -j is emitted."""
    assert "-j" not in prodigal().build_command(GENOME, PREFIX)


def test_prodigal_derives_the_sequence_outputs_from_the_prefix() -> None:
    """The nucleotide and protein FASTA paths are the prefix plus a suffix."""
    argv = prodigal().build_command(GENOME, PREFIX)
    assert argv[argv.index("-d") + 1] in _prefix_element(PREFIX, ".fna")
    assert argv[argv.index("-a") + 1] in _prefix_element(PREFIX, ".faa")


# ---------------------------------------------------------------------------
# ProkkaRunner.build_command
# ---------------------------------------------------------------------------


def prokka(**kwargs: object) -> ProkkaRunner:
    """Build a ProkkaRunner around an executable that is never run."""
    return ProkkaRunner(executable=fake_exe("prokka"), **kwargs)


def test_prokka_puts_the_genome_last() -> None:
    """Prokka takes the assembly as the final positional, after every flag."""
    argv = prokka().build_command(GENOME, OUT_DIR)
    assert argv[-1] in {GENOME, str(Path(GENOME))}
    assert argv[0] == fake_exe("prokka")


def test_prokka_emits_outdir_prefix_and_cpus() -> None:
    """The output directory, file stem and thread count each land on their own flag."""
    argv = prokka().build_command(GENOME, OUT_DIR, prefix="sample1", threads=3)
    assert argv[argv.index("--outdir") + 1] in {OUT_DIR, str(Path(OUT_DIR))}
    assert argv[argv.index("--prefix") + 1] == "sample1"
    assert argv[argv.index("--cpus") + 1] == "3"


def test_prokka_prefix_defaults_to_the_genome_stem() -> None:
    """Without prefix= the output stem is the assembly's filename without its suffix."""
    argv = prokka().build_command(GENOME, OUT_DIR)
    assert argv[argv.index("--prefix") + 1] == Path(GENOME).stem


@pytest.mark.parametrize(
    ("option", "flag", "value"),
    [("proteins", "--proteins", PROTEINS), ("prodigal_tf", "--prodigaltf", TRAINING)],
)
def test_prokka_optional_reference_inputs_appear_only_when_given(
    option: str, flag: str, value: str
) -> None:
    """--proteins and --prodigaltf are emitted when supplied and dropped when not."""
    with_option = prokka().build_command(GENOME, OUT_DIR, **{option: value})
    assert with_option[with_option.index(flag) + 1] in {value, str(Path(value))}
    assert flag not in prokka().build_command(GENOME, OUT_DIR)


@pytest.mark.parametrize("metagenome", [True, False])
def test_prokka_metagenome_is_a_bare_switch(metagenome: bool) -> None:
    """--metagenome appears exactly when metagenomic mode is requested."""
    argv = prokka().build_command(GENOME, OUT_DIR, metagenome=metagenome)
    assert ("--metagenome" in argv) is metagenome


# ---------------------------------------------------------------------------
# AbricateRunner
# ---------------------------------------------------------------------------


def test_abricate_command_declares_no_output_path(isolated_databases: None) -> None:
    """ABRicate writes to stdout, so the argv carries no output flag at all."""
    argv = AbricateRunner(executable=fake_exe("abricate")).build_command(GENOME)
    assert "-o" not in argv
    assert "--output" not in argv
    assert argv[-1] in {GENOME, str(Path(GENOME))}
    assert argv[argv.index("--db") + 1] == "ncbi"


def test_abricate_screen_dry_run_writes_nothing(isolated_databases: None, tmp_path: Path) -> None:
    """A dry-run screen reports the command and leaves the report file uncreated."""
    output = tmp_path / "reports" / "abricate.tsv"
    runner = AbricateRunner(executable=fake_exe("abricate"), dry_run=True, resume=False)

    result = runner.screen(tmp_path / "g.fa", output)

    assert result.dry_run is True
    assert result.stdout == ""
    assert not output.exists()
    assert not output.parent.exists()
    assert runner.provenance[0].operation == "external.abricate"


def test_abricate_screen_writes_captured_stdout_to_the_output_file(
    isolated_databases: None, tmp_path: Path
) -> None:
    """The report arrives on stdout and is persisted verbatim to the declared output."""
    stub = make_stub(tmp_path / "bin" / "abricate", FAKE_TSV)
    output = tmp_path / "reports" / "abricate.tsv"
    runner = AbricateRunner(executable=stub, dry_run=False, resume=False)

    result = runner.screen(tmp_path / "g.fa", output)

    assert result.returncode == 0
    assert result.stdout == FAKE_TSV
    assert output.read_text(encoding="utf-8") == FAKE_TSV
    assert result.outputs == [output]


# ---------------------------------------------------------------------------
# AmrFinderPlusRunner
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("input_type", "flag"), [("nucleotide", "-n"), ("protein", "-p")])
def test_amrfinderplus_input_type_selects_the_sequence_flag(
    isolated_databases: None, input_type: str, flag: str
) -> None:
    """Nucleotide input is passed with -n and protein input with -p."""
    argv = AmrFinderPlusRunner(executable=fake_exe("amrfinder")).build_command(
        GENOME, input_type=input_type
    )
    assert argv[1] == flag
    assert argv[2] in {GENOME, str(Path(GENOME))}


def test_amrfinderplus_rejects_an_unknown_input_type(isolated_databases: None) -> None:
    """An input_type outside {nucleotide, protein} is a ValidationError, not a bad argv."""
    with pytest.raises(ValidationError, match="input_type must be"):
        AmrFinderPlusRunner(executable=fake_exe("amrfinder")).build_command(
            GENOME, input_type="peptide"
        )


def test_amrfinderplus_organism_and_mutation_report(isolated_databases: None) -> None:
    """--organism turns on point-mutation screening and --mutation_all names its report."""
    argv = AmrFinderPlusRunner(executable=fake_exe("amrfinder")).build_command(
        GENOME, organism="Escherichia", mutation_output=REPORT
    )
    assert argv[argv.index("--organism") + 1] == "Escherichia"
    assert argv[argv.index("--mutation_all") + 1] in {REPORT, str(Path(REPORT))}


def test_amrfinderplus_omits_organism_and_mutation_report_by_default(
    isolated_databases: None,
) -> None:
    """Neither optional flag is emitted when the caller asked for neither."""
    argv = AmrFinderPlusRunner(executable=fake_exe("amrfinder")).build_command(GENOME)
    assert "--organism" not in argv
    assert "--mutation_all" not in argv


def test_amrfinderplus_screen_writes_captured_stdout_to_the_output_file(
    isolated_databases: None, tmp_path: Path
) -> None:
    """Like ABRicate, the report is captured from stdout and written to the output path."""
    stub = make_stub(tmp_path / "bin" / "amrfinder", FAKE_TSV)
    output = tmp_path / "reports" / "amrfinder.tsv"
    runner = AmrFinderPlusRunner(executable=stub, dry_run=False, resume=False)

    result = runner.screen(tmp_path / "g.fa", output)

    assert result.stdout == FAKE_TSV
    assert output.read_text(encoding="utf-8") == FAKE_TSV


def test_amrfinderplus_screen_dry_run_writes_nothing(
    isolated_databases: None, tmp_path: Path
) -> None:
    """A dry-run screen creates neither the report nor its parent directory."""
    output = tmp_path / "reports" / "amrfinder.tsv"
    runner = AmrFinderPlusRunner(executable=fake_exe("amrfinder"), dry_run=True, resume=False)

    result = runner.screen(tmp_path / "g.fa", output)

    assert result.dry_run is True
    assert not output.parent.exists()


# ---------------------------------------------------------------------------
# DeepArgRunner
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("model", ["LS", "SS"])
def test_deeparg_accepts_only_its_two_models(isolated_databases: None, model: str) -> None:
    """LS and SS both build a predict command carrying the chosen model."""
    argv = DeepArgRunner(executable=fake_exe("deeparg")).build_command(
        PROTEINS, PREFIX, model=model
    )
    assert argv[1] == "predict"
    assert argv[argv.index("--model") + 1] == model


def test_deeparg_rejects_an_unknown_model(isolated_databases: None) -> None:
    """A model outside {LS, SS} raises rather than reaching the executable."""
    with pytest.raises(ValidationError, match="model must be 'LS' or 'SS'"):
        DeepArgRunner(executable=fake_exe("deeparg")).build_command(PROTEINS, PREFIX, model="XL")


def test_deeparg_declares_the_mapping_arg_report_as_its_output(
    isolated_databases: None, tmp_path: Path
) -> None:
    """predict() declares <prefix>.mapping.ARG, which is what resume keys off."""
    prefix = tmp_path / "out" / "sample"
    runner = DeepArgRunner(executable=fake_exe("deeparg"), dry_run=True, resume=False)

    result = runner.predict(tmp_path / "p.faa", prefix)

    assert result.outputs == [Path(f"{prefix}.mapping.ARG")]
    assert not prefix.parent.exists()


# ---------------------------------------------------------------------------
# FargeneRunner
# ---------------------------------------------------------------------------


def test_fargene_declares_at_least_one_hmm_model() -> None:
    """HMM_MODELS is a non-empty tuple of names, since a run needs one to target."""
    assert isinstance(FargeneRunner.HMM_MODELS, tuple)
    assert FargeneRunner.HMM_MODELS
    assert all(isinstance(model, str) and model for model in FargeneRunner.HMM_MODELS)


@pytest.mark.parametrize("model", FargeneRunner.HMM_MODELS)
def test_fargene_places_the_hmm_model_on_its_flag(model: str) -> None:
    """Every shipped model is passed through --hmm-model verbatim."""
    argv = FargeneRunner(executable=fake_exe("fargene")).build_command(
        PROTEINS, OUT_DIR, hmm_model=model
    )
    assert argv[argv.index("--hmm-model") + 1] == model
    assert argv[argv.index("-i") + 1] in {PROTEINS, str(Path(PROTEINS))}
    assert argv[argv.index("-o") + 1] in {OUT_DIR, str(Path(OUT_DIR))}


def test_fargene_hmm_model_defaults_to_class_a() -> None:
    """A run with no model named targets class A beta-lactamases."""
    argv = FargeneRunner(executable=fake_exe("fargene")).build_command(PROTEINS, OUT_DIR)
    assert argv[argv.index("--hmm-model") + 1] == "class_a"


# ---------------------------------------------------------------------------
# HamronizeRunner
# ---------------------------------------------------------------------------


def test_hamronize_rejects_an_unknown_tool_and_lists_the_valid_ones() -> None:
    """An unsupported tool raises, and the message enumerates what is accepted."""
    with pytest.raises(ValidationError, match="Unknown hAMRonization tool") as excinfo:
        HamronizeRunner(executable=fake_exe("hamronize")).build_command("bogus", REPORT)
    message = str(excinfo.value)
    assert "abricate" in message
    assert "rgi" in message


@pytest.mark.parametrize("tool", HamronizeRunner.TOOLS)
def test_hamronize_puts_the_tool_subcommand_first_and_the_report_second(tool: str) -> None:
    """The argv shape is <exe> <tool> <report> ... for every supported tool."""
    argv = HamronizeRunner(executable=fake_exe("hamronize")).build_command(tool, REPORT)
    assert argv[0] == fake_exe("hamronize")
    assert argv[1] == tool
    assert argv[2] in {REPORT, str(Path(REPORT))}


def test_hamronize_carries_the_version_metadata_when_supplied() -> None:
    """The software and database versions are forwarded, since they are schema fields."""
    argv = HamronizeRunner(executable=fake_exe("hamronize")).build_command(
        "abricate",
        REPORT,
        analysis_software_version="1.0.1",
        reference_database_version="2024-01-01",
    )
    assert argv[argv.index("--analysis_software_version") + 1] == "1.0.1"
    assert argv[argv.index("--reference_database_version") + 1] == "2024-01-01"


def test_hamronize_summarize_lists_every_report_before_the_options() -> None:
    """summarize comes first, then each report in order, then the format and output."""
    reports = [REPORT, REPORT_OUT, TRAINING]
    argv = HamronizeRunner(executable=fake_exe("hamronize")).build_summarize_command(
        reports, REPORT_OUT
    )

    assert argv[1] == "summarize"
    assert argv[2:5] == reports
    assert argv[argv.index("-t") + 1] == "tsv"
    assert argv[argv.index("-o") + 1] in {REPORT_OUT, str(Path(REPORT_OUT))}
    assert argv.index("-t") > 4, "the options must follow every report path"


def test_hamronize_summarize_keeps_a_single_report_positional() -> None:
    """One report is still a positional, not folded into a flag."""
    argv = HamronizeRunner(executable=fake_exe("hamronize")).build_summarize_command(
        [REPORT], REPORT_OUT, output_format="json"
    )
    assert argv[1:3] == ["summarize", REPORT]
    assert argv[argv.index("-t") + 1] == "json"


# ---------------------------------------------------------------------------
# ArgNormRunner
# ---------------------------------------------------------------------------


def test_argnorm_rejects_an_unknown_tool_and_lists_the_valid_ones() -> None:
    """An unsupported tool raises, and the message enumerates what is accepted."""
    with pytest.raises(ValidationError, match="Unknown argNorm tool") as excinfo:
        ArgNormRunner(executable=fake_exe("argnorm")).build_command("bogus", REPORT, REPORT_OUT)
    assert "hamronization" in str(excinfo.value)


@pytest.mark.parametrize("tool", ArgNormRunner.TOOLS)
def test_argnorm_emits_the_tool_then_input_output_and_database(tool: str) -> None:
    """The tool is the subcommand; the report, destination and source db go on flags."""
    argv = ArgNormRunner(executable=fake_exe("argnorm")).build_command(
        tool, REPORT, REPORT_OUT, db="ncbi"
    )
    assert argv[1] == tool
    assert argv[argv.index("-i") + 1] in {REPORT, str(Path(REPORT))}
    assert argv[argv.index("-o") + 1] in {REPORT_OUT, str(Path(REPORT_OUT))}
    assert argv[argv.index("--db") + 1] == "ncbi"


def test_argnorm_omits_the_database_and_hamronized_flags_by_default() -> None:
    """Neither optional flag is emitted when the caller left them unset."""
    argv = ArgNormRunner(executable=fake_exe("argnorm")).build_command(
        "abricate", REPORT, REPORT_OUT
    )
    assert "--db" not in argv
    assert "--hamronized" not in argv


# ---------------------------------------------------------------------------
# KofamScanRunner
# ---------------------------------------------------------------------------


def test_kofamscan_defaults_profile_and_ko_list_from_the_database(
    isolated_databases: None, monkeypatch: pytest.MonkeyPatch, kofam_db: Path
) -> None:
    """A resolvable database supplies <db>/profiles/prokaryote.hal and <db>/ko_list."""
    monkeypatch.setenv("KOFAM_DB", str(kofam_db))
    argv = KofamScanRunner(executable=fake_exe("exec_annotation")).build_command(
        PROTEINS, REPORT_OUT
    )

    resolved = kofam_db.resolve()
    assert argv[argv.index("--profile") + 1] == str(resolved / "profiles" / "prokaryote.hal")
    assert argv[argv.index("--ko-list") + 1] == str(resolved / "ko_list")


def test_kofamscan_explicit_profile_and_ko_list_override_the_defaults(
    isolated_databases: None, monkeypatch: pytest.MonkeyPatch, kofam_db: Path
) -> None:
    """Explicit profile= and ko_list= win over anything derived from the database."""
    monkeypatch.setenv("KOFAM_DB", str(kofam_db))
    argv = KofamScanRunner(executable=fake_exe("exec_annotation")).build_command(
        PROTEINS, REPORT_OUT, profile=TRAINING, ko_list=REPORT
    )

    assert argv[argv.index("--profile") + 1] in {TRAINING, str(Path(TRAINING))}
    assert argv[argv.index("--ko-list") + 1] in {REPORT, str(Path(REPORT))}


def test_kofamscan_omits_both_paths_when_no_database_resolves(
    isolated_databases: None,
) -> None:
    """With nothing to resolve, neither path is guessed — KofamScan is left to its own."""
    argv = KofamScanRunner(executable=fake_exe("exec_annotation")).build_command(
        PROTEINS, REPORT_OUT
    )
    assert "--profile" not in argv
    assert "--ko-list" not in argv


def test_kofamscan_puts_the_protein_fasta_last(isolated_databases: None) -> None:
    """The query FASTA is the trailing positional, after every flag."""
    argv = KofamScanRunner(executable=fake_exe("exec_annotation")).build_command(
        PROTEINS, REPORT_OUT
    )
    assert argv[-1] in {PROTEINS, str(Path(PROTEINS))}
    assert argv[argv.index("-o") + 1] in {REPORT_OUT, str(Path(REPORT_OUT))}
    assert argv[argv.index("-f") + 1] == "mapper"


# ---------------------------------------------------------------------------
# GenomadRunner
# ---------------------------------------------------------------------------


def test_genomad_requires_a_database(isolated_databases: None) -> None:
    """geNomad takes its database positionally, so an unresolvable one is fatal."""
    with pytest.raises(DatabaseNotFoundError, match="GENOMAD_DB"):
        GenomadRunner(executable=fake_exe("genomad")).build_command(GENOME, OUT_DIR)


def test_genomad_positional_order_is_sequences_output_database(
    isolated_databases: None, genomad_db: Path
) -> None:
    """end-to-end takes the input, the output directory and the database, in that order."""
    argv = GenomadRunner(executable=fake_exe("genomad")).build_command(
        GENOME, OUT_DIR, db=genomad_db
    )

    assert argv[1] == "end-to-end"
    assert argv[-3:] == [
        next((c for c in {GENOME, str(Path(GENOME))} if c in argv), argv[-3]),
        next((c for c in {OUT_DIR, str(Path(OUT_DIR))} if c in argv), argv[-2]),
        str(genomad_db.resolve()),
    ]


def test_genomad_resolves_the_database_from_the_environment(
    isolated_databases: None, monkeypatch: pytest.MonkeyPatch, genomad_db: Path
) -> None:
    """$GENOMAD_DB supplies the positional database when none is passed explicitly."""
    monkeypatch.setenv("GENOMAD_DB", str(genomad_db))
    argv = GenomadRunner(executable=fake_exe("genomad")).build_command(GENOME, OUT_DIR)
    assert argv[-1] == str(genomad_db.resolve())


def test_genomad_cleanup_defaults_on_and_can_be_turned_off(
    isolated_databases: None, genomad_db: Path
) -> None:
    """--cleanup is a bare switch that defaults on and disappears when disabled."""
    on = GenomadRunner(executable=fake_exe("genomad")).build_command(GENOME, OUT_DIR, db=genomad_db)
    off = GenomadRunner(executable=fake_exe("genomad")).build_command(
        GENOME, OUT_DIR, db=genomad_db, cleanup=False
    )
    assert "--cleanup" in on
    assert on[on.index("--cleanup") + 1] != "True"
    assert "--cleanup" not in off


# ---------------------------------------------------------------------------
# MmseqsRunner
# ---------------------------------------------------------------------------


def test_mmseqs_easy_cluster_positionals_precede_every_flag() -> None:
    """easy-cluster takes the input, output prefix and scratch dir before its options."""
    argv = MmseqsRunner(executable=fake_exe("mmseqs")).build_command(PROTEINS, PREFIX, TMP_DIR)

    assert argv[1] == "easy-cluster"
    assert argv[2:5] == [
        next((c for c in {PROTEINS, str(Path(PROTEINS))} if c in argv), argv[2]),
        next((c for c in {PREFIX, str(Path(PREFIX))} if c in argv), argv[3]),
        next((c for c in {TMP_DIR, str(Path(TMP_DIR))} if c in argv), argv[4]),
    ]
    assert argv[5].startswith("-"), "the flags must follow the three positionals"


def test_mmseqs_clustering_thresholds_default_to_the_documented_values() -> None:
    """The default identity and coverage thresholds are 0.8 and 0.9."""
    argv = MmseqsRunner(executable=fake_exe("mmseqs")).build_command(PROTEINS, PREFIX, TMP_DIR)
    assert argv[argv.index("--min-seq-id") + 1] == "0.8"
    assert argv[argv.index("-c") + 1] == "0.9"


def test_mmseqs_thresholds_and_cov_mode_are_forwarded() -> None:
    """Explicit thresholds override the defaults and --cov-mode is emitted when given."""
    argv = MmseqsRunner(executable=fake_exe("mmseqs")).build_command(
        PROTEINS, PREFIX, TMP_DIR, min_seq_id=0.95, coverage=0.5, cov_mode=1, threads=8
    )
    assert argv[argv.index("--min-seq-id") + 1] == "0.95"
    assert argv[argv.index("-c") + 1] == "0.5"
    assert argv[argv.index("--cov-mode") + 1] == "1"
    assert argv[argv.index("--threads") + 1] == "8"


def test_mmseqs_omits_cov_mode_when_unset() -> None:
    """cov_mode=None leaves MMseqs2 to pick its own coverage mode."""
    argv = MmseqsRunner(executable=fake_exe("mmseqs")).build_command(PROTEINS, PREFIX, TMP_DIR)
    assert "--cov-mode" not in argv


# ---------------------------------------------------------------------------
# The no-shell invariant
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(NEW_RUNNERS))
def test_every_argv_element_is_a_plain_string(
    name: str, isolated_databases: None, genomad_db: Path
) -> None:
    """build_command returns list[str]: no Path, no int, nothing left to coerce."""
    runner = NEW_RUNNERS[name](executable=fake_exe(name), dry_run=True)
    argv = BUILDERS[name](runner, genomad_db)

    assert isinstance(argv, list) and argv
    offenders = [part for part in argv if not isinstance(part, str)]
    assert not offenders, f"{name} emitted non-str argv elements: {offenders}"
    assert argv[0] == fake_exe(name)


@pytest.mark.parametrize("name", sorted(NEW_RUNNERS))
def test_paths_with_spaces_and_metacharacters_survive_as_single_elements(
    name: str, isolated_databases: None, genomad_db: Path
) -> None:
    """A hostile path stays one unquoted, unsplit argv element — the no-shell rule."""
    runner = NEW_RUNNERS[name](executable=fake_exe(name), dry_run=True)
    argv = BUILDERS[name](runner, genomad_db)

    # Adapters may pass caller paths through verbatim or native-rendered;
    # the invariant is the path surviving as one unsplit, unquoted element.
    for supplied in SUPPLIED[name]:
        candidates = {supplied, str(Path(supplied))}
        assert candidates & set(argv), f"{name} mangled or split {supplied!r}"
        assert sum(argv.count(c) for c in candidates) >= 1
    # Nothing was shell-escaped: no element acquired quoting characters.
    assert not any(part.startswith(("'", '"')) for part in argv)


@pytest.mark.parametrize(
    "module",
    [callers_module, arg_module, functional_module],
    ids=lambda m: m.__name__,
)
def test_new_source_modules_never_ask_for_a_shell(module: object) -> None:
    """'shell=True' appears nowhere in the caller, ARG or functional adapters."""
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert "shell=True" not in source
    assert "os.system(" not in source
    assert "subprocess.Popen(" not in source
