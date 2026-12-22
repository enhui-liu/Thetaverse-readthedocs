"""Executable-level tests for the strict HUMAnN runner."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

from thetaverse.core.exceptions import ExecutableNotFoundError, ValidationError
from thetaverse.enzyme import read_humann
from thetaverse.external import HumannRunner


def _make_executable(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if os.name == "nt":
        # cmd does not honour shebangs: launch a sibling script through a
        # batch file so the runner sees a launchable executable.
        script = path.with_name(path.name + ".py")
        script.write_text(body + "\n", encoding="utf-8")
        launcher = path.with_name(path.name + ".bat")
        launcher.write_text(
            f'@chcp 65001 >nul\n@"{sys.executable}" "{script}" %*\n', encoding="utf-8"
        )
        return launcher
    path.write_text(f"#!{sys.executable}\n{body}\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _profile_stub(path: Path, *, numbered: bool = True) -> Path:
    numbers = "{'genefamilies': '2_', 'pathabundance': '4_', 'pathcoverage': '5_'}"
    if not numbered:
        numbers = "{'genefamilies': '', 'pathabundance': '', 'pathcoverage': ''}"
    return _make_executable(
        path,
        f"""from pathlib import Path
import sys
def value(flag):
    return sys.argv[sys.argv.index(flag) + 1]
out = Path(value('--output'))
out.mkdir(parents=True, exist_ok=True)
base = value('--output-basename')
numbers = {numbers}
headers = {{
    'genefamilies': '# Gene Family',
    'pathabundance': '# Pathway',
    'pathcoverage': '# Pathway',
}}
features = {{
    'genefamilies': 'UniRef90_A',
    'pathabundance': 'PWY-001',
    'pathcoverage': 'PWY-001',
}}
for kind in ('genefamilies', 'pathabundance', 'pathcoverage'):
    target = out / f"{{base}}_{{numbers[kind]}}{{kind}}.tsv"
    target.write_text(f"{{headers[kind]}}\\t{{base}}\\n{{features[kind]}}\\t1.0\\n")
""",
    )


def test_humann_output_basename_strips_compound_sequence_suffixes() -> None:
    assert HumannRunner.output_basename("/reads/cohort.S01.fastq.gz") == "cohort.S01"
    assert HumannRunner.output_basename("sample.fasta") == "sample"
    assert HumannRunner.output_basename("sample.m8") == "sample"


def test_humann_build_command_forwards_real_profile_options(tmp_path: Path) -> None:
    executable = _make_executable(tmp_path / "humann", "pass")
    runner = HumannRunner(executable=executable, dry_run=True)

    argv = runner.build_command(
        "/reads/S01.fastq.gz",
        "/results/humann run",
        threads=12,
        nucleotide_database="/db/chocophlan data",
        protein_database="/db/uniref data",
        taxonomic_profile="/profiles/S01 profile.tsv",
        remove_temp_output=True,
        remove_stratified_output=True,
        humann_resume=True,
        bypass_translated_search=True,
    )

    assert argv[0] == str(executable)
    assert argv[argv.index("--input") + 1] == str(Path("/reads/S01.fastq.gz"))
    assert argv[argv.index("--output") + 1] == str(Path("/results/humann run"))
    assert argv[argv.index("--output-basename") + 1] == "S01"
    assert argv[argv.index("--threads") + 1] == "12"
    assert argv[argv.index("--nucleotide-database") + 1] in {
        "/db/chocophlan data",
        str(Path("/db/chocophlan data")),
    }
    assert argv[argv.index("--protein-database") + 1] in {
        "/db/uniref data",
        str(Path("/db/uniref data")),
    }
    assert argv[argv.index("--taxonomic-profile") + 1] in {
        "/profiles/S01 profile.tsv",
        str(Path("/profiles/S01 profile.tsv")),
    }
    assert "--remove-temp-output" in argv
    assert "--remove-stratified-output" in argv
    assert "--resume" in argv
    assert "--bypass-translated-search" in argv


def test_humann_profile_dry_run_declares_three_tables_without_writing(tmp_path: Path) -> None:
    runner = HumannRunner(executable=tmp_path / "humann", dry_run=True, resume=False)
    output_dir = tmp_path / "results"

    result = runner.profile(tmp_path / "S01.fastq.gz", output_dir)

    assert result.dry_run is True
    assert result.outputs == [
        output_dir / "S01_genefamilies.tsv",
        output_dir / "S01_pathabundance.tsv",
        output_dir / "S01_pathcoverage.tsv",
    ]
    assert not output_dir.exists()
    assert runner.provenance[0].operation == "external.humann.profile"


@pytest.mark.parametrize("numbered", [False, True], ids=["humann3", "numbered"])
def test_humann_profile_requires_and_reports_real_tables(tmp_path: Path, numbered: bool) -> None:
    executable = _profile_stub(tmp_path / "bin" / "humann", numbered=numbered)
    output_dir = tmp_path / "results with spaces & symbols"
    runner = HumannRunner(executable=executable, dry_run=False, resume=False)

    result = runner.profile(tmp_path / "S01.fastq.gz", output_dir)

    assert len(result.outputs) == 3
    assert all(path.is_file() for path in result.outputs)
    assert runner.provenance[0].outputs == [str(path) for path in result.outputs]
    pathways = read_humann(output_dir, table="pathabundance")
    assert pathways.shape == (1, 1)
    assert pathways.obs_names.tolist() == ["S01"]
    assert pathways.var_names.tolist() == ["PWY-001"]


def test_humann_profile_rejects_zero_exit_without_tables(tmp_path: Path) -> None:
    executable = _make_executable(tmp_path / "bin" / "humann", "pass")
    runner = HumannRunner(executable=executable, dry_run=False, resume=False)

    with pytest.raises(ValidationError, match="without required tsv table"):
        runner.profile(tmp_path / "S01.fastq.gz", tmp_path / "results")

    assert runner.provenance[0].notes == "completed without required HUMAnN tables"


def test_humann_resume_skips_only_a_complete_three_table_result(tmp_path: Path) -> None:
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    for number, kind in (("2", "genefamilies"), ("4", "pathabundance"), ("5", "pathcoverage")):
        (output_dir / f"S01_{number}_{kind}.tsv").write_text("complete\n", encoding="utf-8")
    executable = _make_executable(tmp_path / "bin" / "must-not-run", "raise SystemExit(9)")
    runner = HumannRunner(executable=executable, dry_run=False, resume=True)

    result = runner.profile(tmp_path / "S01.fastq.gz", output_dir)

    assert result.skipped is True
    assert all("_2_" in str(result.outputs[0]) for _ in [0])
    assert runner.provenance[0].notes == "skipped (resume)"


def test_humann_join_tables_uses_companion_executable_and_declares_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    joiner = _make_executable(
        tmp_path / "bin" / "humann_join_tables",
        """from pathlib import Path
import sys
output = Path(sys.argv[sys.argv.index('--output') + 1])
output.write_text('# Pathway\\tS01\\nPWY-001\\t1.0\\n')
""",
    )
    monkeypatch.setenv("HUMANN_JOIN_TABLES_EXE", str(joiner))
    runner = HumannRunner(executable=tmp_path / "humann", dry_run=False, resume=False)
    output = tmp_path / "joined" / "pathabundance.tsv"

    result = runner.join_tables(
        tmp_path / "per sample", output, file_name="pathabundance", verbose=True
    )

    assert result.outputs == [output]
    assert output.is_file()
    assert result.argv[0] == str(joiner.resolve())
    assert result.argv[result.argv.index("--file_name") + 1] == "pathabundance"
    assert "--verbose" in result.argv
    assert runner.provenance[0].operation == "external.humann.join_tables"


def test_humann_join_accepts_an_explicit_companion_path(tmp_path: Path) -> None:
    joiner = _make_executable(tmp_path / "bin" / "join tables", "pass")
    runner = HumannRunner(executable=tmp_path / "humann", dry_run=True)
    argv = runner.build_join_command(
        tmp_path / "inputs", tmp_path / "joined.tsv", join_executable=joiner
    )
    assert argv[0] == str(joiner)


def test_humann_join_requires_real_companion_outside_dry_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.delenv("HUMANN_JOIN_TABLES_EXE", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))
    runner = HumannRunner(executable=tmp_path / "humann", dry_run=False)

    with pytest.raises(ExecutableNotFoundError, match="HUMANN_JOIN_TABLES_EXE"):
        runner.build_join_command(tmp_path / "inputs", tmp_path / "joined.tsv")


def test_humann_rejects_unsupported_output_format(tmp_path: Path) -> None:
    runner = HumannRunner(executable=tmp_path / "humann", dry_run=True)
    with pytest.raises(ValidationError, match="output_format"):
        runner.build_command("S01.fastq.gz", tmp_path, output_format="csv")
