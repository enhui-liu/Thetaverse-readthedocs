"""Inspectable reference definitions, distinct from validated end-to-end runs."""

import copy
import os
from pathlib import Path

from ..core.exceptions import ValidationError

_A = [
    ("qc", ["fastp"], [], []),
    ("host_removal", ["bowtie2", "bowtie2-build", "samtools"], ["host_reference"], ["qc"]),
    ("taxonomy", ["metaphlan"], ["metaphlan_db"], ["host_removal"]),
    ("function", ["humann"], ["humann_nucleotide_db", "humann_protein_db"], ["taxonomy"]),
    ("typed_import", [], [], ["taxonomy", "function"]),
    ("bundle", [], [], ["typed_import"]),
]
_B = [
    ("qc", ["fastp"], [], []),
    ("host_removal", ["bowtie2", "bowtie2-build", "samtools"], ["host_reference"], ["qc"]),
    ("assembly", ["megahit"], [], ["host_removal"]),
    ("coverage", ["bowtie2", "bowtie2-build", "samtools"], [], ["assembly"]),
    (
        "binning",
        [
            "metabat2",
            "jgi_summarize_bam_contig_depths",
            "run_MaxBin.pl",
            "concoct",
            "cut_up_fasta.py",
            "concoct_coverage_table.py",
            "merge_cutup_clustering.py",
        ],
        [],
        ["coverage"],
    ),
    ("refinement", ["DAS_Tool"], ["das_db"], ["binning"]),
    ("quality", ["checkm2", "gunc"], ["checkm2_db", "gunc_db"], ["refinement"]),
    ("taxonomy", ["gtdbtk"], ["gtdb_db"], ["quality"]),
    ("genes", ["prodigal"], [], ["quality"]),
    (
        "annotation",
        ["amrfinder", "genomad", "run_dbcan"],
        ["amrfinder_db", "genomad_db", "dbcan_db"],
        ["genes"],
    ),
    ("relations", [], [], ["taxonomy", "annotation"]),
    ("bundle", [], [], ["relations"]),
]
_M = [
    ("qc", ["reference-cli", "fastp"], ["reference_environment_lock"], []),
    ("host_removal", ["reference-cli", "bowtie2", "samtools"], ["human_pangenome"], ["qc"]),
    ("assembly", ["reference-cli", "spades.py"], [], ["host_removal"]),
    ("mapping", ["reference-cli", "bowtie2", "samtools"], [], ["assembly"]),
    ("binning", ["reference-cli", "metabat2"], [], ["mapping"]),
    ("quality", ["reference-cli", "busco"], ["bacteria_odb12"], ["binning"]),
    ("dereplication", ["reference-cli", "sourmash"], [], ["quality"]),
    ("taxonomy", ["reference-cli", "kraken2"], ["kraken2_pluspfp"], ["dereplication"]),
    ("abundance", ["reference-cli", "bowtie2", "samtools"], [], ["dereplication"]),
    (
        "evaluation",
        ["reference-cli", "metaquast.py"],
        ["cami_truth", "taxonomy_alignment", "composition_environment_lock"],
        ["taxonomy", "abundance"],
    ),
]
REFERENCE_PROFILES = ("A", "B", "reference-paper", "reference-archive")


def get_reference_profile(name):
    """Return a detached planning definition, not an executable or L4 claim.

    A/B follow the project framework plan. The two archived reference definitions
    keep paper and archived values separate. Unknown tool/database versions and
    scientific parameters require an actual resource/parameter lock before a
    complete experiment. Planning never launches commands or downloads data.
    """
    if name not in REFERENCE_PROFILES:
        raise ValidationError(f"unknown reference profile {name!r}")
    stages = _A if name == "A" else _B if name == "B" else _M
    result = {
        "schema": "thetaverse.reference-profile/v1-draft",
        "name": name,
        "origin": "senior_framework_plan"
        if name in {"A", "B"}
        else "external reference methods and author archives",
        "execution_state": "planning_definition_only",
        "complete_reference_validated": False,
        "required_inputs": ["paired_read_manifest", "sample_metadata"],
        "stages": [dict(zip(["name", "tools", "resources", "depends_on"], row)) for row in stages],
        "tool_versions": "must be explicitly locked; never inferred from plugin names",
        "database_versions": "must be explicitly locked and checksummed",
        "scientific_parameters": "case-specific explicit lock required",
        "maturity": "no automatic L3 or L4 promotion",
    }
    if name == "B":
        result["not_implemented_stages"] = [
            "dereplication/dRep",
            "abundance/CoverM",
            "multi-sample coassembly",
        ]
        result["unresolved"] = [
            "P1a dereplication/dRep is not implemented in this planning DAG",
            "P1a abundance/CoverM is not implemented in this planning DAG",
            "P1a multi-sample coassembly is not implemented in this planning DAG",
        ]
    if name in {"reference-paper", "reference-archive"}:
        paper = name.endswith("paper")
        result.update(
            expected_samples=49,
            author_repository_commit="bcc42311b3f82553727dbe912ff084ec759e20dc",
            parameters={
                "qc.qualified_quality_phred": 30,
                "qc.cut_tail": True,
                "assembly.meta": True,
                "assembly.coassemble": False,
                "quality.where": "completeness>50",
                "quality.lineage": "bacteria_odb12",
                "sourmash.ksizes": 35,
                "sourmash.scaled": 10 if paper else 100,
                "dereplication.similarity_threshold": 0.97,
                "abundance.min_mapq": 42,
                "abundance.min_base_quality": 20 if paper else 0,
                "abundance.metric": None if paper else "TPM",
                "taxonomy.confidence": None if paper else 0.0,
                "composition.depth": 7,
            },
            unresolved=[
                "paper scaled 10 versus archived 100",
                "paper base quality 20 versus archived 0",
                "THMP Kraken confidence refers to another paper section; archived confidence is 0.0",
                "historical CLI and complete environment/database locks are not reconstructed",
            ],
            no_substitutions={"metaSPAdes": "MEGAHIT", "BUSCO": "CheckM2", "Kraken2": "GTDB-Tk"},
        )
        result["parameter_sources"] = {
            "composition.depth": "author notebook cell 41, not an explicit paper parameter",
            "abundance.metric": "paper discusses RPKM/TPM without fixing one; archives explicitly use tpm",
            "qc": "paper and nearest fastp ancestors of all 49 archived assemblies; earlier Q32 ancestry retained separately",
        }
        if paper:
            result["unresolved"].append(
                "paper does not explicitly fix RPKM versus TPM for all benchmark outputs"
            )
        else:
            result["parameters"].update({"assembly.threads": 4, "assembly.memory_gb": 250})
    return copy.deepcopy(result)


def reference_readiness(name, resources):
    """Audit named resource paths without treating presence as validation.

    resources maps exact resource IDs to paths or dictionaries with a path,
    version and sha256. Directories are only checked for nonempty contents.
    Version/hash values are caller declarations, not verified locks. This
    lightweight path audit never certifies a database or a complete workflow.
    """
    profile = get_reference_profile(name)
    if not isinstance(resources, dict):
        raise ValidationError("resources must be a named mapping")
    required = dict.fromkeys(profile["required_inputs"], "input")
    for stage in profile["stages"]:
        required.update(dict.fromkeys(stage["tools"], "tool"))
        required.update(dict.fromkeys(stage["resources"], "resource"))
    rows = []
    for key, kind in sorted(required.items()):
        entry = resources.get(key)
        entry = entry if isinstance(entry, dict) else {"path": entry}
        path = Path(entry["path"]).expanduser().resolve() if entry.get("path") else None
        exists = path is not None and path.exists()
        present = exists and (
            (path.is_file() and path.stat().st_size > 0)
            or (path.is_dir() and next(path.iterdir(), None) is not None)
        )
        if kind == "tool":
            present = bool(present and path.is_file() and os.access(path, os.X_OK))
        rows.append(
            {
                "id": key,
                "kind": kind,
                "path": str(path) if path else None,
                "state": "path_present_not_validated" if present else "missing_or_empty",
                "declared_version": entry.get("version"),
                "declared_sha256": entry.get("sha256"),
                "checksum_verified": False,
            }
        )
    return {
        "profile": name,
        "resources": rows,
        "missing": [r["id"] for r in rows if r["state"] == "missing_or_empty"],
        "path_audit_complete": True,
        "ready_for_scientific_execution": False,
        "complete_reference_validated": False,
        "remaining_gates": [
            "paired FASTQ integrity",
            "verified tool/database locks",
            "all stages executed on the same declared input scope",
            "native-output and truth validation",
            *profile.get("unresolved", []),
        ],
    }
