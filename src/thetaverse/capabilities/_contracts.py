"""Executable capability contracts for the MAG-first evidence path.

The contracts describe what a capability consumes, produces and requires. They
are metadata, not proof that a real tool ran. ``check_capability_contract``
enforces the small set of contracts with an executable validation boundary;
all other contracts remain explicitly declared-only.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from os import PathLike
from pathlib import Path, PurePosixPath
from typing import Any

__all__ = [
    "CapabilityContract",
    "MAG_CONTRACTS",
    "capability_contracts",
    "check_capability_contract",
    "get_capability_contract",
]

_ENFORCED_CONTRACT_IDS = frozenset({"mag.validate_inputs", "mag.qc", "mag.relations", "mag.bundle"})
_SHA256_RE = re.compile(r"[0-9a-fA-F]{64}")
_PLACEHOLDER_LICENSES = frozenset(
    {
        "",
        "missing",
        "n/a",
        "na",
        "no-license",
        "no_license",
        "none",
        "not provided",
        "not_provided",
        "not specified",
        "not_specified",
        "null",
        "placeholder",
        "replace me",
        "replace-me",
        "replace_me",
        "tbd",
        "todo",
        "unlicensed",
        "unknown",
        "unspecified",
    }
)


@dataclass(frozen=True, slots=True)
class CapabilityContract:
    """One versioned capability contract with explicit evidence boundaries."""

    id: str
    version: str
    kind: str
    entrypoint: str
    input_state: tuple[str, ...]
    output_state: tuple[str, ...]
    required_tools: tuple[str, ...]
    required_databases: tuple[str, ...]
    side_effects: tuple[str, ...]
    failure_modes: tuple[str, ...]
    maturity: str
    implementation_status: str
    reference_profile_support: bool
    evidence_boundary: str

    @property
    def enforcement_status(self) -> str:
        """Whether this contract has an executable checker or metadata only."""
        return "enforced" if self.id in _ENFORCED_CONTRACT_IDS else "declared_only"

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "version": self.version,
            "kind": self.kind,
            "entrypoint": self.entrypoint,
            "input_state": list(self.input_state),
            "output_state": list(self.output_state),
            "required_tools": list(self.required_tools),
            "required_databases": list(self.required_databases),
            "side_effects": list(self.side_effects),
            "failure_modes": list(self.failure_modes),
            "maturity": self.maturity,
            "implementation_status": self.implementation_status,
            "reference_profile_support": self.reference_profile_support,
            "evidence_boundary": self.evidence_boundary,
            "enforcement_status": self.enforcement_status,
        }


MAG_CONTRACTS: tuple[CapabilityContract, ...] = (
    CapabilityContract(
        id="mag.validate_inputs",
        version="0.1.0",
        kind="validation",
        entrypoint="thetaverse.workflow.validate_paired_manifest",
        input_state=("paired_reads", "sample_metadata", "data_license"),
        output_state=("validated_manifest", "input_sha256"),
        required_tools=(),
        required_databases=(),
        side_effects=("writes_validation_report",),
        failure_modes=("invalid_input", "missing_license", "pair_mismatch", "checksum_mismatch"),
        maturity="L1",
        implementation_status="implemented",
        reference_profile_support=True,
        evidence_boundary="Validates declared files and pairing; does not establish sequencing quality.",
    ),
    CapabilityContract(
        id="mag.assemble",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.MegahitRunner",
        input_state=("validated_manifest", "host_removed_reads"),
        output_state=("contigs_fasta", "assembly_logs"),
        required_tools=("megahit",),
        required_databases=(),
        side_effects=("writes_assembly_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "invalid_fasta", "timeout"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="Command construction and output validation are not assembly accuracy evidence.",
    ),
    CapabilityContract(
        id="mag.map_depth",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.Bowtie2Runner",
        input_state=("contigs_fasta", "validated_manifest"),
        output_state=("alignment_bam", "contig_depth_table"),
        required_tools=("bowtie2", "bowtie2-build", "samtools", "jgi_summarize_bam_contig_depths"),
        required_databases=(),
        side_effects=("writes_alignment_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "missing_depth_table", "timeout"),
        maturity="L1",
        implementation_status="component_adapters",
        reference_profile_support=True,
        evidence_boundary="Mapping and depth helpers are required for depth-based MetaBAT2 binning.",
    ),
    CapabilityContract(
        id="mag.bin",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.MetabatRunner",
        input_state=("contigs_fasta", "contig_depth_table"),
        output_state=("bin_fasta_collection", "contig_bin_map"),
        required_tools=("metabat2", "jgi_summarize_bam_contig_depths"),
        required_databases=(),
        side_effects=("writes_bin_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "invalid_membership", "timeout"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="Bin existence is not genome recovery quality or biological validity.",
    ),
    CapabilityContract(
        id="mag.qc",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.Checkm2Runner",
        input_state=("bin_fasta_collection",),
        output_state=("checkm2_quality", "gunc_report", "mimag_missingness"),
        required_tools=("checkm2", "gunc"),
        required_databases=("checkm2_db", "gunc_db"),
        side_effects=("writes_qc_directory",),
        failure_modes=("tool_unavailable", "database_invalid", "nonzero_exit", "invalid_table"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="Quality scores and missing markers do not establish complete MIMAG certification.",
    ),
    CapabilityContract(
        id="mag.dereplicate",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.DrepRunner",
        input_state=("bin_fasta_collection", "quality_table"),
        output_state=("representative_catalog", "dereplication_report"),
        required_tools=("drep",),
        required_databases=(),
        side_effects=("writes_dereplication_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "invalid_catalog", "timeout"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=False,
        evidence_boundary="Reference B does not implement this stage; P1a declares it separately.",
    ),
    CapabilityContract(
        id="mag.abundance",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.CovermRunner",
        input_state=("representative_catalog", "validated_manifest"),
        output_state=("sample_by_mag_tpm", "coverage_metric"),
        required_tools=("coverm",),
        required_databases=(),
        side_effects=("writes_abundance_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "unit_mismatch", "axis_mismatch"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=False,
        evidence_boundary="Reference B does not implement this stage; TPM is not absolute community abundance.",
    ),
    CapabilityContract(
        id="mag.taxonomy",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.GtdbtkRunner",
        input_state=("representative_catalog", "quality_table"),
        output_state=("mag_taxonomy", "classification_metadata"),
        required_tools=("gtdbtk",),
        required_databases=("gtdb_db",),
        side_effects=("writes_taxonomy_directory",),
        failure_modes=("tool_unavailable", "database_invalid", "nonzero_exit", "invalid_lineage"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="MAG taxonomy is presence/absence by genome, not sample-level abundance.",
    ),
    CapabilityContract(
        id="mag.genes",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.ProdigalRunner",
        input_state=("representative_catalog",),
        output_state=("gene_map", "proteins_fasta"),
        required_tools=("prodigal",),
        required_databases=(),
        side_effects=("writes_gene_directory",),
        failure_modes=("tool_unavailable", "nonzero_exit", "coordinate_mismatch", "invalid_fasta"),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="Gene calls are predictions; coordinate and identifier integrity are software contracts.",
    ),
    CapabilityContract(
        id="mag.annotation",
        version="0.1.0",
        kind="tool",
        entrypoint="thetaverse.external.DbcanRunner",
        input_state=("proteins_fasta", "annotation_database"),
        output_state=("domain_hits", "annotation_context"),
        required_tools=("hmmsearch", "run_dbcan"),
        required_databases=("dbcan_db",),
        side_effects=("writes_annotation_directory",),
        failure_modes=(
            "tool_unavailable",
            "database_invalid",
            "nonzero_exit",
            "invalid_domain_table",
        ),
        maturity="L1",
        implementation_status="adapter_only",
        reference_profile_support=True,
        evidence_boundary="CAZyme annotation is not enzyme activity or substrate measurement.",
    ),
    CapabilityContract(
        id="mag.relations",
        version="0.1.0",
        kind="transform",
        entrypoint="thetaverse.integrate.build_project",
        input_state=("sample_metadata", "contigs", "genes", "membership", "annotation_context"),
        output_state=("relational_project", "loss_report"),
        required_tools=(),
        required_databases=(),
        side_effects=("constructs_in_memory_project",),
        failure_modes=(
            "invalid_input",
            "dangling_reference",
            "coordinate_mismatch",
            "context_missing",
        ),
        maturity="L2",
        implementation_status="implemented",
        reference_profile_support=True,
        evidence_boundary="Typed relations preserve declarations; they do not infer host, mobility or activity.",
    ),
    CapabilityContract(
        id="mag.bundle",
        version="0.1.0",
        kind="persistence",
        entrypoint="thetaverse.io.write_project_bundle",
        input_state=("relational_project", "registered_artifacts"),
        output_state=("project_bundle", "artifact_integrity", "local_provenance_sidecar"),
        required_tools=(),
        required_databases=(),
        side_effects=("writes_bundle_directory",),
        failure_modes=(
            "persistence_failed",
            "integrity_mismatch",
            "missing_payload",
            "schema_mismatch",
        ),
        maturity="L2",
        implementation_status="implemented",
        reference_profile_support=True,
        evidence_boundary="A reloadable bundle is not executable replay or a certified Workflow Run RO-Crate.",
    ),
)


def capability_contracts() -> list[dict[str, Any]]:
    """Return detached JSON-serializable capability contracts."""
    return [contract.as_dict() for contract in MAG_CONTRACTS]


def get_capability_contract(contract_id: str) -> dict[str, Any]:
    """Return one contract by canonical ID."""
    for contract in MAG_CONTRACTS:
        if contract.id == contract_id:
            return contract.as_dict()
    raise KeyError(f"unknown capability contract: {contract_id}")


def _sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _check_validate_inputs(state: Mapping[str, Any]) -> list[str]:
    errors: list[str] = []
    inputs = state.get("inputs")
    if inputs is None:
        errors.append("inputs_missing")
    elif not isinstance(inputs, Sequence) or isinstance(inputs, (str, bytes, bytearray)):
        errors.append("inputs_invalid")
    else:
        if not inputs:
            errors.append("inputs_empty")
        if len(inputs) != 2:
            errors.append("inputs_count_invalid")

        roles: set[str] = set()
        resolved_paths: list[tuple[int, Path]] = []
        actual_hashes: list[str] = []
        for index, record in enumerate(inputs):
            if not isinstance(record, Mapping):
                errors.append(f"input_record_invalid:{index}")
                continue

            path = record.get("path")
            resolved: Path | None = None
            actual_size: int | None = None
            if not isinstance(path, (str, PathLike)) or not str(path).strip():
                errors.append(f"input_path_invalid:{index}")
            else:
                try:
                    resolved = Path(path).expanduser().resolve(strict=False)
                except (OSError, RuntimeError, TypeError, ValueError) as exc:
                    errors.append(f"input_path_invalid:{index}:{type(exc).__name__}")
                else:
                    resolved_paths.append((index, resolved))
                    try:
                        if not resolved.exists():
                            errors.append(f"input_file_missing:{index}")
                        elif not resolved.is_file():
                            errors.append(f"input_not_regular_file:{index}")
                        else:
                            actual_size = resolved.stat().st_size
                            if actual_size == 0:
                                errors.append(f"input_file_empty:{index}")
                    except OSError as exc:
                        errors.append(f"input_read_failed:{index}:{type(exc).__name__}")

            digest = record.get("sha256")
            digest_valid = isinstance(digest, str) and _SHA256_RE.fullmatch(digest.strip())
            if not digest_valid:
                errors.append(f"input_sha256_invalid:{index}")
            if resolved is not None and resolved.is_file():
                try:
                    actual_digest = _sha256_file(resolved)
                except OSError as exc:
                    errors.append(f"input_read_failed:{index}:{type(exc).__name__}")
                else:
                    actual_hashes.append(actual_digest)
                    if (
                        digest_valid
                        and isinstance(digest, str)
                        and actual_digest != digest.strip().lower()
                    ):
                        errors.append(f"input_sha256_mismatch:{index}")

            invalid_size = False
            mismatched_size = False
            for size_key in ("size_bytes", "bytes", "size"):
                if size_key not in record:
                    continue
                declared_size = record[size_key]
                if (
                    isinstance(declared_size, bool)
                    or not isinstance(declared_size, int)
                    or declared_size < 0
                ):
                    invalid_size = True
                elif actual_size is not None and declared_size != actual_size:
                    mismatched_size = True
            if invalid_size:
                errors.append(f"input_size_invalid:{index}")
            if mismatched_size:
                errors.append(f"input_size_mismatch:{index}")

            role = record.get("role")
            if not isinstance(role, str) or role.strip().upper() not in {"R1", "R2"}:
                errors.append(f"input_role_invalid:{index}")
            else:
                normalized_role = role.strip().upper()
                if normalized_role in roles:
                    errors.append(f"input_role_duplicate:{normalized_role}")
                roles.add(normalized_role)

        seen_paths: set[Path] = set()
        for index, resolved in resolved_paths:
            if resolved in seen_paths:
                errors.append(f"input_path_duplicate:{index}")
            seen_paths.add(resolved)
        if len(set(actual_hashes)) < len(actual_hashes):
            errors.append("at_least_two_distinct_input_sha256_required")
        if roles != {"R1", "R2"}:
            errors.append("r1_r2_roles_required")

    if "data_license" not in state:
        errors.append("data_license_missing")
    else:
        license_value = state["data_license"]
        if (
            not isinstance(license_value, str)
            or license_value.strip().lower() in _PLACEHOLDER_LICENSES
        ):
            errors.append("data_license_placeholder")
    if state.get("pairing_valid") is not True:
        errors.append("pairing_valid_required")
    if state.get("input_hashes_valid") is not True:
        errors.append("input_hashes_valid_required")

    pairing_report = state.get("pairing_report")
    if pairing_report is None:
        errors.append("pairing_report_missing")
    elif not isinstance(pairing_report, Mapping):
        errors.append("pairing_report_invalid")
    else:
        if pairing_report.get("method") not in {"full_fastq_records", "fastq_header_ids"}:
            errors.append("pairing_report_method_invalid")
        if pairing_report.get("full_pairing_checked") is not True:
            errors.append("pairing_report_full_pairing_checked_required")
        record_count = pairing_report.get("record_count")
        if isinstance(record_count, bool) or not isinstance(record_count, int) or record_count <= 0:
            errors.append("pairing_report_record_count_invalid")
        if pairing_report.get("pairing_valid") is not True:
            errors.append("pairing_report_pairing_valid_required")
    return errors


def _check_qc(state: Mapping[str, Any]) -> list[str]:
    import numpy as np
    import pandas as pd

    quality_table = state.get("quality_table")
    if quality_table is None:
        return ["quality_table_missing"]
    try:
        frame = (
            quality_table
            if isinstance(quality_table, pd.DataFrame)
            else pd.DataFrame(quality_table)
        )
    except (TypeError, ValueError):
        return ["quality_table_invalid"]
    if frame.empty:
        return ["quality_table_empty"]
    if frame.columns.has_duplicates:
        return ["quality_table_invalid"]

    errors: list[str] = []
    genome_column = next((name for name in ("genome", "genome_id") if name in frame.columns), None)
    if genome_column is None:
        errors.append("genome_id_missing")
    for column in ("completeness", "contamination"):
        if column not in frame.columns:
            errors.append(f"{column}_missing")

    if genome_column is not None:
        genome_ids = []
        for value in frame[genome_column]:
            genome_id = value.strip() if isinstance(value, str) else ""
            if not genome_id:
                errors.append("genome_id_invalid")
            genome_ids.append(genome_id or None)
        present_ids = [value for value in genome_ids if value is not None]
        if len(present_ids) != len(set(present_ids)):
            errors.append("genome_id_duplicate")

    for column in ("completeness", "contamination"):
        if column not in frame.columns:
            continue
        try:
            numeric = pd.to_numeric(frame[column], errors="coerce")
            boolean_values = frame[column].map(lambda value: isinstance(value, (bool, np.bool_)))
            valid = numeric.notna() & numeric.between(0, 100) & ~boolean_values
        except (TypeError, ValueError, OverflowError):
            errors.append(f"{column}_invalid")
            continue
        if not valid.all():
            errors.append(f"{column}_invalid")

    # Completeness/contamination alone are not MIMAG marker evidence. The
    # caller must explicitly attest marker completeness or decide how to gate
    # this warning-level token; this checker never invents a pass.
    if state.get("marker_evidence_complete") is not True:
        errors.append("mimag_evidence_incomplete")
    return errors


def _issue_text(issue: Any) -> str:
    if isinstance(issue, Mapping):
        return ": ".join(
            str(issue[key])
            for key in ("field", "reason", "code", "message")
            if issue.get(key) is not None
        )
    return str(issue)


def _issue_is_dangling(issue: Any) -> bool:
    if isinstance(issue, Mapping):
        return any("dangling" in str(value).lower() for value in issue.values())
    return "dangling" in str(issue).lower()


def _append_issue(errors: list[str], prefix: str, issue: Any) -> None:
    text = _issue_text(issue)
    token = f"{prefix}:{text}" if text else prefix
    if token not in errors:
        errors.append(token)


def _issue_sequence(value: Any, errors: list[str], report_label: str) -> list[Any]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        errors.append(report_label)
        return []
    return list(value)


def _check_relations(state: Mapping[str, Any]) -> list[str]:
    project = state.get("project")
    if project is None:
        return ["project_missing"]
    validate_semantics = getattr(project, "validate_semantics", None)
    if not callable(validate_semantics):
        return ["project_invalid"]
    try:
        report = validate_semantics(strict=False)
    except Exception as exc:
        detail = " ".join(str(exc).split())
        return [f"project_semantics_invalid:{type(exc).__name__}:{detail}"]

    errors: list[str] = []
    if isinstance(report, Mapping):
        blocking_value = report.get("blocking_issues", [])
        issues_value = report.get("issues", [])
    elif hasattr(report, "blocking_issues") or hasattr(report, "issues"):
        blocking_value = getattr(report, "blocking_issues", [])
        issues_value = getattr(report, "issues", [])
    else:
        return ["project_semantics_report_invalid"]

    blocking = _issue_sequence(blocking_value, errors, "project_semantics_report_invalid")
    issues = _issue_sequence(issues_value, errors, "project_semantics_report_invalid")
    for issue in blocking:
        _append_issue(errors, "loss_report_blocking", issue)
        if _issue_is_dangling(issue):
            _append_issue(errors, "dangling_reference", issue)
    for issue in issues:
        if _issue_is_dangling(issue):
            _append_issue(errors, "dangling_reference", issue)

    loss_report = getattr(project, "loss_report", None)
    if loss_report is not None:
        loss_blocking_value = getattr(loss_report, "blocking_issues", None)
        loss_issues_value = getattr(loss_report, "issues", None)
        if loss_blocking_value is None and loss_issues_value is None:
            errors.append("project_loss_report_invalid")
        else:
            loss_blocking = _issue_sequence(
                loss_blocking_value if loss_blocking_value is not None else [],
                errors,
                "project_loss_report_invalid",
            )
            loss_issues = _issue_sequence(
                loss_issues_value if loss_issues_value is not None else [],
                errors,
                "project_loss_report_invalid",
            )
            for issue in loss_blocking:
                _append_issue(errors, "loss_report_blocking", issue)
                if _issue_is_dangling(issue):
                    _append_issue(errors, "dangling_reference", issue)
            for issue in loss_issues:
                if _issue_is_dangling(issue):
                    _append_issue(errors, "dangling_reference", issue)
    return errors


def _safe_artifact_payload_path(value: Any) -> str | None:
    if not isinstance(value, str) or not value or "\\" in value or "\x00" in value:
        return None
    parts = value.split("/")
    if (
        len(parts) < 2
        or parts[0] != "artifacts"
        or any(part in {"", ".", ".."} or ":" in part for part in parts)
    ):
        return None
    path = PurePosixPath(value)
    if path.is_absolute():
        return None
    return value


def _artifact_payload_target(root: Path, relative: str) -> Path | None:
    target = root
    for part in relative.split("/"):
        target = target / part
        try:
            if target.is_symlink():
                return None
        except OSError:
            return None
    try:
        if not target.resolve(strict=False).is_relative_to(
            root.resolve(strict=False) / "artifacts"
        ):
            return None
    except (OSError, RuntimeError, ValueError):
        return None
    return target


def _check_required_bundle_files(
    required_files: Any,
    root: Path,
    payloads: Mapping[str, Any],
    safe_payloads: Mapping[str, str],
    errors: list[str],
) -> None:
    if isinstance(required_files, Mapping) or (
        isinstance(required_files, Sequence)
        and not isinstance(required_files, (str, bytes, bytearray))
    ):
        required_items = list(required_files)
    else:
        errors.append("required_files_invalid")
        return

    for required in required_items:
        if not isinstance(required, str) or not required.strip():
            errors.append("required_files_invalid")
            continue
        name = required.strip()
        relative = safe_payloads.get(name)
        if relative is None and name not in payloads:
            relative = _safe_artifact_payload_path(name)
        if relative is None:
            errors.append(f"required_file_missing:{name}")
            continue
        target = _artifact_payload_target(root, relative)
        if target is None:
            errors.append(f"required_file_invalid:{name}")
        elif not target.exists():
            errors.append(f"required_file_missing:{name}")
        elif not target.is_file():
            errors.append(f"required_file_not_regular:{name}")


def _check_bundle(state: Mapping[str, Any]) -> list[str]:
    if state.get("self_contained") is not True:
        return ["bundle_not_self_contained"]
    raw_path = state.get("bundle_path")
    if not isinstance(raw_path, (str, PathLike)) or not str(raw_path).strip():
        return ["bundle_path_missing"]
    root = Path(raw_path).expanduser()
    if not root.is_dir():
        return ["bundle_path_missing_or_not_directory"]

    try:
        manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, TypeError, ValueError) as exc:
        return [f"bundle_manifest_invalid:{type(exc).__name__}:{exc}"]
    if not isinstance(manifest, Mapping):
        return ["bundle_manifest_invalid"]
    if manifest.get("bundle_mode") != "self-contained":
        return ["bundle_not_self_contained"]

    payloads = manifest.get("artifact_payloads")
    if not isinstance(payloads, Mapping):
        return ["artifact_payloads_invalid"]
    integrity = manifest.get("artifact_payload_integrity")
    errors: list[str] = []
    if not isinstance(integrity, Mapping):
        errors.append("artifact_payload_integrity_missing")
        integrity = {}
    assert isinstance(integrity, Mapping)

    safe_payloads: dict[str, str] = {}
    seen_paths: set[str] = set()
    for name, relative in payloads.items():
        descriptor = integrity.get(name)
        descriptor_missing = not isinstance(descriptor, Mapping)
        if descriptor_missing:
            errors.append(f"artifact_payload_integrity_missing:{name}")
            descriptor = {}
        assert isinstance(descriptor, Mapping)
        digest_value = descriptor.get("sha256")
        size_value = descriptor.get("size_bytes")
        digest_valid = isinstance(digest_value, str) and _SHA256_RE.fullmatch(digest_value)
        size_valid = (
            not isinstance(size_value, bool) and isinstance(size_value, int) and size_value >= 0
        )
        if not descriptor_missing and (
            not digest_valid
            or not size_valid
            or descriptor.get("integrity_algorithm") not in {None, "sha256"}
            or descriptor.get("integrity_scope") not in {None, "file"}
        ):
            errors.append(f"artifact_payload_integrity_invalid:{name}")

        safe_relative = _safe_artifact_payload_path(relative)
        if safe_relative is None:
            errors.append(f"artifact_payload_path_invalid:{name}")
            continue
        if safe_relative in seen_paths:
            errors.append(f"artifact_payload_path_duplicate:{name}")
        seen_paths.add(safe_relative)
        safe_payloads[name] = safe_relative
        target = _artifact_payload_target(root, safe_relative)
        if target is None:
            errors.append(f"artifact_payload_path_invalid:{name}")
            continue
        if not target.exists():
            errors.append(f"artifact_payload_missing:{name}")
            continue
        if not target.is_file():
            errors.append(f"artifact_payload_not_regular_file:{name}")
            continue
        try:
            actual_size = target.stat().st_size
            actual_digest = _sha256_file(target)
        except OSError as exc:
            errors.append(f"artifact_payload_read_failed:{name}:{type(exc).__name__}")
            continue
        if size_valid and size_value != actual_size:
            errors.append(f"artifact_payload_size_mismatch:{name}")
        if digest_valid and isinstance(digest_value, str) and digest_value.lower() != actual_digest:
            errors.append(f"artifact_payload_sha256_mismatch:{name}")

    _check_required_bundle_files(
        state.get("required_files", manifest.get("required_files", [])),
        root,
        payloads,
        safe_payloads,
        errors,
    )

    try:
        from ..io import read_project_bundle

        read_project_bundle(root)
    except Exception as exc:
        detail = " ".join(str(exc).split())
        errors.append(f"bundle_read_failed:{type(exc).__name__}:{detail}")
    return errors


def check_capability_contract(contract_id: str, state: Mapping[str, Any]) -> list[str]:
    """Return explicit contract errors, or an empty list when enforced checks pass.

    ``mag.qc`` returns ``mimag_evidence_incomplete`` when marker evidence is not
    explicitly complete. That token is a warning/evidence gap for the caller to
    gate, not a claim that quality thresholds failed. Contracts without an
    executable checker always return ``contract_not_enforced_declared_only``.
    """
    if contract_id == "mag.validate_inputs":
        checker = _check_validate_inputs
    elif contract_id == "mag.qc":
        checker = _check_qc
    elif contract_id == "mag.relations":
        checker = _check_relations
    elif contract_id == "mag.bundle":
        checker = _check_bundle
    else:
        return ["contract_not_enforced_declared_only"]
    if not isinstance(state, Mapping):
        return ["state_invalid"]
    return checker(state)
