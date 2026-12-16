"""Reconciling antimicrobial-resistance calls from different tools.

Five ARG callers answer the same question in five incompatible formats.
ABRicate names the gene in ``GENE`` and the identity in ``%IDENTITY``;
AMRFinderPlus uses ``Gene symbol`` and ``% Identity to reference sequence``;
DeepARG uses ``#ARG`` and ``identity``; RGI uses ``Best_Hit_ARO`` and
``Best_Identities``. Counting genes across tools without reconciling that is
simply wrong.

:func:`harmonize_arg` maps each tool's report onto the hAMRonization common
schema in pure Python, so a project can combine ARG results with nothing
installed beyond ThetaVerse itself. Reports are read in with this package's
readers (:func:`~thetaverse.arg.read_arg_reports` and the
per-tool readers), and tables already harmonized by the external
``hamronize`` tool cover more callers; this is the portable subset.

What this deliberately does **not** do is normalise gene and drug *names* onto
an ontology. One tool's ``"beta-lactam"`` and another's ``"cephalosporin"``
describe overlapping things, and resolving that needs the CARD/ARO ontology
data, as applied by argNorm. Harmonizing the columns without saying so would
imply a comparability that is not there, so :func:`harmonize_arg` records the
raw drug-class string and leaves the ontology mapping to argNorm.
"""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData

__all__ = [
    "harmonize_arg",
    "arg_tdata",
    "arg_tool_agreement",
    "HARMONIZED_COLUMNS",
    "ARG_TOOLS",
]

_logger = get_logger(__name__)

#: The hAMRonization common schema, in the order columns are emitted.
HARMONIZED_COLUMNS: tuple[str, ...] = (
    "input_file_name",
    "gene_symbol",
    "gene_name",
    "reference_database_name",
    "reference_accession",
    "analysis_software_name",
    "sequence_identity",
    "coverage_percentage",
    "drug_class",
    "antimicrobial_agent",
    "resistance_mechanism",
    "input_sequence_id",
    "input_gene_start",
    "input_gene_stop",
    "strand_orientation",
)


class _ToolSchema:
    """How one tool's report maps onto the common schema.

    ``fields`` maps a harmonized column to the candidate source columns, tried
    in order. A harmonized column with no match becomes NA rather than an
    error: tools legitimately do not report everything, and dropping the whole
    record because a coverage column is absent would lose real calls.
    """

    __slots__ = ("name", "database", "fields")

    def __init__(self, name: str, database: str, fields: dict[str, tuple[str, ...]]):
        self.name = name
        self.database = database
        self.fields = fields


#: Per-tool column mappings. Spellings come from each tool's documented output.
ARG_TOOLS: dict[str, _ToolSchema] = {
    "abricate": _ToolSchema(
        "abricate",
        "abricate",
        {
            "gene_symbol": ("GENE", "gene"),
            "gene_name": ("PRODUCT", "product"),
            "reference_database_name": ("DATABASE", "database"),
            "reference_accession": ("ACCESSION", "accession"),
            "sequence_identity": ("%IDENTITY", "PERCENT_IDENTITY", "pident"),
            "coverage_percentage": ("%COVERAGE", "PERCENT_COVERAGE"),
            "drug_class": ("RESISTANCE", "resistance"),
            "input_sequence_id": ("SEQUENCE", "sequence"),
            "input_gene_start": ("START", "start"),
            "input_gene_stop": ("END", "end"),
            "strand_orientation": ("STRAND", "strand"),
            "input_file_name": ("FILE", "file"),
        },
    ),
    "amrfinderplus": _ToolSchema(
        "amrfinderplus",
        "ncbi",
        {
            "gene_symbol": ("Gene symbol", "Element symbol"),
            "gene_name": ("Sequence name", "Element name"),
            "reference_accession": (
                "Accession of closest sequence",
                "Closest reference accession",
            ),
            "sequence_identity": ("% Identity to reference sequence", "% Identity to reference"),
            "coverage_percentage": (
                "% Coverage of reference sequence",
                "% Coverage of reference",
            ),
            "drug_class": ("Class",),
            "antimicrobial_agent": ("Subclass",),
            "resistance_mechanism": ("Resistance mechanism", "Resistance Mechanism"),
            "input_sequence_id": ("Contig id", "Protein identifier"),
            "input_gene_start": ("Start",),
            "input_gene_stop": ("Stop",),
            "strand_orientation": ("Strand",),
        },
    ),
    "deeparg": _ToolSchema(
        "deeparg",
        "deeparg",
        {
            "gene_symbol": ("best-hit", "#ARG"),
            "gene_name": ("#ARG", "best-hit"),
            "drug_class": ("predicted_ARG-class", "predicted_ARG_class"),
            "sequence_identity": ("identity",),
            "input_sequence_id": ("read_id",),
            "input_gene_start": ("query-start",),
            "input_gene_stop": ("query-end",),
        },
    ),
    "rgi": _ToolSchema(
        "rgi",
        "card",
        {
            "gene_symbol": ("Best_Hit_ARO",),
            "gene_name": ("Best_Hit_ARO",),
            "reference_accession": ("ARO",),
            "sequence_identity": ("Best_Identities",),
            "coverage_percentage": ("Percentage Length of Reference Sequence",),
            "drug_class": ("Drug Class",),
            "resistance_mechanism": ("Resistance Mechanism",),
            "input_sequence_id": ("Contig", "ORF_ID"),
            "input_gene_start": ("Start",),
            "input_gene_stop": ("Stop",),
            "strand_orientation": ("Orientation",),
        },
    ),
}


def _match(frame: pd.DataFrame, candidates: Sequence[str]) -> str | None:
    """Return the first present column, matching case- and space-insensitively."""
    lookup = {str(c).strip().lower().replace(" ", "_"): str(c) for c in frame.columns}
    for candidate in candidates:
        key = candidate.strip().lower().replace(" ", "_")
        if key in lookup:
            return lookup[key]
    return None


def _read_report(source: str | os.PathLike[str] | pd.DataFrame, tool: str) -> pd.DataFrame:
    """Load one tool report, accepting a path or an in-memory frame."""
    if isinstance(source, pd.DataFrame):
        return source.copy()
    path = Path(source).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"{tool} report not found: {path}")
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, comment=None)
    except Exception as exc:
        raise ParserError(str(path), f"pandas could not read it: {exc}") from exc
    if frame.empty:
        _logger.info("%s: %s has a header but no hits", tool, path.name)
    return frame


def harmonize_arg(
    reports: Mapping[str, str | os.PathLike[str] | pd.DataFrame],
    *,
    sample: str | None = None,
    sample_column: str | None = None,
    drop_empty: bool = True,
    tool_versions: Mapping[str, str] | None = None,
    database_versions: Mapping[str, str] | None = None,
    include_evidence_columns: bool = False,
) -> pd.DataFrame:
    """Map several ARG tool reports onto one common schema.

    Parameters
    ----------
    reports
        Tool name to report, as a path or a DataFrame. Tool names must be keys
        of :data:`ARG_TOOLS`.
    sample
        Sample identifier written into ``input_file_name`` for every row. Use
        this when harmonizing one sample's reports.
    sample_column
        Column already holding the sample identifier, when the reports are
        already concatenated across samples. Takes precedence over ``sample``.
    drop_empty
        Skip a report with no rows rather than contributing nothing.

    Returns
    -------
    pandas.DataFrame
        One row per hit, with the columns of :data:`HARMONIZED_COLUMNS` plus
        ``analysis_software_name``. Numeric columns are coerced; anything a
        tool does not report is NA.

    Raises
    ------
    ValidationError
        If a tool name is unknown, or no report yields any usable row.

    Notes
    -----
    ``drug_class`` holds each tool's own vocabulary. Map those onto the ARO
    (e.g. with argNorm) before comparing classes across tools; see this
    module's docstring.

    Examples
    --------
    >>> import pandas as pd
    >>> abricate = pd.DataFrame({"GENE": ["blaTEM"], "%IDENTITY": ["99.5"],
    ...                          "DATABASE": ["ncbi"], "RESISTANCE": ["beta-lactam"]})
    >>> harmonized = harmonize_arg({"abricate": abricate}, sample="S1")
    >>> harmonized[["gene_symbol", "sequence_identity", "analysis_software_name"]]
      gene_symbol  sequence_identity analysis_software_name
    0      blaTEM               99.5               abricate
    """
    unknown = [t for t in reports if t not in ARG_TOOLS]
    if unknown:
        raise ValidationError(f"Unknown ARG tool(s) {unknown}. Available: {sorted(ARG_TOOLS)}")
    if not reports:
        raise ValidationError("No reports given; there is nothing to harmonize")

    collected: list[pd.DataFrame] = []
    native_reports = {}
    for tool, source in reports.items():
        schema = ARG_TOOLS[tool]
        raw = _read_report(source, tool)
        native_reports[tool] = raw.to_dict(orient="split")
        if raw.empty:
            if drop_empty:
                continue
            collected.append(pd.DataFrame(columns=list(HARMONIZED_COLUMNS)))
            continue

        harmonized = pd.DataFrame(index=raw.index)
        for column in HARMONIZED_COLUMNS:
            candidates = schema.fields.get(column)
            match = _match(raw, candidates) if candidates else None
            harmonized[column] = raw[match] if match is not None else pd.NA

        harmonized["analysis_software_name"] = schema.name
        if harmonized["reference_database_name"].isna().all():
            harmonized["reference_database_name"] = schema.database

        if sample_column is not None:
            found = _match(raw, (sample_column,))
            if found is None:
                raise ValidationError(
                    f"{tool}: no column {sample_column!r} in the report; "
                    f"available: {[str(c) for c in raw.columns]}"
                )
            harmonized["input_file_name"] = raw[found]
        elif sample is not None:
            harmonized["input_file_name"] = sample

        if tool == "amrfinderplus":
            for target, candidates in {
                "detection_method": ("Method",),
                "element_subtype": ("Element subtype",),
            }.items():
                match = _match(raw, candidates)
                harmonized[target] = raw[match] if match is not None else pd.NA
        collected.append(harmonized)

    if not collected:
        raise ValidationError(
            "Every report was empty, so there is nothing to harmonize. "
            "Pass drop_empty=False to get an empty table instead."
        )

    result = pd.concat(collected, axis=0, ignore_index=True)

    for column in (
        "sequence_identity",
        "coverage_percentage",
        "input_gene_start",
        "input_gene_stop",
    ):
        values = result[column]
        numeric = pd.to_numeric(values, errors="coerce")
        missing_marker = (
            values.astype(str).str.strip().str.lower().isin({"", ".", "-", "na", "n/a"})
        )
        invalid = values.notna() & ~missing_marker & numeric.isna()
        if (
            invalid.any()
            or np.isinf(numeric.to_numpy(dtype=float, na_value=np.nan)).any()
            or numeric.dropna().lt(0).any()
        ):
            raise ParserError("ARG reports", f"invalid numeric value in {column}")
        result[column] = numeric

    # DeepARG reports identity as a fraction in some versions; rescale only a
    # column that is unambiguously fractional, so a genuine 0-1 % identity is
    # not silently multiplied.
    identity = result["sequence_identity"]
    deeparg = result["analysis_software_name"] == "deeparg"
    fractional = deeparg & identity.notna() & (identity <= 1.0)
    if fractional.any():
        _logger.info(
            "harmonize_arg: rescaling %d DeepARG identity value(s) from a fraction to a percentage",
            int(fractional.sum()),
        )
        result.loc[fractional, "sequence_identity"] = identity[fractional] * 100.0

    ordered = [
        *HARMONIZED_COLUMNS,
        *[c for c in ("detection_method", "element_subtype") if c in result],
    ]
    result = result[[c for c in ordered if c in result.columns]]
    from ..core.spec import LossReport

    report = LossReport()
    versions = {}
    for tool in reports:
        versions[tool] = {
            "tool_version": (tool_versions or {}).get(tool),
            "database_version": (database_versions or {}).get(tool),
        }
        for field, value in versions[tool].items():
            if value is None:
                report.add(
                    field, "not supplied by native output or caller; not inferred", tool=tool
                )
    result.attrs["native_reports"] = native_reports
    result.attrs["detection_evidence"] = result.reindex(
        columns=["detection_method", "element_subtype"]
    ).to_dict(orient="records")
    if not include_evidence_columns:
        result = result.drop(columns=["detection_method", "element_subtype"], errors="ignore")
    result.attrs["versions"] = versions
    result.attrs["loss_report"] = report.to_dict()

    _logger.info(
        "harmonize_arg: %d hit(s) from %d tool(s): %s",
        len(result),
        result["analysis_software_name"].nunique(),
        ", ".join(sorted(result["analysis_software_name"].unique())),
    )
    return result


def arg_tdata(
    harmonized: pd.DataFrame,
    *,
    level: str = "gene_symbol",
    samples: Sequence[str] | None = None,
    tools: Sequence[str] | None = None,
    min_identity: float | None = None,
    min_coverage: float | None = None,
    assay_type: str = "arg",
    name: str | None = None,
) -> ThetaData:
    """Build a samples-by-ARG tdata from a harmonized table.

    Parameters
    ----------
    harmonized
        Output of :func:`harmonize_arg`.
    level
        Feature axis: ``"gene_symbol"`` (default), ``"drug_class"`` or
        ``"resistance_mechanism"``.
    samples
        Full sample list, so a searched-but-empty sample becomes an all-zero
        row rather than being absent.
    tools
        Restrict to these tools. Without it every tool contributes, so a gene
        found by three tools counts three times — use
        :func:`arg_tool_agreement` when you want consensus instead.
    min_identity, min_coverage
        Drop hits below these thresholds before counting. A hit whose value is
        missing is also dropped, since an unknown cannot be shown to meet a
        threshold — so ``min_coverage`` removes every DeepARG hit, which
        reports no coverage at all. The count of dropped hits is logged.
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`.
    name
        Assay label.

    Returns
    -------
    ThetaData
        ``assay_type="arg"``, with the contributing tools and the reference
        database recorded in ``var``.

    Raises
    ------
    ValidationError
        If ``level`` is unknown or nothing survives filtering.
    """
    if level not in {"gene_symbol", "drug_class", "resistance_mechanism"}:
        raise ValidationError(
            f"level must be 'gene_symbol', 'drug_class' or 'resistance_mechanism', got {level!r}"
        )
    if "input_file_name" not in harmonized.columns:
        raise ValidationError(
            "The harmonized table has no 'input_file_name' column, so hits cannot be "
            "assigned to samples. Pass sample= or sample_column= to harmonize_arg."
        )

    work = harmonized.copy()
    if tools is not None:
        work = work[work["analysis_software_name"].isin(list(tools))]
    for threshold, column in (
        (min_identity, "sequence_identity"),
        (min_coverage, "coverage_percentage"),
    ):
        if threshold is None:
            continue
        unreported = work[column].isna()
        if unreported.any():
            lost = sorted(work.loc[unreported, "analysis_software_name"].unique())
            _logger.info(
                "arg_tdata: %d hit(s) report no %s and are dropped by the threshold (affects: %s)",
                int(unreported.sum()),
                column,
                ", ".join(lost),
            )
        work = work[work[column].fillna(-np.inf) >= threshold]

    work = work[work[level].notna()]
    if work.empty:
        raise ValidationError(
            "No hits survive the filters, so no tdata can be built "
            f"(level={level!r}, min_identity={min_identity}, min_coverage={min_coverage})"
        )

    from ..io._shared import long_to_tdata

    tdata = long_to_tdata(
        work,
        sample_col="input_file_name",
        feature_col=level,
        assay_type=assay_type,
        name=name or f"ARG by {level}",
        var_columns=["reference_database_name", "resistance_mechanism", "drug_class"],
        samples=samples,
    )
    # Which tools called each feature is the provenance a reader needs to judge
    # a hit, so attach it explicitly rather than relying on the constant-value
    # rule that would drop it whenever tools disagree.
    by_feature = work.groupby(level)["analysis_software_name"]
    tdata.var["called_by"] = by_feature.apply(lambda s: ",".join(sorted(set(s)))).reindex(
        tdata.var_names
    )
    tdata.var["n_tools"] = by_feature.nunique().reindex(tdata.var_names).fillna(0).astype(int)

    tdata.record(
        "tl.arg_tdata",
        level=level,
        tools=sorted(work["analysis_software_name"].unique()),
        min_identity=min_identity,
        min_coverage=min_coverage,
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} feature(s)",
    )
    return tdata


def arg_tool_agreement(harmonized: pd.DataFrame, *, level: str = "gene_symbol") -> pd.DataFrame:
    """Summarise how far the ARG tools agree.

    Tools disagree by design — DeepARG finds remote homologues alignment
    misses, AMRFinderPlus finds point mutations the others cannot — so a gene
    called by one tool is not automatically a false positive. This table makes
    the disagreement visible so it can be judged rather than averaged away.

    Parameters
    ----------
    harmonized
        Output of :func:`harmonize_arg`.
    level
        Feature axis to summarise.

    Returns
    -------
    pandas.DataFrame
        Indexed by feature, sorted by descending tool count, with ``n_tools``,
        ``tools`` (comma-separated), ``n_hits``, ``n_samples`` and
        ``mean_identity``.

    Examples
    --------
    >>> agreement = arg_tool_agreement(harmonized)        # doctest: +SKIP
    >>> agreement[agreement["n_tools"] == 1]              # doctest: +SKIP
    """
    if level not in harmonized.columns:
        raise ValidationError(
            f"No column {level!r} in the harmonized table. "
            f"Available: {[str(c) for c in harmonized.columns]}"
        )

    work = harmonized[harmonized[level].notna()]
    if work.empty:
        return pd.DataFrame(columns=["n_tools", "tools", "n_hits", "n_samples", "mean_identity"])

    grouped = work.groupby(level)
    summary = pd.DataFrame(
        {
            "n_tools": grouped["analysis_software_name"].nunique(),
            "tools": grouped["analysis_software_name"].apply(lambda s: ",".join(sorted(set(s)))),
            "n_hits": grouped.size(),
            "n_samples": grouped["input_file_name"].nunique()
            if "input_file_name" in work.columns
            else np.nan,
            "mean_identity": grouped["sequence_identity"].mean(),
        }
    )
    summary.index.name = level
    return summary.sort_values(["n_tools", "n_hits"], ascending=False)
