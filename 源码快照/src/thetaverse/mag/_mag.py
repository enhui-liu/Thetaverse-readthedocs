"""MAG quality gates, contig tagging, and ANI hit screening.

Algorithms match the traditional Anammox ``Pipeline/script/filter_mags.py``
and related helpers so ThetaVerse and the gold pipeline stay numerically
aligned.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError

__all__ = [
    "assign_shared_unique_genomes",
    "filter_mags_by_quality",
    "parse_bin_stats_ext",
    "quality_score",
    "screen_ani_hits",
    "summarize_mag_quality",
    "summarize_mimag_quality",
    "tag_contig_ids",
]


def quality_score(completeness: float, contamination: float) -> float:
    """CheckM-style quality: ``completeness - 5 * contamination``."""
    return float(completeness) - 5.0 * float(contamination)


def _pick_col(frame: pd.DataFrame, preferred: str | None, candidates: Sequence[str]) -> str:
    if preferred and preferred in frame.columns:
        return preferred
    lower = {str(c).lower(): c for c in frame.columns}
    for name in candidates:
        if name in frame.columns:
            return name
        if name.lower() in lower:
            return lower[name.lower()]
    raise KeyError(f"none of {list(candidates)} in columns {list(frame.columns)}")


def _quality_column(
    frame: pd.DataFrame,
    preferred: str | None,
    candidates: Sequence[str],
    *,
    label: str,
    required: bool = True,
) -> str | None:
    """Resolve one quality column with an explicit, user-facing failure."""
    if preferred is not None:
        if preferred not in frame.columns:
            raise ValidationError(f"MAG quality table is missing column {preferred!r} for {label}")
        return preferred
    try:
        return _pick_col(frame, None, candidates)
    except KeyError as exc:
        if not required:
            return None
        raise ValidationError(f"MAG quality table is missing a {label} column") from exc


def summarize_mag_quality(
    quality: pd.DataFrame | str | Path,
    *,
    genome_col: str | None = None,
    completeness_col: str | None = None,
    contamination_col: str | None = None,
    genome_size_col: str | None = None,
    high_completeness: float = 90.0,
    high_contamination: float = 5.0,
    medium_completeness: float = 50.0,
    medium_contamination: float = 10.0,
) -> pd.DataFrame:
    """Normalize and screen MAG completeness/contamination evidence.

    The returned table has the stable columns ``genome``, ``completeness``,
    ``contamination``, ``genome_size``, ``quality_score``, ``quality_tier``
    and ``passes_high_screen``.  Tiers are deliberately named
    ``high-screen`` / ``medium-screen`` / ``low-screen``: completeness and
    contamination alone do **not** establish the full MIMAG high-quality
    standard, which also considers rRNA/tRNA and other evidence.

    Parameters
    ----------
    quality
        A CheckM/CheckM2-style DataFrame or a path accepted by
        :func:`thetaverse.mag.read_mag_quality`.
    high_completeness, high_contamination
        Marker-based high-screen thresholds. Defaults are 90 and 5 percent.
    medium_completeness, medium_contamination
        Marker-based medium-screen thresholds. Defaults are 50 and 10 percent.
    """
    if isinstance(quality, pd.DataFrame):
        source = quality.copy()
    else:
        from ._mags import read_mag_quality

        source = read_mag_quality(quality)
    if source.empty:
        raise ValidationError("MAG quality table cannot be empty")

    thresholds = {
        "high_completeness": float(high_completeness),
        "high_contamination": float(high_contamination),
        "medium_completeness": float(medium_completeness),
        "medium_contamination": float(medium_contamination),
    }
    if not all(np.isfinite(value) and 0 <= value <= 100 for value in thresholds.values()):
        raise ValidationError("MAG quality thresholds must be finite percentages in [0, 100]")
    if thresholds["high_completeness"] < thresholds["medium_completeness"]:
        raise ValidationError("high_completeness must be at least medium_completeness")
    if thresholds["high_contamination"] > thresholds["medium_contamination"]:
        raise ValidationError("high_contamination must not exceed medium_contamination")

    genome_name = _quality_column(
        source,
        genome_col,
        ("genome", "Genome", "Name", "name", "Bin Id", "bin", "mag", "user_genome"),
        label="genome",
    )
    completeness_name = _quality_column(
        source,
        completeness_col,
        ("completeness", "Completeness", "comp"),
        label="completeness",
    )
    contamination_name = _quality_column(
        source,
        contamination_col,
        ("contamination", "Contamination", "cont"),
        label="contamination",
    )
    size_name = _quality_column(
        source,
        genome_size_col,
        ("genome_size", "Genome size", "Genome_Size", "size", "Size"),
        label="genome size",
        required=False,
    )
    assert genome_name is not None
    assert completeness_name is not None
    assert contamination_name is not None

    genomes = source[genome_name].astype(str).str.strip()
    if genomes.eq("").any():
        raise ValidationError("MAG genome identifiers cannot be empty")
    if genomes.duplicated().any():
        duplicates = genomes.loc[genomes.duplicated(keep=False)].unique().tolist()
        raise ValidationError(f"MAG genome identifiers must be unique; duplicates={duplicates}")
    completeness_values = pd.to_numeric(source[completeness_name], errors="coerce")
    contamination_values = pd.to_numeric(source[contamination_name], errors="coerce")
    marker_values = np.column_stack(
        [
            completeness_values.to_numpy(dtype=float),
            contamination_values.to_numpy(dtype=float),
        ]
    )
    if (
        not np.isfinite(marker_values).all()
        or np.any(marker_values < 0)
        or np.any(marker_values > 100)
    ):
        raise ValidationError("MAG completeness and contamination must be finite in [0, 100]")

    if size_name is None:
        size_values = pd.Series(pd.NA, index=source.index, dtype="Float64")
    else:
        raw_sizes = source[size_name]
        size_values = pd.to_numeric(raw_sizes, errors="coerce").astype("Float64")
        invalid_sizes = raw_sizes.notna() & size_values.isna()
        if invalid_sizes.any():
            raise ValidationError("MAG genome sizes must be numeric when provided")
        observed_sizes = size_values.dropna().to_numpy(dtype=float)
        if not np.isfinite(observed_sizes).all() or np.any(observed_sizes <= 0):
            raise ValidationError("Observed MAG genome sizes must be finite positive values")

    score = completeness_values - 5.0 * contamination_values
    high = (completeness_values >= thresholds["high_completeness"]) & (
        contamination_values <= thresholds["high_contamination"]
    )
    medium = (completeness_values >= thresholds["medium_completeness"]) & (
        contamination_values <= thresholds["medium_contamination"]
    )
    tiers = np.select(
        [high.to_numpy(), medium.to_numpy()],
        ["high-screen", "medium-screen"],
        default="low-screen",
    )
    out = pd.DataFrame(
        {
            "genome": genomes.to_numpy(),
            "completeness": completeness_values.to_numpy(dtype=float),
            "contamination": contamination_values.to_numpy(dtype=float),
            "genome_size": size_values.to_numpy(),
            "quality_score": score.to_numpy(dtype=float),
            "quality_tier": tiers,
            "passes_high_screen": high.to_numpy(dtype=bool),
        }
    )
    out.attrs["thetaverse_mag_quality"] = {
        "thresholds": thresholds,
        "tier_counts": {
            str(tier): int(count) for tier, count in out["quality_tier"].value_counts().items()
        },
        "interpretation": (
            "Marker completeness/contamination screen only; not a full MIMAG quality claim."
        ),
    }
    return out


def _optional_quality_column(
    frame: pd.DataFrame,
    preferred: str | None,
    candidates: Sequence[str],
    *,
    label: str,
) -> str | None:
    """Resolve an optional marker-evidence column without guessing values."""
    if preferred is not None:
        if preferred not in frame.columns:
            raise ValidationError(f"MAG quality table is missing column {preferred!r} for {label}")
        return preferred
    lower = {str(column).strip().lower(): column for column in frame.columns}
    for candidate in candidates:
        if candidate in frame.columns:
            return candidate
        resolved = lower.get(candidate.lower())
        if resolved is not None:
            return resolved
    return None


def _marker_presence(values: pd.Series, *, label: str) -> pd.Series:
    """Convert boolean/count-like marker evidence to nullable booleans.

    Numeric values are interpreted as counts (strictly positive means present).
    Text values are intentionally limited to an explicit vocabulary so a
    malformed quality report cannot silently turn into a high-quality call.
    """
    output = pd.Series(pd.NA, index=values.index, dtype="boolean")
    true_tokens = {"1", "true", "yes", "y", "present", "detected", "pass", "passed"}
    false_tokens = {"0", "false", "no", "n", "absent", "not detected", "fail", "failed"}
    for index, value in values.items():
        if pd.isna(value):
            continue
        if isinstance(value, (bool, np.bool_)):
            output.loc[index] = bool(value)
            continue
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            token = str(value).strip().casefold()
            if token in true_tokens:
                output.loc[index] = True
            elif token in false_tokens:
                output.loc[index] = False
            else:
                raise ValidationError(
                    f"MAG {label} values must be boolean, numeric counts, or explicit yes/no tokens"
                ) from None
            continue
        if not np.isfinite(numeric):
            raise ValidationError(f"MAG {label} values must be finite when provided")
        if numeric < 0:
            raise ValidationError(f"MAG {label} counts must be non-negative")
        output.loc[index] = numeric > 0
    return output


def summarize_mimag_quality(
    quality: pd.DataFrame | str | Path,
    *,
    genome_col: str | None = None,
    completeness_col: str | None = None,
    contamination_col: str | None = None,
    genome_size_col: str | None = None,
    rrna_5s_col: str | None = None,
    rrna_16s_col: str | None = None,
    rrna_23s_col: str | None = None,
    trna_count_col: str | None = None,
    strain_heterogeneity_col: str | None = None,
    high_completeness: float = 90.0,
    high_contamination: float = 5.0,
    medium_completeness: float = 50.0,
    medium_contamination: float = 10.0,
    max_strain_heterogeneity: float = 10.0,
    min_trna_count: int = 18,
) -> pd.DataFrame:
    """Screen MAGs against explicit MIMAG high-quality marker evidence.

    This is an evidence screen, not a complete MIMAG certification. A
    high-quality evidence call requires the completeness/contamination marker
    thresholds, separate presence evidence for 5S, 16S and 23S rRNA, at least
    ``min_trna_count`` tRNAs, and strain heterogeneity no greater than
    ``max_strain_heterogeneity``. Missing marker columns or row-level values
    produce ``mimag_high_status="insufficient_evidence"`` and can never be
    promoted to a high-quality call. Medium and low tiers retain the
    completeness/contamination screen from :func:`summarize_mag_quality`.

    Parameters
    ----------
    quality
        A quality DataFrame or a CheckM/CheckM2-style path. DataFrame markers are
        used as supplied. Path inputs go through :func:`read_mimag_quality`, which
        preserves recognized marker columns while leaving absent markers missing.
    rrna_5s_col, rrna_16s_col, rrna_23s_col
        Boolean or positive-count columns proving each required rRNA marker.
    trna_count_col
        Numeric tRNA count column. Values below ``min_trna_count`` fail the
        high-quality evidence screen.
    strain_heterogeneity_col
        Numeric percentage column. Values above ``max_strain_heterogeneity``
        fail the high-quality evidence screen.
    high_completeness, high_contamination, medium_completeness, medium_contamination
        Marker completeness/contamination thresholds, passed through to
        :func:`summarize_mag_quality`.
    max_strain_heterogeneity
        Inclusive upper percentage threshold for strain heterogeneity.
    min_trna_count
        Minimum tRNA count required by the high-quality evidence screen.

    Returns
    -------
    pandas.DataFrame
        The normalized MAG quality table plus marker columns,
        ``mimag_high_evidence``, ``mimag_high_status`` and
        ``mimag_quality_tier``. The latter is one of
        ``high-quality-evidence``, ``medium-screen`` or ``low-screen``.

    Notes
    -----
    The marker requirements follow the published MIMAG high-quality concept,
    but this function only evaluates the columns supplied by the caller. It
    does not infer marker identity from completeness or certify all MIMAG
    metadata requirements.
    """
    if (
        isinstance(min_trna_count, bool)
        or not isinstance(min_trna_count, int)
        or min_trna_count < 0
    ):
        raise ValidationError("min_trna_count must be an integer >= 0")
    max_strain = float(max_strain_heterogeneity)
    if not np.isfinite(max_strain) or not 0 <= max_strain <= 100:
        raise ValidationError("max_strain_heterogeneity must be a finite percentage in [0, 100]")

    if isinstance(quality, pd.DataFrame):
        source = quality.copy()
    else:
        from ._mags import read_mimag_quality

        source = read_mimag_quality(quality)

    summary = summarize_mag_quality(
        source,
        genome_col=genome_col,
        completeness_col=completeness_col,
        contamination_col=contamination_col,
        genome_size_col=genome_size_col,
        high_completeness=high_completeness,
        high_contamination=high_contamination,
        medium_completeness=medium_completeness,
        medium_contamination=medium_contamination,
    )
    rrna_columns = {
        "rrna_5s_present": _optional_quality_column(
            source, rrna_5s_col, ("rrna_5s", "5s_rrna", "5s_rrna_gene", "5s_rRNA"), label="5S rRNA"
        ),
        "rrna_16s_present": _optional_quality_column(
            source,
            rrna_16s_col,
            ("rrna_16s", "16s_rrna", "16s_rrna_gene", "16s_rRNA"),
            label="16S rRNA",
        ),
        "rrna_23s_present": _optional_quality_column(
            source,
            rrna_23s_col,
            ("rrna_23s", "23s_rrna", "23s_rrna_gene", "23s_rRNA"),
            label="23S rRNA",
        ),
    }
    trna_column = _optional_quality_column(
        source,
        trna_count_col,
        ("trna_count", "trna", "n_trna", "trnas", "tRNA_count", "tRNA"),
        label="tRNA count",
    )
    strain_column = _optional_quality_column(
        source,
        strain_heterogeneity_col,
        (
            "strain_heterogeneity",
            "strain_heterogeneity_percent",
            "strain heterogeneity",
            "strain_heterogeneity_%",
        ),
        label="strain heterogeneity",
    )

    missing_marker = pd.Series(pd.NA, index=source.index, dtype="boolean")
    marker_presence: dict[str, pd.Series] = {}
    for output_name, source_name in rrna_columns.items():
        marker_presence[output_name] = (
            _marker_presence(source[source_name], label=output_name)
            if source_name is not None
            else missing_marker.copy()
        )

    if trna_column is None:
        trna_count = pd.Series(pd.NA, index=source.index, dtype="Float64")
    else:
        trna_count = pd.to_numeric(source[trna_column], errors="coerce").astype("Float64")
        invalid = source[trna_column].notna() & trna_count.isna()
        if invalid.any():
            raise ValidationError("MAG tRNA counts must be numeric when provided")
        observed = trna_count.dropna().to_numpy(dtype=float)
        if observed.size and (
            not np.isfinite(observed).all()
            or np.any(observed < 0)
            or not np.isclose(observed, np.round(observed)).all()
        ):
            raise ValidationError("MAG tRNA counts must be finite, non-negative integers")

    if strain_column is None:
        strain_values = pd.Series(pd.NA, index=source.index, dtype="Float64")
    else:
        strain_values = pd.to_numeric(source[strain_column], errors="coerce").astype("Float64")
        invalid = source[strain_column].notna() & strain_values.isna()
        if invalid.any():
            raise ValidationError("MAG strain heterogeneity must be numeric when provided")
        observed = strain_values.dropna().to_numpy(dtype=float)
        if observed.size and (
            not np.isfinite(observed).all() or np.any(observed < 0) or np.any(observed > 100)
        ):
            raise ValidationError("MAG strain heterogeneity must be finite percentages in [0, 100]")

    rrna_complete = pd.concat(list(marker_presence.values()), axis=1).notna().all(axis=1)
    trna_complete = trna_count.notna()
    strain_complete = strain_values.notna()
    marker_complete = rrna_complete & trna_complete & strain_complete
    marker_pass = (
        pd.concat(list(marker_presence.values()), axis=1).fillna(False).all(axis=1)
        & (trna_count >= float(min_trna_count)).fillna(False)
        & (strain_values <= max_strain).fillna(False)
    )
    high_screen = (summary["completeness"] >= float(high_completeness)) & (
        summary["contamination"] <= float(high_contamination)
    )
    high_evidence = (
        high_screen & marker_complete.to_numpy(dtype=bool) & marker_pass.to_numpy(dtype=bool)
    )
    status = np.select(
        [~marker_complete.to_numpy(dtype=bool), high_evidence],
        ["insufficient_evidence", "pass"],
        default="fail",
    )
    medium_screen = (
        summary["quality_tier"].isin(["high-screen", "medium-screen"]).to_numpy(dtype=bool)
    )
    tier = np.select(
        [high_evidence, medium_screen],
        ["high-quality-evidence", "medium-screen"],
        default="low-screen",
    )

    out = summary.copy()
    for name, values in marker_presence.items():
        out[name] = values.reset_index(drop=True)
    out["trna_count"] = trna_count.reset_index(drop=True)
    out["strain_heterogeneity"] = strain_values.reset_index(drop=True)
    out["mimag_high_evidence"] = high_evidence.astype(bool)
    out["mimag_high_status"] = status
    out["mimag_quality_tier"] = tier
    out.attrs["thetaverse_mimag_quality"] = {
        "schema": "thetaverse.mimag-quality/v1",
        "thresholds": {
            "high_completeness": float(high_completeness),
            "high_contamination": float(high_contamination),
            "medium_completeness": float(medium_completeness),
            "medium_contamination": float(medium_contamination),
            "max_strain_heterogeneity": max_strain,
            "min_trna_count": int(min_trna_count),
        },
        "marker_columns": {
            **dict(rrna_columns),
            "trna_count": trna_column,
            "strain_heterogeneity": strain_column,
        },
        "tier_counts": {
            str(tier_name): int(count)
            for tier_name, count in out["mimag_quality_tier"].value_counts().items()
        },
        "interpretation": (
            "MIMAG-inspired marker evidence screen; high-quality-evidence is not a complete MIMAG certification."
        ),
    }
    return out


def filter_mags_by_quality(
    quality: pd.DataFrame | str | Path,
    *,
    min_score: float = 50.0,
    completeness_col: str | None = None,
    contamination_col: str | None = None,
    genome_col: str | None = None,
) -> pd.DataFrame:
    """Keep MAGs with quality score ≥ ``min_score``.

    Parameters
    ----------
    quality
        CheckM/CheckM2-style table or path to a TSV.
    min_score
        Minimum ``completeness - 5 * contamination`` (Pipeline default 50).
    """
    if isinstance(quality, pd.DataFrame):
        frame = quality.copy()
    else:
        from ..io._shared import read_delimited

        frame = read_delimited(Path(quality), sep="\t")
    comp = _pick_col(
        frame,
        completeness_col,
        ("completeness", "Completeness", "comp"),
    )
    cont = _pick_col(
        frame,
        contamination_col,
        ("contamination", "Contamination", "cont"),
    )
    completeness = pd.to_numeric(frame[comp], errors="coerce")
    contamination = pd.to_numeric(frame[cont], errors="coerce")
    try:
        threshold = float(min_score)
    except (TypeError, ValueError) as exc:
        raise ValidationError("min_score must be finite") from exc
    if (
        not np.isfinite(threshold)
        or not np.isfinite(completeness.to_numpy(dtype=float)).all()
        or not np.isfinite(contamination.to_numpy(dtype=float)).all()
        or (completeness < 0).any()
        or (completeness > 100).any()
        or (contamination < 0).any()
        or (contamination > 100).any()
    ):
        raise ValidationError(
            "MAG quality score needs finite quality estimates in [0, 100] and a finite threshold"
        )
    gcol = genome_col
    if gcol is None:
        gcol = _pick_col(
            frame,
            None,
            ("Name", "genome", "Bin Id", "bin", "mag", "Genome", "user_genome", "name"),
        )
    genomes = frame[gcol].astype(str).str.strip()
    if genomes.eq("").any() or genomes.str.lower().eq("nan").any():
        raise ValidationError("MAG quality genome identifiers must not be empty")
    if genomes.duplicated().any():
        raise ValidationError("MAG quality genome identifiers must be unique")
    score = completeness - 5.0 * contamination
    out = frame.loc[score >= threshold].copy()
    out = out.assign(quality_score=score.loc[out.index].values)
    out["genome"] = genomes.loc[out.index].to_numpy()
    return out.reset_index(drop=True)


def parse_bin_stats_ext(path: str | Path) -> pd.DataFrame:
    """Parse CheckM ``bin_stats_ext.tsv`` (name + Python-dict second column).

    Preferred contract path is :func:`thetaverse.mag.read_mag_quality` (columns
    ``genome`` / ``completeness`` / …). This helper keeps the historical
    ``name`` column for older call sites.
    """
    from ._mags import read_mag_quality

    q = read_mag_quality(Path(path))
    return q.rename(columns={"genome": "name"})


def tag_contig_ids(
    fasta_dir: str | Path,
    *,
    pattern: str = "*.fa",
    inplace: bool = True,
) -> list[Path]:
    """Prefix contig headers with the file stem (Pipeline ``mod_MAG_id`` / ``modid_``).

    For each matching FASTA under ``fasta_dir``, rewrite headers to
    ``>{stem}_{i}`` (1-based). When ``inplace`` is false, write
    ``{stem}.tagged.fa`` beside the source.

    A TSV sidecar named ``<destination>.id_map.tsv`` preserves original IDs,
    complete headers, record order and source/destination checksums. Repeating
    an unchanged in-place operation retains that map. Existing incompatible
    destinations or maps are rejected rather than overwritten.
    """
    directory = Path(fasta_dir)
    updated: list[Path] = []
    import csv
    import hashlib
    import io

    planned = []
    for path in sorted(directory.glob(pattern)):
        if not path.is_file() or path.name.endswith(".tagged.fa"):
            continue
        stem = path.stem
        dest = path if inplace else path.with_name(f"{stem}.tagged.fa")
        mapping = dest.with_name(dest.name + ".id_map.tsv")
        original = path.read_bytes()
        original_digest = hashlib.sha256(original).hexdigest()
        if mapping.exists():
            with mapping.open(encoding="utf-8", newline="") as handle:
                previous = list(csv.DictReader(handle, delimiter="\t"))
            if inplace and previous and previous[0].get("destination_sha256") == original_digest:
                updated.append(dest)
                continue
            raise ValidationError(f"existing ID map would be overwritten: {mapping}")
        if not inplace and dest.exists():
            raise ValidationError(f"tagged FASTA already exists: {dest}")
        lines_out: list[str] = []
        rows = []
        seen = set()
        i = 0
        for line in original.decode("utf-8").splitlines():
            if line.startswith(">"):
                i += 1
                header = line[1:]
                if not header.strip():
                    raise ValidationError(f"empty FASTA header in {path}")
                external_id = header.split()[0]
                if external_id in seen:
                    raise ValidationError(f"duplicate FASTA ID {external_id!r} in {path}")
                seen.add(external_id)
                new_id = f"{stem}_{i}"
                rows.append(
                    {
                        "source_path": str(path.resolve()),
                        "source_sha256": original_digest,
                        "original_id": external_id,
                        "original_header": header,
                        "new_id": new_id,
                        "record_index": i,
                    }
                )
                lines_out.append(f">{new_id}")
            else:
                if line.strip() and i == 0:
                    raise ValidationError(f"sequence before first FASTA header in {path}")
                lines_out.append(line)
        if not rows:
            raise ValidationError(f"no FASTA records in {path}")
        content = ("\n".join(lines_out) + "\n").encode("utf-8")
        digest = hashlib.sha256(content).hexdigest()
        for row in rows:
            row["destination_sha256"] = digest
        buffer = io.StringIO(newline="")
        writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
        planned.append((dest, mapping, content, buffer.getvalue()))
    # Validate every input before the first write. Persist the recoverable ID
    # mapping before replacing headers; a filesystem failure cannot erase IDs.
    for dest, mapping, content, mapping_text in planned:
        mapping.write_text(mapping_text, encoding="utf-8")
        temporary = dest.with_name(dest.name + ".tagging.tmp")
        if temporary.exists():
            raise ValidationError(f"temporary tagging file already exists: {temporary}")
        temporary.write_bytes(content)
        temporary.replace(dest)
        updated.append(dest)
    return sorted(updated)


def _screen_threshold(value: float, name: str, maximum: float) -> float:
    """Validate one finite screening threshold in its measurement range."""
    if isinstance(value, bool):
        raise ValidationError(f"{name} must be a finite number, not bool")
    try:
        resolved = float(value)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"{name} must be a finite number") from exc
    if not np.isfinite(resolved) or resolved < 0 or resolved > maximum:
        raise ValidationError(f"{name} must be finite and in [0, {maximum}]")
    return resolved


def screen_ani_hits(
    fastani: pd.DataFrame | str | Path,
    *,
    min_ani: float = 98.0,
    min_af: float = 0.8,
    min_gene_frac: float | None = None,
) -> pd.DataFrame:
    """Filter FastANI / pyfastani hits by explicit ANI, AF and gene-fraction thresholds.

    AF is ``matches / fragments`` when present. Gene fraction is a separate
    measurement and is never inferred from AF. Set ``min_gene_frac`` only when
    the input contains an explicit ``gene_frac`` column; otherwise the function
    performs an ANI/AF screen and leaves gene fraction unevaluated. When a gene
    fraction screen is requested, every input row must provide ``gene_frac``;
    missing values raise ``ValidationError`` rather than becoming negative hits.
    An explicit zero remains valid negative evidence. Path inputs go through
    :func:`read_ani_table`; direct DataFrames must already use the canonical
    column names.
    """
    min_ani = _screen_threshold(min_ani, "min_ani", 100.0)
    min_af = _screen_threshold(min_af, "min_af", 1.0)
    if min_gene_frac is not None:
        min_gene_frac = _screen_threshold(min_gene_frac, "min_gene_frac", 1.0)

    if isinstance(fastani, pd.DataFrame):
        frame = fastani.copy()
    else:
        from ._mags import read_ani_table

        frame = read_ani_table(fastani, include_fractions=True)
    missing = [column for column in ("query", "reference", "ani") if column not in frame.columns]
    if missing:
        raise ValidationError(f"ANI screen requires canonical column(s): {missing}")
    if frame[["query", "reference"]].isna().any().any():
        raise ValidationError("ANI screen query/reference identifiers must not be missing")
    frame["query"] = frame["query"].astype(str).str.strip()
    frame["reference"] = frame["reference"].astype(str).str.strip()
    if frame["query"].eq("").any() or frame["reference"].eq("").any():
        raise ValidationError("ANI screen query/reference identifiers must not be empty")

    frame["ani"] = pd.to_numeric(frame["ani"], errors="coerce")
    ani_values = frame["ani"].to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(ani_values).all() or (ani_values < 0).any() or (ani_values > 100).any():
        raise ValidationError("ANI screen ani values must be finite percentages in [0, 100]")

    for column in ("matches", "fragments"):
        if column in frame.columns:
            raw = frame[column]
            numeric = pd.to_numeric(raw, errors="coerce")
            if (raw.notna() & numeric.isna()).any():
                raise ValidationError(f"ANI screen {column} must be numeric")
            values = numeric.to_numpy(dtype=float, na_value=np.nan)
            if np.isinf(values).any() or (np.isfinite(values) & (values < 0)).any():
                raise ValidationError(f"ANI screen {column} must be finite and non-negative")
            fractional = np.isfinite(values) & ~np.isclose(values, np.round(values))
            if fractional.any():
                raise ValidationError(f"ANI screen {column} must contain integer counts")
            frame[column] = numeric

    af_was_explicit = "af" in frame.columns
    if not af_was_explicit:
        if "matches" in frame.columns and "fragments" in frame.columns:
            zero_fragments = frame["fragments"].eq(0)
            if zero_fragments.any():
                raise ValidationError("ANI screen fragments must be positive when computing AF")
            frame["af"] = frame["matches"] / frame["fragments"]
        else:
            frame["af"] = pd.NA
    else:
        raw = frame["af"]
        frame["af"] = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & frame["af"].isna()).any():
            raise ValidationError("ANI screen af must be numeric")
    af_values = frame["af"].to_numpy(dtype=float, na_value=np.nan)
    if (
        np.isinf(af_values).any()
        or (np.isfinite(af_values) & ((af_values < 0) | (af_values > 1))).any()
    ):
        raise ValidationError("ANI screen af must be a finite fraction in [0, 1]")
    if min_af > 0 and frame["af"].isna().any():
        raise ValidationError(
            "ANI screen requires AF evidence for every row when min_af > 0; "
            "missing AF is not equivalent to no hit"
        )
    if {"matches", "fragments"} <= set(frame.columns):
        if frame["fragments"].eq(0).any():
            raise ValidationError("ANI screen fragments must be positive when counts are present")
        inconsistent = (
            frame["matches"].notna()
            & frame["fragments"].notna()
            & (frame["matches"] > frame["fragments"])
        )
        if inconsistent.any():
            raise ValidationError("ANI screen matches must not exceed fragments")
        if af_was_explicit:
            computed = frame["matches"] / frame["fragments"].replace(0, pd.NA)
            comparable = frame["af"].notna() & computed.notna()
            if (comparable & ~np.isclose(frame["af"], computed, rtol=0, atol=1e-6)).any():
                raise ValidationError(
                    "ANI screen explicit af must agree with matches / fragments when both are present"
                )

    if "gene_frac" in frame.columns:
        raw = frame["gene_frac"]
        frame["gene_frac"] = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & frame["gene_frac"].isna()).any():
            raise ValidationError("ANI screen gene_frac must be numeric")
        gene_values = frame["gene_frac"].to_numpy(dtype=float, na_value=np.nan)
        if (
            np.isinf(gene_values).any()
            or (np.isfinite(gene_values) & ((gene_values < 0) | (gene_values > 1))).any()
        ):
            raise ValidationError("ANI screen gene_frac must be a finite fraction in [0, 1]")
        if min_gene_frac is not None and frame["gene_frac"].isna().any():
            raise ValidationError(
                "ANI screen requires explicit gene_frac evidence for every row when "
                "min_gene_frac is requested; missing gene_frac is not equivalent to no hit"
            )
    elif min_gene_frac is not None:
        raise ValidationError(
            "min_gene_frac requires an explicit gene_frac column; "
            "aligned fraction is not a substitute for gene fraction"
        )

    mask = (frame["ani"] >= min_ani) & (frame["af"].fillna(0) >= min_af)
    if min_gene_frac is not None:
        mask &= frame["gene_frac"] >= min_gene_frac
    return frame.loc[mask].reset_index(drop=True)


def assign_shared_unique_genomes(
    fastani: pd.DataFrame | str | Path,
    *,
    min_ani: float = 98.0,
    min_af: float = 0.8,
    min_gene_frac: float = 0.3,
) -> pd.DataFrame:
    """Deprecated legacy ANI/AF screen with the historical gene-fraction fallback.

    This wrapper preserves the pre-dev behavior for existing callers, including
    headerless DataFrames and ``gene_frac = af`` when no explicit gene fraction is
    present. New code must use :func:`screen_ani_hits`, which keeps the two
    measurements separate and fails closed on missing evidence.
    """
    warnings.warn(
        "assign_shared_unique_genomes is deprecated; use screen_ani_hits instead. "
        "The legacy alias still falls back from gene_frac to af; that fallback is scientifically ambiguous.",
        DeprecationWarning,
        stacklevel=2,
    )
    warnings.warn(
        "assign_shared_unique_genomes will be removed in a future release; "
        "migrate to screen_ani_hits with an explicit gene_frac column.",
        FutureWarning,
        stacklevel=2,
    )
    frame = fastani.copy() if isinstance(fastani, pd.DataFrame) else pd.read_csv(fastani, sep="\t")
    if "ani" not in frame.columns:
        cols = ["query", "reference", "ani", "matches", "fragments"]
        frame = frame.copy()
        frame.columns = cols[: len(frame.columns)]
    frame = frame.copy()
    frame["ani"] = pd.to_numeric(frame["ani"], errors="coerce")
    if "matches" in frame.columns:
        frame["matches"] = pd.to_numeric(frame["matches"], errors="coerce")
    if "fragments" in frame.columns:
        frame["fragments"] = pd.to_numeric(frame["fragments"], errors="coerce")
    if "af" not in frame.columns:
        if "matches" in frame.columns and "fragments" in frame.columns:
            frame["af"] = frame["matches"] / frame["fragments"].replace(0, pd.NA)
        else:
            frame["af"] = pd.NA
    if "gene_frac" not in frame.columns:
        frame["gene_frac"] = frame["af"]
    hits = frame.loc[
        (frame["ani"] >= float(min_ani))
        & (frame["af"].fillna(0) >= float(min_af))
        & (frame["gene_frac"].fillna(0) >= float(min_gene_frac))
    ]
    return hits.reset_index(drop=True)


def list_fasta(directory: str | Path, pattern: str = "*.fa") -> list[Path]:
    """Sorted FASTA paths under ``directory``."""
    d = Path(directory)
    return sorted(p for p in d.glob(pattern) if p.is_file())


def write_path_list(paths: Iterable[Path | str], dest: str | Path) -> Path:
    """Write one absolute path per line (fastANI query/reference lists)."""
    out = Path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        "\n".join(str(Path(p).resolve()) for p in paths) + "\n",
        encoding="utf-8",
    )
    return out
