"""Multivariate tests on distance matrices."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.rng import resolve_seed
from ..core.statistics import (
    permutation_pvalue,
    validate_permutations,
    validate_sample_observations,
)
from ..core.thetadata import ThetaData

__all__ = ["permanova", "anosim", "permdisp"]

_logger = get_logger(__name__)


def _distance_matrix(tdata: ThetaData, distance_key: str) -> pd.DataFrame:
    """Return a strictly validated, sample-labelled distance matrix."""
    validate_sample_observations(tdata)
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    distances = tdata.obsp[distance_key]
    if not isinstance(distances, pd.DataFrame):
        raise ValidationError(
            f"distance-based tests require a labelled pandas DataFrame in obsp[{distance_key!r}]"
        )
    if distances.shape[0] != distances.shape[1] or not distances.index.equals(distances.columns):
        raise ValidationError(
            "distance-based tests require a square distance matrix with matching sample IDs"
        )
    try:
        values = distances.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("distance-based tests require numeric distances") from exc
    if not np.isfinite(values).all():
        raise ValidationError("distance-based tests require finite distances")
    if (values < -1e-12).any():
        raise ValidationError("distance-based tests require non-negative distances")
    if not np.allclose(values, values.T, rtol=1e-10, atol=1e-12):
        raise ValidationError("distance-based tests require a symmetric distance matrix")
    if not np.allclose(np.diag(values), 0.0, rtol=0.0, atol=1e-12):
        raise ValidationError("distance-based tests require a zero diagonal distance matrix")
    return distances


def _normalise_covariates(
    covariates: Sequence[str] | str | None,
    formula: str | None,
    *,
    group_key: str,
) -> tuple[tuple[str, ...], str | None]:
    """Normalise additive nuisance terms and an optional simple formula.

    The formula grammar is intentionally small and auditable: ``"group ~ age +
    batch"`` names the tested grouping on the left and additive nuisance
    columns on the right.  Columns are encoded from their observed dtype;
    arbitrary Python expressions, interactions and transforms are rejected
    instead of being evaluated implicitly.
    """
    if covariates is None:
        names: tuple[str, ...] = ()
    elif isinstance(covariates, str):
        names = (covariates.strip(),)
    else:
        try:
            names = tuple(str(name).strip() for name in covariates)
        except TypeError as exc:
            raise ValidationError("covariates must be a column name, sequence or None") from exc
    if any(not name for name in names):
        raise ValidationError("covariates must contain non-empty column names")
    if len(set(names)) != len(names):
        raise ValidationError("covariates must not contain duplicate column names")

    formula_text: str | None = None
    if formula is not None:
        if not isinstance(formula, str) or not formula.strip():
            raise ValidationError("formula must be a non-empty additive model string or None")
        formula_text = formula.strip()
        if names:
            raise ValidationError("pass either covariates or formula, not both")
        pieces = formula_text.split("~")
        if len(pieces) != 2 or pieces[0].strip() != group_key:
            raise ValidationError(
                f"formula must have {group_key!r} as its left-hand grouping term, "
                "for example 'group ~ age + batch'"
            )
        rhs = pieces[1].strip()
        if not rhs:
            raise ValidationError("formula must contain at least an intercept or nuisance term")
        parsed: list[str] = []
        for term in (part.strip() for part in rhs.split("+")):
            if term in {"", "1"}:
                continue
            if term in {"0", "-1"} or any(token in term for token in ("*", ":", "(", ")", "-")):
                raise ValidationError(
                    "formula supports only additive metadata columns and an intercept; "
                    f"unsupported term {term!r}"
                )
            parsed.append(term)
        names = tuple(parsed)
        if len(set(names)) != len(names):
            raise ValidationError("formula must not repeat nuisance columns")
    if group_key in names:
        raise ValidationError("covariates must not include the tested group_key")
    return names, formula_text


def _normalise_interaction(
    interaction: str | None,
    *,
    group_key: str,
    covariates: Sequence[str],
) -> str | None:
    """Validate the explicit metadata column used for a group interaction.

    ``interaction`` deliberately names one observed metadata column rather
    than accepting an arbitrary formula expression.  The tested term is then
    ``group_key:interaction``; the corresponding main effects are included in
    the reduced model automatically.
    """
    if interaction is None:
        return None
    if not isinstance(interaction, str) or not interaction.strip():
        raise ValidationError("interaction must be a non-empty metadata column name or None")
    name = interaction.strip()
    if name == group_key:
        raise ValidationError("interaction must not be the tested group_key")
    if name in covariates:
        raise ValidationError(
            "interaction must be separate from covariates; its main effect is included automatically"
        )
    return name


def _validate_covariate_columns(
    tdata: ThetaData,
    names: Sequence[str],
    samples: pd.Index,
    *,
    role: str = "covariate",
) -> None:
    """Check nuisance metadata on exactly the samples in the distance matrix."""
    for name in names:
        if name not in tdata.obs.columns:
            raise ValidationError(
                f"No {role} column {name!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        values = tdata.obs.loc[samples, name]
        if values.isna().any():
            missing = values[values.isna()].index.tolist()
            raise ValidationError(
                f"{role} obs[{name!r}] is missing for {len(missing)} distance-matrix "
                f"sample(s): {missing[:5]}"
            )
        if pd.api.types.is_numeric_dtype(values):
            try:
                numeric = pd.to_numeric(values, errors="raise").to_numpy(dtype=float)
            except (TypeError, ValueError) as exc:
                raise ValidationError(
                    f"{role} {name!r} could not be converted to numeric values"
                ) from exc
            if not np.isfinite(numeric).all():
                raise ValidationError(f"{role} {name!r} must contain finite values")
            if np.allclose(numeric, numeric[0]):
                raise ValidationError(f"{role} {name!r} is constant on the distance samples")
        else:
            levels = pd.unique(values).tolist()
            if len(levels) < 2:
                raise ValidationError(f"{role} {name!r} needs at least two levels")


def _metadata_columns(
    tdata: ThetaData,
    samples: pd.Index,
    name: str,
) -> list[np.ndarray]:
    """Encode one metadata column using deterministic treatment coding."""
    values = tdata.obs.loc[samples, name]
    if pd.api.types.is_numeric_dtype(values):
        return [pd.to_numeric(values, errors="raise").to_numpy(dtype=float)]
    levels = sorted(pd.unique(values).tolist(), key=lambda level: str(level))
    return [(values.to_numpy() == level).astype(float) for level in levels[1:]]


def _permanova_design(
    tdata: ThetaData,
    samples: pd.Index,
    labels: np.ndarray,
    *,
    covariates: Sequence[str],
    interaction: str | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, int, int, int]:
    """Build nuisance, reduced and full designs for a partial PERMANOVA term.

    Without ``interaction``, the tested term is the group main effect and the
    reduced design contains only the intercept and nuisance covariates.  With
    an interaction, the reduced design also contains the group main effect and
    the interaction metadata main effect; the full design adds every product
    of group and metadata treatment-coded columns.
    """
    n_samples = len(samples)
    columns_reduced: list[np.ndarray] = [np.ones(n_samples, dtype=float)]
    for name in covariates:
        columns_reduced.extend(_metadata_columns(tdata, samples, name))

    nuisance = np.column_stack(columns_reduced)
    unique = pd.unique(labels).tolist()
    # Treatment coding uses the first observed level as the reference.  This
    # mirrors the grouping order in the result table and remains deterministic
    # for a fixed distance-matrix sample order.
    group_columns = [(labels == level).astype(float) for level in unique[1:]]
    group_df = len(group_columns)
    group_main = np.column_stack([nuisance, *group_columns])
    if interaction is None:
        reduced = nuisance
        full = group_main
    else:
        interaction_columns = _metadata_columns(tdata, samples, interaction)
        reduced = np.column_stack([group_main, *interaction_columns])
        products = [group * metadata for group in group_columns for metadata in interaction_columns]
        full = np.column_stack([reduced, *products])
    reduced_rank = int(np.linalg.matrix_rank(reduced))
    full_rank = int(np.linalg.matrix_rank(full))
    if reduced_rank != reduced.shape[1] or full_rank != full.shape[1]:
        raise ValidationError(
            "PERMANOVA model design matrix is rank deficient; remove redundant or "
            "confounded covariates"
        )
    tested_df = full_rank - reduced_rank
    residual_df = n_samples - full_rank
    if tested_df <= 0:
        term = "interaction" if interaction is not None else "group"
        raise ValidationError(f"the PERMANOVA {term} term is not estimable after adjustment")
    if residual_df <= 0:
        raise ValidationError(
            f"PERMANOVA needs positive residual degrees of freedom; found {residual_df}"
        )
    return nuisance, group_main, reduced, full, reduced_rank, tested_df, residual_df, group_df


def _gower_gram(distances: pd.DataFrame) -> np.ndarray:
    """Return the double-centred squared-distance (Gower) matrix."""
    values = distances.to_numpy(dtype=float)
    n_samples = values.shape[0]
    centering = np.eye(n_samples) - np.ones((n_samples, n_samples)) / n_samples
    gram = -0.5 * centering @ np.square(values) @ centering
    return (gram + gram.T) / 2.0


def _partial_permanova_statistic(
    gram: np.ndarray,
    *,
    h_reduced: np.ndarray,
    h_full: np.ndarray,
    h_intercept: np.ndarray,
    h_nuisance: np.ndarray | None = None,
    group_df: int,
    residual_df: int,
) -> tuple[float, float, float, float, float]:
    """Return F, total/term/nuisance SS and partial R² for a distance model."""
    n_samples = gram.shape[0]
    total_ss = float(np.trace(gram))
    group_ss = float(np.trace((h_full - h_reduced) @ gram))
    nuisance_projection = h_reduced if h_nuisance is None else h_nuisance
    covariate_ss = float(np.trace((nuisance_projection - h_intercept) @ gram))
    residual_ss = float(np.trace((np.eye(n_samples) - h_full) @ gram))
    tolerance = max(abs(total_ss), 1.0) * 1e-10
    if abs(group_ss) <= tolerance:
        group_ss = 0.0
    if abs(covariate_ss) <= tolerance:
        covariate_ss = 0.0
    if abs(residual_ss) <= tolerance:
        residual_ss = 0.0
    denominator = residual_ss / residual_df
    statistic = (group_ss / group_df) / denominator if denominator > 0 else np.inf
    partial_denominator = group_ss + residual_ss
    partial_r_squared = group_ss / partial_denominator if partial_denominator > 0 else 0.0
    return (
        float(statistic),
        float(total_ss),
        float(group_ss),
        float(covariate_ss),
        float(partial_r_squared),
    )


def _signed_gower_coordinates(gram: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Factor a (possibly non-Euclidean) Gower matrix for residual permutations."""
    eigenvalues, eigenvectors = np.linalg.eigh((gram + gram.T) / 2.0)
    tolerance = max(float(np.max(np.abs(eigenvalues), initial=0.0)) * 1e-12, 1e-12)
    keep = np.abs(eigenvalues) > tolerance
    if not keep.any():
        raise ValidationError("PERMANOVA requires a distance matrix with non-zero variation")
    values = eigenvalues[keep]
    coordinates = eigenvectors[:, keep] * np.sqrt(np.abs(values))
    signs = np.sign(values).astype(float)
    return coordinates, signs


def _permute_rows_within_strata(
    values: np.ndarray,
    rng: np.random.Generator,
    strata: np.ndarray | None,
) -> np.ndarray:
    """Return a row permutation, optionally constrained to exchangeability blocks."""
    permutation = np.arange(values.shape[0])
    if strata is None:
        return rng.permutation(permutation)
    for level in pd.unique(strata):
        positions = np.flatnonzero(strata == level)
        if positions.size > 1:
            permutation[positions] = positions[rng.permutation(positions.size)]
    return permutation


def _grouping(tdata: ThetaData, group_key: str, samples: pd.Index) -> np.ndarray:
    """Return the group label per sample, aligned to a distance matrix's order."""
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    labels = tdata.obs.loc[samples, group_key]
    if labels.isna().any():
        missing = labels[labels.isna()].index.tolist()
        raise ValidationError(
            f"obs[{group_key!r}] is missing for {len(missing)} sample(s): {missing[:5]}"
        )
    return labels.to_numpy()


def _strata(
    tdata: ThetaData,
    strata_key: str | None,
    samples: pd.Index,
) -> np.ndarray | None:
    """Return exchangeability-block labels for stratified permutations."""
    if strata_key is None:
        return None
    if not isinstance(strata_key, str) or not strata_key.strip():
        raise ValidationError("strata_key must be a non-empty obs column name or None")
    if strata_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {strata_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    labels = tdata.obs.loc[samples, strata_key]
    if labels.isna().any():
        missing = labels[labels.isna()].index.tolist()
        raise ValidationError(
            f"strata column obs[{strata_key!r}] is missing for {len(missing)} sample(s): {missing[:5]}"
        )
    return labels.to_numpy(dtype=object)


def _shuffle_labels(
    labels: np.ndarray,
    rng: np.random.Generator,
    strata: np.ndarray | None,
) -> None:
    """Shuffle labels in place, optionally restricting exchanges to strata."""
    if strata is None:
        rng.shuffle(labels)
        return
    for level in pd.unique(strata):
        positions = np.flatnonzero(strata == level)
        if positions.size > 1:
            block = labels[positions].copy()
            rng.shuffle(block)
            labels[positions] = block


def permanova(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str = "braycurtis",
    permutations: int = 999,
    seed: int | None = None,
    strata_key: str | None = None,
    covariates: Sequence[str] | str | None = None,
    formula: str | None = None,
    interaction: str | None = None,
    key_added: str = K.PERMANOVA,
    inplace: bool = True,
) -> pd.Series:
    """Permutational multivariate analysis of variance on a distance matrix.

    PERMANOVA asks whether the centroids of the sample groups differ more than
    expected by chance, using only the distances — no assumption of normality
    or of a particular data distribution. Significance comes from permuting the
    group labels.

    Parameters
    ----------
    tdata
        Assay carrying the distances in ``obsp`` and the grouping in ``obs``.
    group_key
        Column in ``tdata.obs`` holding the grouping.
    distance_key
        Key in ``tdata.obsp``.
    permutations
        Number of label permutations. The smallest attainable p-value is
        ``1 / (permutations + 1)``, so 999 permutations bottoms out at 0.001.
    seed
        Seed for the permutation generator. ``None`` (default) uses
        :attr:`thetaverse.settings.random_state`.
    strata_key
        Optional ``obs`` column defining exchangeability blocks. When set,
        each permutation shuffles group labels only within the same stratum.
    covariates
        Optional nuisance metadata columns. Numeric columns enter on their
        original scale; categorical columns use deterministic treatment
        coding. The tested group term is evaluated after these columns.
    formula
        Optional additive formula such as ``"group ~ age + batch"``. The
        left-hand term must equal ``group_key``; metadata columns on the right
        are equivalent to ``covariates``. Only column names and an intercept
        are accepted; use ``interaction="time"`` for a tested
        ``group × time`` term.
    interaction
        Optional metadata column whose interaction with ``group_key`` is the
        tested term. Its main effect and the group main effect are included in
        the reduced model automatically. Numeric columns remain continuous;
        categorical columns use deterministic treatment coding. This explicit
        single-column interface rejects arbitrary expressions.
    key_added
        Key in ``tdata.uns`` for the result.
    inplace
        Store the result on the ThetaData.

    Returns
    -------
    pandas.Series
        With entries ``method``, ``test_statistic`` (pseudo-F), ``pvalue``,
        ``permutations``, ``n_groups``, ``sample_size`` and ``r_squared`` — the
        last being the share of total variation explained by the tested term.
        Interaction runs additionally expose ``tested_term``, ``df_interaction``
        and separate main-effect sums of squares.

    Raises
    ------
    ValidationError
        If the grouping has fewer than two levels, or any group is a singleton.

    Notes
    -----
    PERMANOVA is sensitive to differences in within-group dispersion as well as
    in location: a significant result can mean the groups differ in spread
    rather than in centroid. Check dispersion before concluding the communities
    differ in composition. With nuisance terms, the group or explicit
    interaction test is a partial
    PERMANOVA using Gower sums of squares and Freedman--Lane residual
    permutations. This is an explicit, dependency-light additive model; it
    does not claim exact ``adonis2`` parity for every negative-eigenvalue or
    interaction correction.
    """
    permutations = validate_permutations(permutations)
    covariate_names, formula_text = _normalise_covariates(covariates, formula, group_key=group_key)
    interaction_name = _normalise_interaction(
        interaction, group_key=group_key, covariates=covariate_names
    )
    distances = _distance_matrix(tdata, distance_key)
    labels = _grouping(tdata, group_key, distances.index)
    strata = _strata(tdata, strata_key, distances.index)
    _validate_covariate_columns(tdata, covariate_names, distances.index)
    if interaction_name is not None:
        _validate_covariate_columns(tdata, (interaction_name,), distances.index, role="interaction")

    unique, encoded = np.unique(labels, return_inverse=True)
    n_groups = unique.size
    n_samples = distances.shape[0]
    if n_groups < 2:
        raise ValidationError(f"PERMANOVA needs at least two groups, found {n_groups}")
    counts = np.bincount(encoded)
    if (counts < 2).any():
        singletons = [str(unique[i]) for i in np.where(counts < 2)[0]]
        raise ValidationError(f"Every group needs at least 2 samples; singletons: {singletons}")

    squared = np.square(distances.to_numpy(dtype=float))

    # The historical no-covariate path keeps its label-shuffle null exactly as
    # before.  Partial models use a Gower projection and Freedman--Lane
    # residual permutations, which preserves nuisance structure under the
    # null instead of pretending that labels are exchangeable globally.
    partial_model = bool(covariate_names or interaction_name is not None)
    if partial_model:
        nuisance, group_main, reduced, full, reduced_rank, group_df, residual_df, group_main_df = (
            _permanova_design(
                tdata,
                distances.index,
                labels,
                covariates=covariate_names,
                interaction=interaction_name,
            )
        )
        gram = _gower_gram(distances)
        h_nuisance = nuisance @ np.linalg.pinv(nuisance)
        h_group_main = group_main @ np.linalg.pinv(group_main)
        h_reduced = reduced @ np.linalg.pinv(reduced)
        h_full = full @ np.linalg.pinv(full)
        intercept = np.ones((n_samples, 1), dtype=float)
        h_intercept = intercept @ np.linalg.pinv(intercept)
        observed, total_ss, group_ss, covariate_ss, partial_r_squared = (
            _partial_permanova_statistic(
                gram,
                h_reduced=h_reduced,
                h_full=h_full,
                h_intercept=h_intercept,
                h_nuisance=h_nuisance,
                group_df=group_df,
                residual_df=residual_df,
            )
        )
        group_main_ss = float(np.trace((h_group_main - h_nuisance) @ gram))
        interaction_main_ss = (
            float(np.trace((h_reduced - h_group_main) @ gram))
            if interaction_name is not None
            else float("nan")
        )
    else:
        reduced_rank = 1
        group_df = n_groups - 1
        group_main_df = group_df
        residual_df = n_samples - n_groups
        total_ss = float(squared.sum() / (2.0 * n_samples))
        group_ss = float("nan")
        group_main_ss = float(group_ss)
        interaction_main_ss = float("nan")
        covariate_ss = 0.0
        partial_r_squared = float("nan")

    def pseudo_f(assignment: np.ndarray) -> tuple[float, float]:
        """Return (pseudo-F, R^2) for one label assignment."""
        # Total sum of squares from all pairwise distances (Anderson 2001).
        total_ss = squared.sum() / (2.0 * n_samples)
        within_ss = 0.0
        for group in range(n_groups):
            members = np.where(assignment == group)[0]
            size = members.size
            if size < 2:
                continue
            block = squared[np.ix_(members, members)]
            within_ss += block.sum() / (2.0 * size)
        between_ss = total_ss - within_ss
        denominator = within_ss / (n_samples - n_groups)
        statistic = (
            (between_ss / (n_groups - 1)) / denominator
            if denominator > 0
            else np.inf
            if between_ss > 0
            else np.nan
        )
        r_squared = between_ss / total_ss if total_ss > 0 else 0.0
        return float(statistic), float(r_squared)

    if not partial_model:
        observed, r_squared = pseudo_f(encoded)
        total_ss = float(squared.sum() / (2.0 * n_samples))
        group_ss = float(r_squared * total_ss)
        partial_r_squared = r_squared
    else:
        r_squared = group_ss / total_ss if total_ss > 0 else 0.0

    resolved_seed = resolve_seed(seed)
    rng = np.random.default_rng(resolved_seed)
    permuted = np.empty(permutations)
    working = encoded.copy()
    if partial_model:
        coordinates, signs = _signed_gower_coordinates(gram)
        fitted_reduced = h_reduced @ coordinates
        residual_coordinates = coordinates - fitted_reduced
        for i in range(permutations):
            permutation = _permute_rows_within_strata(residual_coordinates, rng, strata)
            permuted_coordinates = fitted_reduced + residual_coordinates[permutation]
            permuted_gram = permuted_coordinates @ (signs[:, None] * permuted_coordinates.T)
            permuted[i], _, _, _, _ = _partial_permanova_statistic(
                permuted_gram,
                h_reduced=h_reduced,
                h_full=h_full,
                h_intercept=h_intercept,
                group_df=group_df,
                residual_df=residual_df,
            )
    else:
        for i in range(permutations):
            _shuffle_labels(working, rng, strata)
            permuted[i], _ = pseudo_f(working)

    # The observed statistic counts as one of its own null draws, which keeps
    # the p-value from ever being exactly zero.
    pvalue = permutation_pvalue(observed, permuted)

    result = pd.Series(
        {
            "method": "PERMANOVA",
            "test_statistic": observed,
            "pvalue": pvalue,
            "r_squared": r_squared,
            "partial_r_squared": partial_r_squared,
            "total_ss": total_ss,
            "group_ss": group_ss,
            "group_main_ss": group_main_ss,
            "interaction_main_ss": interaction_main_ss,
            "interaction_ss": float(group_ss) if interaction_name is not None else float("nan"),
            "interaction_partial_r_squared": (
                partial_r_squared if interaction_name is not None else float("nan")
            ),
            "covariate_ss": covariate_ss,
            "df_group": int(group_df),
            "df_group_main": int(group_main_df),
            "df_interaction": int(group_df if interaction_name is not None else 0),
            "df_residual": int(residual_df),
            "model_rank": int(reduced_rank + group_df),
            "covariates": list(covariate_names),
            "formula": formula_text,
            "interaction": interaction_name,
            "tested_term": (
                f"{group_key}:{interaction_name}" if interaction_name is not None else group_key
            ),
            "permutations": permutations,
            "n_groups": int(n_groups),
            "sample_size": int(n_samples),
            "distance": distance_key,
            "group_key": group_key,
            "strata_key": strata_key,
        },
        name="permanova",
    )

    _logger.info(
        "permanova: pseudo-F=%.3f, R^2=%.3f, p=%.4f over %d permutation(s)",
        observed,
        r_squared,
        pvalue,
        permutations,
    )

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.permanova",
            group_key=group_key,
            distance_key=distance_key,
            permutations=permutations,
            seed=resolved_seed,
            strata_key=strata_key,
            covariates=list(covariate_names),
            formula=formula_text,
            interaction=interaction_name,
            notes=f"pseudo-F={observed:.3f}, R^2={r_squared:.3f}, p={pvalue:.4f}",
        )
    return result


def anosim(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str = "braycurtis",
    permutations: int = 999,
    seed: int | None = None,
    strata_key: str | None = None,
    key_added: str = K.ANOSIM,
    inplace: bool = True,
) -> pd.Series:
    """Analysis of similarities on a distance matrix.

    ANOSIM compares the mean rank of between-group distances against the mean
    rank of within-group distances, giving a statistic ``R`` in ``[-1, 1]``.
    Values near 1 mean groups are fully separated; values near 0 mean the
    grouping explains nothing.

    Parameters mirror :func:`permanova`; ``strata_key`` optionally restricts
    label permutations to exchangeability blocks in ``obs``.

    Returns
    -------
    pandas.Series
        With entries ``method``, ``test_statistic`` (R), ``pvalue``,
        ``permutations``, ``n_groups`` and ``sample_size``.

    Notes
    -----
    ANOSIM assumes similar within-group dispersion across groups, and is less
    robust than PERMANOVA to unbalanced designs. Prefer :func:`permanova`
    unless you specifically want the rank-based statistic.
    """
    from scipy.spatial.distance import squareform
    from scipy.stats import rankdata

    permutations = validate_permutations(permutations)
    distances = _distance_matrix(tdata, distance_key)
    labels = _grouping(tdata, group_key, distances.index)
    strata = _strata(tdata, strata_key, distances.index)

    unique, encoded = np.unique(labels, return_inverse=True)
    if unique.size < 2:
        raise ValidationError(f"ANOSIM needs at least two groups, found {unique.size}")

    n_samples = distances.shape[0]
    condensed = squareform(distances.to_numpy(dtype=float), checks=False)
    ranks = rankdata(condensed)
    n_pairs = ranks.size

    # Boolean mask over the condensed vector marking within-group pairs.
    rows, cols = np.triu_indices(n_samples, k=1)

    def anosim_r(assignment: np.ndarray) -> float:
        within = assignment[rows] == assignment[cols]
        if not within.any() or within.all():
            return 0.0
        mean_within = ranks[within].mean()
        mean_between = ranks[~within].mean()
        return float((mean_between - mean_within) / (n_pairs / 2.0))

    observed = anosim_r(encoded)

    resolved_seed = resolve_seed(seed)
    rng = np.random.default_rng(resolved_seed)
    working = encoded.copy()
    permuted = np.empty(permutations)
    for i in range(permutations):
        _shuffle_labels(working, rng, strata)
        permuted[i] = anosim_r(working)

    pvalue = permutation_pvalue(observed, permuted)

    result = pd.Series(
        {
            "method": "ANOSIM",
            "test_statistic": observed,
            "pvalue": pvalue,
            "permutations": permutations,
            "n_groups": int(unique.size),
            "sample_size": int(n_samples),
            "distance": distance_key,
            "group_key": group_key,
            "strata_key": strata_key,
        },
        name="anosim",
    )

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.anosim",
            group_key=group_key,
            distance_key=distance_key,
            permutations=permutations,
            seed=resolved_seed,
            strata_key=strata_key,
            notes=f"R={observed:.3f}, p={pvalue:.4f}",
        )
    return result


def _permdisp_coordinates(distances: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return positive principal coordinates and their eigenvalues.

    PERMDISP is defined on a principal-coordinate representation of the
    distance matrix (Anderson, 2006).  Keeping only positive eigenvalues is
    the same Euclidean projection used by ThetaVerse's PCoA implementation;
    negative axes cannot represent a Euclidean distance to a centroid.
    """
    values = distances.to_numpy(dtype=float)
    if values.ndim != 2 or values.shape[0] != values.shape[1]:
        raise ValidationError("PERMDISP requires a square distance matrix")
    if not np.isfinite(values).all():
        raise ValidationError("PERMDISP requires finite distances")
    if (values < -1e-12).any():
        raise ValidationError("PERMDISP requires non-negative distances")
    if not np.allclose(values, values.T, rtol=1e-10, atol=1e-12):
        raise ValidationError("PERMDISP requires a symmetric distance matrix")
    if not np.allclose(np.diag(values), 0.0, rtol=0.0, atol=1e-12):
        raise ValidationError("PERMDISP requires a zero diagonal distance matrix")

    n = values.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ np.square(values) @ centering
    gram = (gram + gram.T) / 2.0
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    tolerance = max(float(np.max(np.abs(eigenvalues), initial=0.0)) * 1e-12, 1e-12)
    positive = eigenvalues > tolerance
    if not positive.any():
        raise ValidationError(
            "PERMDISP cannot ordinate an all-zero or degenerate distance matrix; "
            "no positive PCoA eigenvalues were found"
        )
    kept = eigenvalues[positive]
    coordinates = eigenvectors[:, positive] * np.sqrt(kept)
    return coordinates, kept


def _spatial_median(points: np.ndarray, *, max_iter: int = 1000) -> np.ndarray:
    """Modified Weiszfeld iteration, including coincidence/subgradient cases."""
    if len(points) == 1:
        return points[0].copy()
    estimate = points.mean(axis=0)
    for _ in range(max_iter):
        distances = np.linalg.norm(points - estimate, axis=1)
        exact = distances <= 1e-14
        nonzero = ~exact
        if not nonzero.any():
            return estimate
        weights = 1.0 / distances[nonzero]
        target = np.sum(points[nonzero] * weights[:, None], axis=0) / weights.sum()
        residual = np.sum((points[nonzero] - estimate) * weights[:, None], axis=0)
        norm = float(np.linalg.norm(residual))
        fraction = min(1.0, float(exact.sum()) / norm) if norm > 0 else 1.0
        updated = (1 - fraction) * target + fraction * estimate
        if np.linalg.norm(updated - estimate) <= 1e-12 * (1.0 + np.linalg.norm(estimate)):
            return updated
        estimate = updated
    return estimate


def _permdisp_statistic(
    coordinates: np.ndarray,
    encoded: np.ndarray,
    *,
    test: Literal["centroid", "median"],
) -> tuple[float, np.ndarray]:
    """Return the PERMDISP F statistic and mean distance per group."""
    levels = np.unique(encoded)
    n_samples = len(encoded)
    n_groups = len(levels)
    distances = np.empty(n_samples, dtype=float)
    means = np.empty(n_groups, dtype=float)
    for group in levels:
        members = np.flatnonzero(encoded == group)
        points = coordinates[members]
        center = points.mean(axis=0) if test == "centroid" else _spatial_median(points)
        distances[members] = np.linalg.norm(points - center, axis=1)
        means[group] = distances[members].mean()

    grand_mean = float(distances.mean())
    between = float(
        sum(np.sum(encoded == group) * (means[group] - grand_mean) ** 2 for group in levels)
    )
    within = float(
        sum(np.square(distances[encoded == group] - means[group]).sum() for group in levels)
    )
    df_between = n_groups - 1
    df_within = n_samples - n_groups
    if df_within <= 0:
        return float("nan"), means
    denominator = within / df_within
    statistic = (
        (between / df_between) / denominator
        if denominator > 0
        else (float("inf") if between > 0 else 0.0)
    )
    return float(statistic), means


def permdisp(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str = "braycurtis",
    test: Literal["centroid", "median"] = "centroid",
    permutations: int = 999,
    seed: int | None = None,
    strata_key: str | None = None,
    key_added: str = K.PERMDISP,
    inplace: bool = True,
) -> pd.Series:
    """Test homogeneity of multivariate group dispersions (PERMDISP).

    PERMDISP is the dispersion companion to :func:`permanova`: it measures
    each sample's distance to its group centroid (or spatial median) in a
    positive principal-coordinate representation of ``obsp[distance_key]``.
    A permutation test assesses whether the group mean distances differ.  A
    significant PERMANOVA with a significant PERMDISP should be interpreted
    cautiously because the apparent location effect may be driven by unequal
    within-group spread.

    Parameters mirror :func:`permanova`; ``test`` chooses ``"centroid"`` or
    the more robust ``"median"`` centre.  Set ``permutations=0`` to obtain the
    observed F statistic without a p-value. ``strata_key`` restricts label
    permutations to exchangeability blocks in ``obs`` when supplied.

    Returns
    -------
    pandas.Series
        ``method``, ``test``, ``test_statistic`` (F), ``pvalue``, permutation
        count, sample/group sizes, distance and grouping keys, positive PCoA
        axis count, and one ``dispersion_<level>`` value per group.

    Notes
    -----
    This implementation deliberately exposes the positive-axis projection and
    records its dimensionality.  It does not claim parity with every optional
    backend's negative-eigenvalue correction.
    """
    if test not in {"centroid", "median"}:
        raise ValidationError("PERMDISP test must be 'centroid' or 'median'")
    if isinstance(permutations, bool) or not isinstance(permutations, (int, np.integer)):
        raise ValidationError("PERMDISP permutations must be a non-negative integer")
    permutations = int(permutations)
    if permutations < 0:
        raise ValidationError("PERMDISP permutations must be a non-negative integer")
    distances = _distance_matrix(tdata, distance_key)
    labels = _grouping(tdata, group_key, distances.index)
    strata = _strata(tdata, strata_key, distances.index)
    unique, encoded = np.unique(labels, return_inverse=True)
    n_groups = unique.size
    n_samples = len(encoded)
    if n_groups < 2:
        raise ValidationError(f"PERMDISP needs at least two groups, found {n_groups}")
    if n_samples <= n_groups:
        raise ValidationError(
            "PERMDISP needs at least one residual degree of freedom; "
            f"found {n_samples} sample(s) in {n_groups} group(s)"
        )

    coordinates, eigenvalues = _permdisp_coordinates(distances)
    observed, mean_distances = _permdisp_statistic(coordinates, encoded, test=test)
    resolved_seed = resolve_seed(seed)
    if permutations == 0:
        pvalue = float("nan")
    else:
        rng = np.random.default_rng(resolved_seed)
        permuted = np.empty(permutations, dtype=float)
        working = encoded.copy()
        for i in range(permutations):
            _shuffle_labels(working, rng, strata)
            permuted[i], _ = _permdisp_statistic(coordinates, working, test=test)
        pvalue = permutation_pvalue(observed, permuted)

    result_values: dict[str, object] = {
        "method": "PERMDISP",
        "test": test,
        "test_statistic": observed,
        "pvalue": pvalue,
        "permutations": permutations,
        "n_groups": int(n_groups),
        "sample_size": int(n_samples),
        "distance": distance_key,
        "group_key": group_key,
        "strata_key": strata_key,
        "n_positive_axes": int(coordinates.shape[1]),
        "positive_eigenvalue_sum": float(eigenvalues.sum()),
    }
    result_values.update(
        {f"dispersion_{level}": float(mean_distances[i]) for i, level in enumerate(unique)}
    )
    result = pd.Series(result_values, name="permdisp")

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.permdisp",
            group_key=group_key,
            distance_key=distance_key,
            test=test,
            permutations=permutations,
            seed=resolved_seed,
            strata_key=strata_key,
            notes=f"F={observed:.3f}, p={pvalue:.4f}"
            if np.isfinite(pvalue)
            else f"F={observed:.3f}",
        )
    return result
