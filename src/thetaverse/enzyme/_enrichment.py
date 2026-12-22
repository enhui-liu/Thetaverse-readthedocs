"""Over-representation testing of feature categories.

Differential abundance answers "which features differ". This module answers
the follow-up: "is there a *kind* of feature that differs more than chance
would give". The categories come from whatever annotation the readers attached
to ``var`` — COG category for eggNOG hits, CAZy class for dbCAN families, drug
class or resistance mechanism for CARD genes, virulence category for VFDB,
taxonomic rank for a taxonomy tdata.

Two complementary tests are provided. :func:`enrichment` asks whether a
category is over-represented in a *set* of features you already selected.
:func:`category_abundance` sidesteps set selection entirely by summing
abundance per category and testing that, which keeps the magnitude information
a hard threshold throws away.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..differential._differential import benjamini_hochberg

__all__ = ["enrichment", "category_abundance", "significant_features"]

_logger = get_logger(__name__)


def significant_features(
    tdata: ThetaData,
    *,
    key: str = "differential_abundance",
    alpha: float = 0.05,
    direction: str = "any",
    min_log2fc: float = 0.0,
) -> list[str]:
    """Return the features a differential-abundance run called significant.

    Parameters
    ----------
    tdata
        Assay carrying a result table in ``uns[key]``.
    key
        Key in ``tdata.uns``.
    alpha
        FDR threshold applied to ``qvalue``.
    direction
        ``"any"``, ``"up"`` (positive log2 fold change) or ``"down"``.
    min_log2fc
        Minimum absolute log2 fold change.

    Returns
    -------
    list of str
        Feature names, ordered by ascending q-value.

    Raises
    ------
    KeyError
        If no result table is present.
    ValidationError
        If ``direction`` is unknown, or a directional filter is requested on a
        table that has no fold-change column (a Kruskal-Wallis result).
    """
    if direction not in {"any", "up", "down"}:
        raise ValidationError(f"direction must be 'any', 'up' or 'down', got {direction!r}")
    if key not in tdata.uns:
        raise KeyError(
            f"No differential-abundance table in uns[{key!r}]. Run differential.differential_abundance first."
        )

    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame) or "qvalue" not in table.columns:
        raise ValidationError(f"uns[{key!r}] is not a differential-abundance result table")

    selected = table[table["qvalue"] < alpha]

    if direction != "any" or min_log2fc > 0:
        if "log2_fold_change" not in table.columns:
            raise ValidationError(
                f"uns[{key!r}] has no log2_fold_change column, so a directional or "
                "fold-change filter cannot be applied. This is a multi-group result; "
                "use direction='any' with min_log2fc=0."
            )
        lfc = selected["log2_fold_change"]
        if direction == "up":
            selected = selected[lfc > 0]
        elif direction == "down":
            selected = selected[lfc < 0]
        if min_log2fc > 0:
            selected = selected[selected["log2_fold_change"].abs() >= min_log2fc]

    return [str(f) for f in selected.sort_values("qvalue")["feature"]]


def enrichment(
    tdata: ThetaData,
    features: Sequence[str],
    *,
    category_key: str,
    background: Sequence[str] | None = None,
    alpha: float = 0.05,
    min_category_size: int = 2,
    alternative: str = "greater",
) -> pd.DataFrame:
    """Test which feature categories are over-represented in a feature set.

    Uses Fisher's exact test on the 2x2 table of (in the set / not in the set)
    against (in the category / not in the category), then applies
    Benjamini-Hochberg correction across categories.

    Parameters
    ----------
    tdata
        Assay whose ``var`` carries the category annotation.
    features
        The features of interest — typically the output of
        :func:`significant_features`.
    category_key
        Column in ``tdata.var`` holding the category label.
    background
        Universe to test against. Defaults to every feature in the ThetaData,
        which is the right choice: the background must be what *could* have
        been selected, and features filtered out before testing could not.
    alpha
        FDR threshold for the ``significant`` column.
    min_category_size
        Skip categories with fewer than this many features in the background.
        Tiny categories produce unstable enrichment estimates and inflate the
        multiple-testing burden.
    alternative
        ``"greater"`` (default) tests over-representation only; ``"two-sided"``
        also reports depletion.

    Returns
    -------
    pandas.DataFrame
        One row per category, sorted by q-value, with columns ``category``,
        ``n_in_set``, ``n_in_background``, ``set_size``, ``background_size``,
        ``fold_enrichment``, ``odds_ratio``, ``pvalue``, ``qvalue``,
        ``significant`` and ``features`` (the members of the set in that
        category, comma-separated).

    Raises
    ------
    ValidationError
        If the category column is missing, the feature set is empty or not a
        subset of the background, or no category is large enough.

    Examples
    --------
    >>> import thetaverse as tv                                    # doctest: +SKIP
    >>> hits = tv.enzyme.significant_features(tdata)               # doctest: +SKIP
    >>> tv.enzyme.enrichment(tdata, hits, category_key="cog_category") # doctest: +SKIP
    """
    from scipy import stats

    if alternative not in {"greater", "two-sided"}:
        raise ValidationError(f"alternative must be 'greater' or 'two-sided', got {alternative!r}")
    if category_key not in tdata.var.columns:
        raise ValidationError(
            f"No column {category_key!r} in var. Available: {list(tdata.var.columns)}"
        )

    universe = [str(f) for f in (background if background is not None else tdata.var_names)]
    selected = [str(f) for f in features]

    if not selected:
        raise ValidationError("The feature set is empty; there is nothing to test")

    # Validate the background against the ThetaData before indexing with it, so a
    # stray name surfaces as a ValidationError naming the problem rather than
    # as a raw pandas KeyError from the .loc below.
    known = set(tdata.var_names)
    absent = [f for f in universe if f not in known]
    if absent:
        raise ValidationError(
            f"{len(absent)} background feature(s) are not in the ThetaData: {absent[:5]}. "
            "The background must be a subset of the ThetaData's features."
        )

    unknown = [f for f in selected if f not in set(universe)]
    if unknown:
        raise ValidationError(
            f"{len(unknown)} feature(s) are not in the background, so the enrichment "
            f"would be undefined: {unknown[:5]}"
        )

    labels = tdata.var.loc[universe, category_key]
    annotated = labels.dropna()
    annotated = annotated[annotated.astype(str).str.strip() != ""]
    if annotated.empty:
        raise ValidationError(f"No feature carries a {category_key!r} annotation")

    n_unannotated = len(universe) - len(annotated)
    if n_unannotated:
        _logger.info(
            "enrichment: %d/%d background feature(s) have no %r annotation and are "
            "excluded from the universe",
            n_unannotated,
            len(universe),
            category_key,
        )

    universe_set = set(annotated.index)
    selected_set = {f for f in selected if f in universe_set}
    if not selected_set:
        raise ValidationError(
            f"None of the {len(selected)} selected feature(s) carry a {category_key!r} "
            "annotation, so there is nothing to test"
        )

    background_size = len(universe_set)
    set_size = len(selected_set)

    rows = []
    for category, members in annotated.groupby(annotated.astype(str)).groups.items():
        member_set = set(map(str, members))
        n_in_background = len(member_set)
        if n_in_background < min_category_size:
            continue

        hits = member_set & selected_set
        n_in_set = len(hits)

        # Fisher 2x2: [[in set & in category, in set & not], [not in set & in
        # category, neither]].
        table = [
            [n_in_set, set_size - n_in_set],
            [n_in_background - n_in_set, background_size - set_size - n_in_background + n_in_set],
        ]
        odds_ratio, pvalue = stats.fisher_exact(table, alternative=alternative)

        expected = set_size * n_in_background / background_size
        fold = float(n_in_set / expected) if expected > 0 else float("nan")

        rows.append(
            {
                "category": str(category),
                "n_in_set": n_in_set,
                "n_in_background": n_in_background,
                "set_size": set_size,
                "background_size": background_size,
                "fold_enrichment": fold,
                "odds_ratio": float(odds_ratio),
                "pvalue": float(pvalue),
                "features": ",".join(sorted(hits)),
            }
        )

    if not rows:
        raise ValidationError(
            f"No {category_key!r} category has at least {min_category_size} feature(s) "
            "in the background. Lower min_category_size or use a coarser category."
        )

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result["significant"] = result["qvalue"] < alpha
    result = result.sort_values(["qvalue", "pvalue"], kind="stable").reset_index(drop=True)

    lead = [
        "category",
        "n_in_set",
        "n_in_background",
        "fold_enrichment",
        "pvalue",
        "qvalue",
        "significant",
    ]
    result = result[lead + [c for c in result.columns if c not in lead]]

    _logger.info(
        "enrichment: %d/%d %r categor(ies) significant at FDR < %g",
        int(result["significant"].sum()),
        len(result),
        category_key,
        alpha,
    )
    return result


def category_abundance(
    tdata: ThetaData,
    *,
    category_key: str,
    layer: str | None = None,
    chunk_size: int | None = None,
    agg: Literal["sum", "mean", "max"] = "sum",
    group_key: str | None = None,
    method: Literal["wilcoxon", "ttest", "welch", "kruskal"] = "wilcoxon",
    alpha: float = 0.05,
    key_added: str | None = K.CATEGORY_ABUNDANCE,
    inplace: bool = True,
) -> ThetaData:
    """Collapse features to their category and optionally test the categories.

    An alternative to :func:`enrichment` that avoids choosing a significance
    cut-off: instead of asking whether a category is over-represented among
    features you selected, it sums abundance within each category and tests
    the categories directly. That keeps effect magnitude, and a category whose
    members all shift slightly is detected even though no single member would
    pass a per-feature threshold.

    Parameters
    ----------
    tdata
        Source tdata with the category annotation in ``var``.
    category_key
        Column in ``tdata.var`` to collapse by.
    layer
        Matrix to collapse. Defaults to ``X``.
    chunk_size
        Optional maximum number of source features processed per block during
        category aggregation and an eligible independent category test.
    agg
        ``"sum"`` (default), ``"mean"`` or ``"max"``.
    group_key
        Column in ``obs`` defining the comparison. When given, differential
        abundance is run on the collapsed tdata.
    method, alpha
        Passed to :func:`~thetaverse.differential.differential_abundance`.
    key_added
        Key in the *returned* tdata's ``uns`` for the test result.
    inplace
        Also store the collapsed tdata on the source tdata's ``uns`` under
        ``f"{category_key}_assay"``, so it travels with the original.

    Returns
    -------
    ThetaData
        A new ThetaData whose features are the categories. If ``group_key`` was
        given, its ``uns[key_added]`` holds the test result.

    Raises
    ------
    ValidationError
        If the category column is missing.

    See Also
    --------
    thetaverse.taxonomy.collapse_features : the general form of the collapse step.
    """
    from ..differential._differential import differential_abundance
    from ..taxonomy._collapse import collapse_features

    if category_key not in tdata.var.columns:
        raise ValidationError(
            f"No column {category_key!r} in var. Available: {list(tdata.var.columns)}"
        )

    collapsed = collapse_features(
        tdata,
        by=category_key,
        layer=layer,
        chunk_size=chunk_size,
        agg=agg,
        name=f"{tdata.name or 'tdata'} by {category_key}",
    )
    collapsed.obs = tdata.obs.reindex(collapsed.obs_names)

    if group_key is not None:
        result = differential_abundance(
            collapsed,
            group_key=group_key,
            method=method,
            alpha=alpha,
            chunk_size=chunk_size,
            inplace=False,
        )
        collapsed.uns[key_added or "category_abundance"] = result
        collapsed.record(
            "tl.category_abundance",
            category_key=category_key,
            group_key=group_key,
            method=method,
            chunk_size=chunk_size,
            notes=f"{int(result['significant'].sum())}/{len(result)} categor(ies) significant",
        )

    if inplace:
        tdata.uns[f"{category_key}_assay"] = collapsed

    return collapsed
