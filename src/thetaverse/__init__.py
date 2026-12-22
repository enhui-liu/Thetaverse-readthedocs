"""Composable metagenomics analysis, genome catalogues and explicit provenance.

A study is one or more sample × feature tables on ``ThetaData`` /
``MuThetaData``, read in from the outputs of upstream tools. Compose ``pp`` /
the task namespaces / ``pl`` on those tables in a notebook. Genome catalogues
add scoped identities, relations and measurement coverage. Optional bridge to AnnData / MuData /
BIOM. Namespaces are imported lazily so ``import thetaverse`` stays light:

``thetaverse.data``
    :class:`~thetaverse.data.ThetaData`, its CSR-backed
    :class:`~thetaverse.data.SparseThetaData`, and
    :class:`~thetaverse.data.MuThetaData`.
``thetaverse.io``
    Readers and writers: abundance tables, object serialisation, and the
    reader registry the per-tool readers plug into.
``thetaverse.pp``
    Preprocessing: validation, filtering, normalisation, transformation.
``thetaverse.pl``
    Plotting, with optional backends loaded when their renderers are used.
``thetaverse.datasets``
    Toy tables for tutorials and smoke tests.
``thetaverse.arg``
    Resistome/virulence: ARG and VFDB readers, harmonisation, agreement.
``thetaverse.differential``
    Differential abundance: CLR/NB-GLM/ZINB/hurdle screens, ANCOM(-BC),
    Dirichlet-multinomial and paired tests.
``thetaverse.diversity``
    Community diversity: alpha/beta metrics, group significance,
    rarefaction, core metrics, PERMANOVA/ANOSIM/PERMDISP.
``thetaverse.enzyme``
    Enzyme & functional annotation: HUMAnN/eggNOG/dbCAN/Kofam readers,
    functional profiles and enrichment.
``thetaverse.integrate``
    Multi-assay integration: merge, batch effects, cross-assay statistics,
    sample aggregation.
``thetaverse.longitudinal``
    Longitudinal / repeated-measures models.
``thetaverse.mag``
    Metagenome-assembled genomes: Bakta/CoverM readers, quality, expression.
``thetaverse.ml``
    Classification & biomarker discovery.
``thetaverse.network``
    Co-occurrence networks.
``thetaverse.ordination``
    Ordination & embeddings: PCA/PCoA/NMDS, UMAP/spectral, neighbour graphs
    and graph clustering.
``thetaverse.phylogeny``
    Phylogenetics & evolution: trees, UniFrac/Faith's PD, iTOL export.
``thetaverse.plasmid``
    Plasmids & mobile elements: PlasmidFinder/geNomad readers.
``thetaverse.strain``
    Strain profiling: inStrain/StrainScan readers and strain statistics.
``thetaverse.taxonomy``
    Taxonomic profiling: MetaPhlAn/GTDB-Tk/CAMI/NCBI readers, ranks,
    collapsing.
``thetaverse.core``
    Data model (:class:`~thetaverse.core.ThetaData`,
    :class:`~thetaverse.core.MuThetaData`), settings and provenance.

Example
-------
>>> import thetaverse as tv
>>> tdata = tv.datasets.toy_taxonomy()                         # doctest: +SKIP
>>> tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)   # doctest: +SKIP
>>> tv.diversity.alpha_diversity(tdata, metric="shannon")      # doctest: +SKIP
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

from ._version import (
    __description__,
    __design_principles__,
    __ecosystem__,
    __version__,
)

_SUBMODULES = frozenset(
    {
        "arg",
        "core",
        "data",
        "datasets",
        "differential",
        "diversity",
        "enzyme",
        "external",
        "workflows",
        "capabilities",
        "integrate",
        "io",
        "longitudinal",
        "mag",
        "ml",
        "network",
        "ordination",
        "phylogeny",
        "pl",
        "plasmid",
        "pp",
        "strain",
        "taxonomy",
        "taxon",
        "function",
        "cazyme",
        "mge",
        "vf",
        "bgc",
        "defense",
        "catalogue",
        "metadata",
        "stats",
        "plotting",
        "workflow",
    }
)

#: Symbols re-exported from ``core`` for a convenient top level.
_TOP_LEVEL_EXPORTS = frozenset(
    {
        "ThetaData",
        "SparseThetaData",
        "MuThetaData",
        "Artifact",
        "ThetaDataLike",
        "accepts_anndata",
        "is_anndata",
        "coerce_tdata",
        "normalize_assay_type",
        "get_alpha_diversity",
        "get_alpha_group_significance",
        "get_ancom",
        "get_ancombc",
        "get_ancombc_global",
        "get_dirmult_lme",
        "get_generalized_mixed_effects",
        "get_generalized_mixed_effects_screen",
        "get_nonlinear_mixed_effects",
        "get_time_varying_exposure_effects",
        "get_prospective_cohort_classification",
        "get_predefined_split_classification",
        "get_classifier_model",
        "get_classifier_predictions",
        "get_classifier_permutation_importance",
        "get_feature_scores",
        "get_dirmult_ttest",
        "get_structural_zeros",
        "get_beta_group_significance",
        "get_ordination",
        "get_differential_abundance",
        "get_rank_features_groups",
        "get_distance",
        "get_permdisp",
        "get_uns_frame",
        "keys",
    }
)

__all__ = [
    "__version__",
    "__description__",
    "__ecosystem__",
    "__design_principles__",
    "ThetaData",
    "SparseThetaData",
    "MuThetaData",
    "Artifact",
    "ThetaDataLike",
    "accepts_anndata",
    "is_anndata",
    "coerce_tdata",
    "normalize_assay_type",
    "get_alpha_diversity",
    "get_alpha_group_significance",
    "get_ancom",
    "get_ancombc",
    "get_ancombc_global",
    "get_dirmult_ttest",
    "get_dirmult_lme",
    "get_generalized_mixed_effects",
    "get_generalized_mixed_effects_screen",
    "get_nonlinear_mixed_effects",
    "get_time_varying_exposure_effects",
    "get_prospective_cohort_classification",
    "get_predefined_split_classification",
    "get_classifier_model",
    "get_classifier_predictions",
    "get_classifier_permutation_importance",
    "get_feature_scores",
    "get_structural_zeros",
    "get_beta_group_significance",
    "get_ordination",
    "get_differential_abundance",
    "get_rank_features_groups",
    "get_distance",
    "get_permdisp",
    "get_uns_frame",
    "keys",
    "arg",
    "core",
    "data",
    "datasets",
    "differential",
    "diversity",
    "enzyme",
    "external",
    "workflows",
    "capabilities",
    "integrate",
    "io",
    "longitudinal",
    "mag",
    "ml",
    "network",
    "ordination",
    "phylogeny",
    "pl",
    "plasmid",
    "pp",
    "settings",
    "strain",
    "taxonomy",
    "taxon",
    "function",
    "cazyme",
    "mge",
    "vf",
    "bgc",
    "defense",
    "catalogue",
    "metadata",
    "stats",
    "plotting",
    "workflow",
]


def __getattr__(name: str) -> Any:
    """Import public submodules and top-level symbols on first access (:pep:`562`)."""
    if name in _SUBMODULES:
        module = importlib.import_module(f"{__name__}.{name}")
        globals()[name] = module
        return module
    if name == "settings":
        from .core.config import settings as _settings

        globals()["settings"] = _settings
        return _settings
    if name in _TOP_LEVEL_EXPORTS:
        from . import core as _core

        value = getattr(_core, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)


if TYPE_CHECKING:  # pragma: no cover - import-time only for type checkers
    from . import (
        arg,
        bgc,
        capabilities,
        catalogue,
        cazyme,
        core,
        data,
        datasets,
        defense,
        differential,
        diversity,
        enzyme,
        external,
        function,
        integrate,
        io,
        longitudinal,
        mag,
        metadata,
        mge,
        ml,
        network,
        ordination,
        phylogeny,
        pl,
        plasmid,
        pp,
        strain,
        taxon,
        taxonomy,
        vf,
        workflows,
    )
    from .core import (
        Artifact,
        MuThetaData,
        SparseThetaData,
        ThetaData,
        ThetaDataLike,
        accepts_anndata,
        coerce_tdata,
        get_alpha_diversity,
        get_alpha_group_significance,
        get_ancom,
        get_ancombc,
        get_ancombc_global,
        get_beta_group_significance,
        get_classifier_model,
        get_classifier_permutation_importance,
        get_classifier_predictions,
        get_differential_abundance,
        get_dirmult_lme,
        get_dirmult_ttest,
        get_distance,
        get_feature_scores,
        get_generalized_mixed_effects,
        get_generalized_mixed_effects_screen,
        get_nonlinear_mixed_effects,
        get_ordination,
        get_permdisp,
        get_predefined_split_classification,
        get_prospective_cohort_classification,
        get_rank_features_groups,
        get_structural_zeros,
        get_time_varying_exposure_effects,
        get_uns_frame,
        is_anndata,
        keys,
        normalize_assay_type,
    )
    from .core.config import settings
