"""Serializable plot specifications shared by notebooks, reports and CLI.

``PlotSpec`` is intentionally small: it records *what* to render, not a
matplotlib object.  A specification can be saved alongside an analysis and
rendered again later by the static matplotlib or optional interactive Plotly
backend.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

__all__ = ["PlotSpec", "spec"]


_TARGETS = {
    "alpha_diversity": ("downstream", "plot_alpha_diversity"),
    "alpha_group_significance": ("downstream", "plot_alpha_group_significance"),
    "beta_group_significance": ("downstream", "plot_beta_group_significance"),
    "core_metrics": ("downstream", "plot_core_metrics"),
    "core_metrics_phylogenetic": ("downstream", "plot_core_metrics_phylogenetic"),
    "ordination": ("downstream", "plot_ordination"),
    "ordination_biplot": ("downstream", "plot_ordination_biplot"),
    "pca_variance_ratio": ("downstream", "plot_pca_variance_ratio"),
    "pca_loadings": ("downstream", "plot_pca_loadings"),
    "umap": ("downstream", "plot_umap"),
    "volcano": ("downstream", "plot_volcano"),
    "ancom": ("downstream", "plot_ancom"),
    "ancombc": ("downstream", "plot_ancombc"),
    "structural_zeros": ("downstream", "plot_structural_zeros"),
    "dirmult_ttest": ("downstream", "plot_dirmult_ttest"),
    "dirmult_lme": ("downstream", "plot_dirmult_lme"),
    "hurdle_components": ("downstream", "plot_hurdle_components"),
    "cooccurrence_network": ("downstream", "plot_cooccurrence_network"),
    "abundance_bar": ("downstream", "plot_abundance_bar"),
    "distance_heatmap": ("downstream", "plot_distance_heatmap"),
    "rarefaction": ("downstream", "plot_rarefaction"),
    "beta_rarefaction": ("downstream", "plot_beta_rarefaction"),
    "composition": ("advanced", "plot_composition"),
    "sample_proportion": ("advanced", "plot_sample_proportion"),
    "taxa_barplot": ("advanced", "plot_taxa_barplot"),
    "dotplot": ("advanced", "plot_feature_dotplot"),
    "heatmap": ("advanced", "plot_feature_heatmap"),
    "feature_scores": ("advanced", "plot_feature_scores"),
    "classifier_coefficients": ("advanced", "plot_classifier_coefficients"),
    "classifier_permutation_importance": (
        "advanced",
        "plot_classifier_permutation_importance",
    ),
    "functional_profile": ("advanced", "plot_functional_profile"),
    "enrichment_dotplot": ("advanced", "plot_enrichment_dotplot"),
    "qc_summary": ("advanced", "plot_qc_summary"),
    "cross_cohort_performance": ("advanced", "plot_cross_cohort_performance"),
    "mag_quality": ("advanced", "plot_mag_quality"),
    "mimag_quality": ("advanced", "plot_mimag_quality"),
    "longitudinal_volatility": ("advanced", "plot_longitudinal_volatility"),
    "longitudinal_effects": ("advanced", "plot_longitudinal_effects"),
}


@dataclass(frozen=True)
class PlotSpec:
    """A JSON-safe description of a ThetaVerse plot."""

    kind: str
    params: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.kind not in _TARGETS:
            raise ValueError(f"Unknown plot kind {self.kind!r}; choose from {sorted(_TARGETS)}")
        object.__setattr__(self, "params", dict(self.params))

    def to_dict(self) -> dict[str, Any]:
        """Return the serialisable representation of this specification."""
        return {"kind": self.kind, "params": dict(self.params)}

    def to_json(self, path: str | Path | None = None) -> str | Path:
        """Serialise to JSON, optionally writing the JSON to ``path``."""
        try:
            encoded = json.dumps(self.to_dict(), indent=2, sort_keys=True, default=_json_default)
        except TypeError as exc:
            raise TypeError("PlotSpec parameters must be JSON-serialisable") from exc
        if path is None:
            return encoded
        destination = Path(path).expanduser()
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(encoded + "\n", encoding="utf-8")
        return destination

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> PlotSpec:
        """Construct a specification from ``{"kind": ..., "params": ...}``."""
        if "kind" not in payload:
            raise ValueError("A plot specification needs a 'kind'")
        params = payload.get("params", {})
        if not isinstance(params, Mapping):
            raise TypeError("PlotSpec 'params' must be a mapping")
        return cls(str(payload["kind"]), params)

    @classmethod
    def from_json(cls, source: str | Path) -> PlotSpec:
        """Read a specification from a JSON string or a JSON file."""
        if isinstance(source, Path):
            payload = json.loads(source.expanduser().read_text(encoding="utf-8"))
        elif isinstance(source, str):
            # Parse JSON-looking strings before attempting a filesystem
            # lookup; long JSON strings can exceed OS path limits.
            text = source.strip()
            if text.startswith(("{", "[")):
                payload = json.loads(text)
            else:
                try:
                    candidate = Path(source).expanduser()
                    payload = (
                        json.loads(candidate.read_text(encoding="utf-8"))
                        if candidate.is_file()
                        else json.loads(text)
                    )
                except OSError:
                    payload = json.loads(text)
        else:
            payload = json.loads(str(source))
        if not isinstance(payload, Mapping):
            raise TypeError("A plot specification JSON document must contain an object")
        return cls.from_dict(payload)

    def render(self, tdata: Any, *, backend: str = "matplotlib", **overrides: Any):
        """Render this specification against a ThetaData/AnnData object.

        Matplotlib is the stable backend.  The optional ``"plotly"`` backend
        renders the core ecology sections as interactive figures; it is loaded
        only when explicitly requested and never changes the saved spec.
        """
        backend_name = str(backend).strip().lower()
        module_name, function_name = _TARGETS[self.kind]
        params = dict(self.params)
        params.update(overrides)
        if backend_name == "plotly":
            from . import interactive

            return interactive.render(tdata, self.kind, **params)
        if backend_name != "matplotlib":
            raise ValueError("backend must be 'matplotlib' or 'plotly'")
        if module_name == "advanced":
            from . import advanced

            function = getattr(advanced, function_name)
        else:
            from . import downstream

            function = getattr(downstream, function_name)
        return function(tdata, **params)


def spec(kind: str, /, **params: Any) -> PlotSpec:
    """Convenience factory: ``pl.spec('ordination', color='group')``."""
    return PlotSpec(kind, params)


def _json_default(value: Any) -> Any:
    """Convert common NumPy/Pandas scalar values for PlotSpec JSON."""
    if isinstance(value, Path):
        return value.as_posix()
    if hasattr(value, "item"):
        return value.item()
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serialisable")
