"""Simplified GTDB-Tk subtree rendering for ``thetaverse``.

This module now follows the same high-level flow as the implementation
under ``src``:

1. Parse GTDB-Tk summary / ANI / placement outputs.
2. Select focal bins and nearby references from the summary table.
3. Pick a GTDB backbone tree or class tree.
4. Extract a local subtree, annotate it with taxonomy / ANI / metadata,
   and render a single SVG with an embedded legend.

Compared with the previous implementation, this removes most of the
custom MAG/reference expansion code and keeps only a thin compatibility
layer for the existing CLI entry points.
"""

from __future__ import annotations

import contextlib
import csv
import gzip
import hashlib
import json
import math
import os
import re
import tempfile
import xml.etree.ElementTree as ET
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd

from .base_plot import (
    ANI_BLUE_PALETTE,
    IDENTITY_COLORS,
    lighten_color,
    make_tree_style,
    phylum_to_color,
    sample_palette,
)

DEFAULT_MAX_LEAVES = 100


def _strip_extensions(name: str) -> str:
    lower = name.lower()
    for ext in (
        ".fna.gz",
        ".fa.gz",
        ".fasta.gz",
        ".fna",
        ".fa",
        ".fasta",
        ".gz",
        ".zip",
        ".tar.gz",
        ".tgz",
    ):
        if lower.endswith(ext):
            return name[: -len(ext)]
    return name


def _normalize_id(raw: Any) -> str:
    if raw is None:
        return ""
    return _strip_extensions(Path(str(raw)).name.strip())


def _normalize_core_gtdb_id(raw: Any) -> str:
    if raw is None:
        return ""
    text = str(raw).strip()
    match = re.search(r"(GC[AF]_\d+\.\d+)", text)
    if match:
        return match.group(1)
    return _strip_extensions(re.sub(r"^(RS_|GB_)", "", text))


def _extract_leaf_accession(raw: Any) -> str:
    text = _normalize_id(raw)
    for prefix in ("RS_", "GB_"):
        if text.startswith(prefix):
            return text[len(prefix) :]
    return text


def _is_missing(value: Any) -> bool:
    if value is None:
        return True
    text = str(value).strip()
    return text == "" or text.lower() == "nan" or text.upper() == "N/A"


def _to_float(value: Any) -> float | None:
    if _is_missing(value):
        return None
    try:
        return float(str(value).rstrip("%"))
    except Exception:
        return None


def _extract_rank(taxonomy: str, prefix: str) -> str:
    if not taxonomy:
        return ""
    for token in [part.strip() for part in str(taxonomy).split(";") if part.strip()]:
        if token.startswith(prefix):
            return token[len(prefix) :]
    return ""


def _extract_phylum(taxonomy: str) -> str:
    phylum = _extract_rank(taxonomy, "p__")
    if phylum:
        return phylum
    parts = [part.strip() for part in str(taxonomy).split(";") if part.strip()]
    if not parts:
        return ""
    candidate = parts[0]
    if candidate.startswith(("d__", "k__", "p__")) and "__" in candidate:
        candidate = candidate.split("__", 1)[1]
    return candidate


def _extract_genus(taxonomy: str) -> str:
    genus = _extract_rank(taxonomy, "g__")
    if genus:
        return genus
    for token in reversed([part.strip() for part in str(taxonomy).split(";") if part.strip()]):
        if "__" not in token:
            return token
    return ""


def _prepare_qt_env() -> None:
    if not os.environ.get("DISPLAY") and not os.environ.get("QT_QPA_PLATFORM"):
        os.environ["QT_QPA_PLATFORM"] = "offscreen"
    with contextlib.suppress(Exception):
        import PyQt5  # type: ignore  # noqa: F401


def _find_files(out_dir: str, patterns: Sequence[str]) -> list[str]:
    found: list[str] = []
    for pattern in patterns:
        found.extend(str(path) for path in Path(out_dir).rglob(pattern) if path.is_file())
    return sorted(set(found))


def _find_summary_files(out_dir: str) -> list[str]:
    return _find_files(out_dir, ["*summary.tsv", "*summary*.tsv"])


def _load_summary_table(gtdb_out_dir: str) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for path in _find_summary_files(gtdb_out_dir):
        try:
            df = pd.read_csv(path, sep="\t", header=0, dtype=str)
        except Exception:
            continue
        if not df.empty:
            frames.append(df)
    if not frames:
        raise FileNotFoundError(f"No GTDB-Tk summary files found under: {gtdb_out_dir}")
    return pd.concat(frames, ignore_index=True)


def parse_ani_outputs(out_dir: str) -> dict[str, list[dict[str, Any]]]:
    out: dict[str, list[dict[str, Any]]] = {}
    for path in _find_files(out_dir, ["*ani*.tsv", "*ANI*.tsv"]):
        try:
            df = pd.read_csv(path, sep="\t", header=0, dtype=str)
        except Exception:
            continue
        ani_cols = [
            column
            for column in df.columns
            if any(key in column.lower() for key in ("ani", "identity", "pct"))
        ]
        id_cols = [
            column
            for column in df.columns
            if any(key in column.lower() for key in ("query", "reference", "genome", "seq"))
        ]
        if not ani_cols or len(id_cols) < 2:
            if df.shape[1] < 3:
                continue
            id_a, id_b, ani_col = df.columns[0], df.columns[1], df.columns[2]
        else:
            id_a, id_b, ani_col = id_cols[0], id_cols[1], ani_cols[0]
        for _, row in df.iterrows():
            a = _normalize_id(row.get(id_a))
            b = _normalize_id(row.get(id_b))
            ani_val = _to_float(row.get(ani_col))
            if not a or not b or ani_val is None:
                continue
            out.setdefault(a, []).append({"other": b, "ani": ani_val})
            out.setdefault(b, []).append({"other": a, "ani": ani_val})
    return out


def parse_placement_outputs(out_dir: str) -> dict[str, list[dict[str, Any]]]:
    out: dict[str, list[dict[str, Any]]] = {}
    for path in _find_files(out_dir, ["*.jplace", "*placement*.tsv", "*placements*.tsv"]):
        if path.lower().endswith(".jplace"):
            try:
                with Path(path).open(encoding="utf-8") as handle:
                    payload = json.load(handle)
            except Exception:
                continue
            for placement in payload.get("placements", []):
                names = placement.get("n") or placement.get("nm") or []
                best = None
                candidates = placement.get("p") or []
                if candidates and isinstance(candidates, list):
                    best = candidates[0]
                for name in names:
                    if isinstance(name, list):
                        name = name[0]
                    key = _normalize_id(name)
                    if key:
                        out.setdefault(key, []).append(
                            {"jplace": Path(path).name, "placement": best}
                        )
            continue

        try:
            df = pd.read_csv(path, sep="\t", header=0, dtype=str)
        except Exception:
            continue
        name_col = None
        place_col = None
        for column in df.columns:
            low = column.lower()
            if name_col is None and any(key in low for key in ("query", "name", "sequence", "seq")):
                name_col = column
            if place_col is None and any(
                key in low for key in ("placement", "edge", "like", "likelihood")
            ):
                place_col = column
        if name_col is None:
            continue
        for _, row in df.iterrows():
            key = _normalize_id(row.get(name_col))
            if key:
                out.setdefault(key, []).append(
                    {"file": Path(path).name, "placement": row.get(place_col)}
                )
    return out


def parse_gtdbtk_outputs(out_dir: str) -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    for summary_path in _find_summary_files(out_dir):
        try:
            df = pd.read_csv(summary_path, sep="\t", header=0, dtype=str)
        except Exception:
            continue
        if df.empty:
            continue
        id_col = None
        tax_col = None
        closest_ref_col = None
        closest_ani_col = None
        for column in df.columns:
            low = column.lower()
            if id_col is None and (
                "user_genome" in low or ("genome" in low and "closest" not in low)
            ):
                id_col = column
            if (
                tax_col is None
                and "classification" in low
                and "method" not in low
                and "note" not in low
            ):
                tax_col = column
            if closest_ref_col is None and "closest_genome_reference" in low:
                closest_ref_col = column
            if closest_ani_col is None and "closest_genome_ani" in low:
                closest_ani_col = column
        if id_col is None or tax_col is None:
            continue
        for _, row in df.iterrows():
            genome_id = str(row.get(id_col, "")).strip()
            if not genome_id:
                continue
            entry: dict[str, Any] = {
                "taxonomy": str(row.get(tax_col, "") or ""),
                "source_file": Path(summary_path).name,
            }
            if closest_ref_col is not None and closest_ani_col is not None:
                ref_id = row.get(closest_ref_col)
                ani_val = _to_float(row.get(closest_ani_col))
                if not _is_missing(ref_id) and ani_val is not None:
                    entry["ani_summary"] = [{"other": ref_id, "ani": ani_val}]
            results[genome_id] = entry

    ani_map = parse_ani_outputs(out_dir)
    placement_map = parse_placement_outputs(out_dir)
    for genome_id, entry in results.items():
        key = _normalize_id(genome_id)
        if key in ani_map:
            entry["ani"] = ani_map[key]
        if key in placement_map:
            entry["placement"] = placement_map[key]
    return results


def load_gtdb_results(out_dir: str | Path) -> dict[str, dict[str, Any]]:
    normalized: dict[str, dict[str, Any]] = {}
    for genome_id, info in parse_gtdbtk_outputs(str(out_dir)).items():
        normalized[_normalize_id(genome_id)] = dict(info)
    return normalized


def _default_reference_taxonomy_path() -> Path | None:
    repo_root = Path(__file__).resolve().parents[2]
    for path in (
        repo_root / "gtdb_data" / "taxonomy" / "gtdb_taxonomy.tsv",
        repo_root / "gtdb_data" / "taxonomy" / "gtdb_taxonomy.tsv.gz",
    ):
        if path.exists():
            return path
    return None


def _load_gtdb_reference_taxonomy(base_dir: str | Path | None = None) -> dict[str, str]:
    if base_dir is None:
        path = _default_reference_taxonomy_path()
    else:
        base = Path(base_dir)
        if base.is_file():
            path = base
        else:
            path = base / "gtdb_taxonomy.tsv"
            if not path.exists():
                gz_path = base / "gtdb_taxonomy.tsv.gz"
                path = gz_path if gz_path.exists() else None
    if path is None or not path.exists():
        return {}

    mapping: dict[str, str] = {}
    with (
        gzip.open(path, "rt", encoding="utf-8", errors="ignore")
        if path.suffix.lower() == ".gz"
        else path.open("rt", encoding="utf-8", errors="ignore")
    ) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or "\t" not in line:
                continue
            leaf_id, taxonomy = line.split("\t", 1)
            key = _normalize_id(leaf_id)
            acc = _extract_leaf_accession(leaf_id)
            if key:
                mapping[key] = taxonomy
            if acc:
                mapping[acc] = taxonomy
    return mapping


def _select_ani_value(ani_hits: list[dict[str, Any]], reference: str | None = None) -> float | None:
    if not ani_hits:
        return None
    reference_key = _normalize_id(reference) if reference else None
    best: float | None = None
    for hit in ani_hits:
        other = _normalize_id(hit.get("other"))
        ani_val = _to_float(hit.get("ani"))
        if ani_val is None:
            continue
        if reference_key is not None and other != reference_key:
            continue
        if best is None or ani_val > best:
            best = ani_val
    if best is None and reference_key is not None:
        for hit in ani_hits:
            ani_val = _to_float(hit.get("ani"))
            if ani_val is not None and (best is None or ani_val > best):
                best = ani_val
    return best


def _ani_to_color(ani: float | None) -> str:
    if ani is None:
        return "#f5f5f5"
    value = max(0.0, min(100.0, float(ani)))
    return sample_palette(ANI_BLUE_PALETTE, (value - 90.0) / 10.0, 0.0, 1.0)


def _svg_face_cache_dir() -> Path:
    path = Path(tempfile.gettempdir()) / "thetaverse_svg_faces"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _svg_face_path(key: str, svg_text: str) -> str:
    digest = hashlib.md5(f"{key}:{svg_text}".encode()).hexdigest()
    path = _svg_face_cache_dir() / f"{digest}.svg"
    if not path.exists():
        path.write_text(svg_text, encoding="utf-8")
    return str(path)


def _ani_bar_face(ani: float | None, width: int = 78, height: int = 12):
    from ete3 import faces  # type: ignore

    ani_value = 0.0 if ani is None else max(90.0, min(100.0, float(ani)))
    line_x = 2 + ((95.0 - 90.0) / 10.0) * max(1, width - 4)
    marker_x = 2 + ((ani_value - 90.0) / 10.0) * max(1, width - 4)
    fill = _ani_to_color(ani_value if ani is not None else None)
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<defs>
  <linearGradient id="ani_grad" x1="0%" y1="0%" x2="100%" y2="0%">
    <stop offset="0%" stop-color="#e7f1fb"/>
    <stop offset="50%" stop-color="#8CB9E1"/>
    <stop offset="100%" stop-color="#123E7A"/>
  </linearGradient>
</defs>
<rect x="1" y="2" rx="2" ry="2" width="{width - 2}" height="{height - 4}" fill="url(#ani_grad)" stroke="#9aa7b2" stroke-width="0.6"/>
<rect x="1" y="2" rx="2" ry="2" width="{max(1.0, marker_x - 1):.2f}" height="{height - 4}" fill="{fill}" fill-opacity="0.35" stroke="none"/>
<line x1="{line_x:.2f}" y1="1" x2="{line_x:.2f}" y2="{height - 1}" stroke="#8b1e3f" stroke-width="0.9" stroke-dasharray="1.4,1.4"/>
<line x1="{marker_x:.2f}" y1="1.5" x2="{marker_x:.2f}" y2="{height - 1.5}" stroke="#1a1a1a" stroke-width="0.9"/>
</svg>'''
    return faces.ImgFace(
        _svg_face_path(f"ani-{ani_value:.2f}-{width}-{height}", svg), width=width, height=height
    )


def _identity_symbol_face(color: str, shape: str = "star", size: int = 12):
    from ete3 import faces  # type: ignore

    # simple star or diamond glyph as SVG
    if shape == "diamond":
        svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}"><polygon points="{size / 2},2 {size - 2},{size / 2} {size / 2},{size - 2} 2,{size / 2}" fill="{color}" stroke="#111111" stroke-width="0.6"/></svg>'''
    else:
        # 5-pointed star approximate
        cx = size / 2.0
        cy = size / 2.0
        r_outer = size * 0.45
        r_inner = r_outer * 0.45
        points = []
        for i in range(10):
            angle = (i * 36.0 - 90.0) * math.pi / 180.0
            r = r_outer if i % 2 == 0 else r_inner
            x = cx + r * math.cos(angle)
            y = cy + r * math.sin(angle)
            points.append(f"{x:.2f},{y:.2f}")
        pts = " ".join(points)
        svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}"><polygon points="{pts}" fill="{color}" stroke="#111111" stroke-width="0.6"/></svg>'''
    return faces.ImgFace(
        _svg_face_path(f"ident-{color}-{shape}-{size}", svg), width=size, height=size
    )


def _binary_presence_face(present: bool, radius: int = 4):
    from ete3 import faces  # type: ignore

    if not present:
        return None
    width = radius * 2 + 4
    height = radius * 2 + 4
    center = radius + 2
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<circle cx="{center}" cy="{center}" r="{radius}" fill="#3a3a3a" fill-opacity="0.9" stroke="#222222" stroke-width="0.6"/>
</svg>'''
    return faces.ImgFace(_svg_face_path(f"presence-{radius}", svg), width=width, height=height)


def _bubble_face(value: float | None, vmax: float, fill: str = "#6E97B8"):
    from ete3 import faces  # type: ignore

    if value is None or value <= 0:
        return None
    norm = 0.3 if vmax <= 0 else max(0.15, min(1.0, math.sqrt(value / vmax)))
    radius = 3.0 + 6.0 * norm
    size = math.ceil(radius * 2 + 6)
    center = size / 2.0
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}">
<circle cx="{center:.2f}" cy="{center:.2f}" r="{radius:.2f}" fill="{fill}" fill-opacity="0.7" stroke="#5a6a78" stroke-width="0.7"/>
</svg>'''
    return faces.ImgFace(
        _svg_face_path(f"bubble-{fill}-{radius:.2f}", svg), width=size, height=size
    )


def _bootstrap_face(level: str):
    from ete3 import faces  # type: ignore

    if level == "solid":
        svg = """<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10" viewBox="0 0 10 10"><circle cx="5" cy="5" r="2.5" fill="#111111" stroke="#111111" stroke-width="0.6"/></svg>"""
    else:
        svg = """<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10" viewBox="0 0 10 10"><circle cx="5" cy="5" r="2.8" fill="#ffffff" stroke="#111111" stroke-width="0.8"/></svg>"""
    return faces.ImgFace(_svg_face_path(f"bootstrap-{level}", svg), width=10, height=10)


def _clean_taxonomy_token(token: str) -> str:
    token = str(token or "").strip()
    if not token:
        return ""
    if "__" in token:
        token = token.split("__", 1)[1]
    return token.strip()


def _format_taxonomy_label(taxonomy: str) -> tuple[str, bool]:
    tokens = [
        _clean_taxonomy_token(part)
        for part in str(taxonomy).split(";")
        if _clean_taxonomy_token(part)
    ]
    genus = _extract_genus(taxonomy)
    species = _extract_rank(taxonomy, "s__")
    species = _clean_taxonomy_token(species)
    if genus and species:
        species_tail = species
        if species.lower().startswith(genus.lower() + " "):
            species_tail = species[len(genus) :].strip()
        label = f"{genus} {species_tail}".strip()
        return label, True
    if genus:
        return genus, True
    if tokens:
        return tokens[-1], False
    return "", False


def _load_metadata_tsv(path: str | Path | None) -> dict[str, dict[str, Any]]:
    if path is None:
        return {}
    metadata_path = Path(path)
    if not metadata_path.is_file():
        return {}
    sep = "\t" if metadata_path.suffix.lower() in {".tsv", ".txt"} else ","
    with metadata_path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=sep)
        rows = list(reader)
    out: dict[str, dict[str, Any]] = {}
    for row in rows:
        raw_id = row.get("id") or row.get("bin_id") or row.get("genome_id") or row.get("bin")
        if raw_id:
            normalized = _normalize_id(raw_id)
            core = _normalize_core_gtdb_id(raw_id)
            payload = dict(row)
            if normalized:
                out[normalized] = payload
            if core:
                out[core] = payload
    return out


def _load_tree(tree_file: str):
    try:
        from ete3 import Tree  # type: ignore
    except Exception as exc:
        raise RuntimeError("GTDB subtree plotting requires ete3 to be installed") from exc
    try:
        return Tree(tree_file)
    except Exception:
        return Tree(tree_file, format=1, quoted_node_names=True)


def annotate_tree_with_gtdb(
    tree,
    results: dict[str, dict[str, Any]],
    ani_reference: str | None = None,
    metadata: dict[str, dict[str, Any]] | None = None,
) -> None:
    from ete3 import NodeStyle, TextFace, faces  # type: ignore

    ref_tax = _load_gtdb_reference_taxonomy(Path("gtdb_data") / "taxonomy")
    taxonomy_map: dict[str, str] = {}
    for key, info in results.items():
        taxonomy = str(info.get("taxonomy") or "").strip()
        if taxonomy:
            taxonomy_map[key] = taxonomy
    for key, taxonomy in ref_tax.items():
        taxonomy_map.setdefault(key, taxonomy)

    phylum_leaves: dict[str, list[Any]] = {}
    for leaf in tree.iter_leaves():
        key = _normalize_id(leaf.name)
        core = _normalize_core_gtdb_id(leaf.name)
        info = results.get(key) or results.get(core) or {}
        taxonomy = (
            taxonomy_map.get(key) or taxonomy_map.get(core) or str(info.get("taxonomy") or "")
        )
        if not taxonomy and not info:
            continue

        try:
            style = leaf._get_style()  # type: ignore[attr-defined]
        except Exception:
            style = None
        if style is None:
            style = NodeStyle()

        phylum = _extract_phylum(taxonomy)
        strip_color = phylum_to_color(phylum)
        phylum_leaves.setdefault(phylum, []).append(leaf)
        style["hz_line_color"] = "#d3d3d3"
        style["vt_line_color"] = "#d3d3d3"
        style["hz_line_width"] = 1
        style["vt_line_width"] = 1

        strip = faces.RectFace(width=36, height=12, fgcolor=strip_color, bgcolor=strip_color)
        strip.opacity = 0.7
        strip.margin_left = 28
        strip.margin_right = 6
        leaf.add_face(strip, column=0, position="aligned")
        if taxonomy:
            display_label, italic = _format_taxonomy_label(taxonomy)
            label = TextFace(
                display_label or taxonomy,
                fsize=10,
                ftype="Arial",
                fstyle="italic" if italic else "normal",
                fgcolor="#202020",
            )
            label.margin_left = 4
            label.margin_right = 8
            leaf.add_face(label, column=1, position="aligned")

        ani_hits = info.get("ani") or info.get("ani_summary") or []
        ani_val = _select_ani_value(ani_hits, reference=ani_reference)
        if ani_val is not None:
            ani_face = _ani_bar_face(ani_val)
            ani_face.margin_left = 2
            ani_face.margin_right = 4
            leaf.add_face(ani_face, column=2, position="aligned")
            value_face = TextFace(f"{ani_val:.1f}%", fsize=8, ftype="Arial", fgcolor="#555555")
            value_face.margin_left = 3
            value_face.margin_right = 6
            leaf.add_face(value_face, column=3, position="aligned")

        meta = (metadata.get(key) or metadata.get(core) or {}) if metadata is not None else {}
        if meta:
            meta_col = 4 if ani_val is not None else 2
            genome_size = _to_float(meta.get("genome_size"))
            if genome_size is not None:
                mbp = max(0.0, genome_size / 1e6)
                bubble = _bubble_face(mbp, vmax=10.0, fill="#A5BFD4")
                if bubble is not None:
                    bubble.margin_left = 2
                    bubble.margin_right = 4
                    leaf.add_face(bubble, column=meta_col, position="aligned")
                size_face = TextFace(f"{mbp:.1f} Mb", fsize=8, ftype="Arial", fgcolor="#666666")
                size_face.margin_right = 6
                leaf.add_face(size_face, column=meta_col + 1, position="aligned")
            has_gene = meta.get("has_gene")
            if has_gene is not None:
                present = str(has_gene).strip().lower() in {"1", "true", "yes", "y"}
                marker = _binary_presence_face(present)
                if marker is not None:
                    marker.margin_left = 2
                    marker.margin_right = 2
                    leaf.add_face(marker, column=meta_col + 2, position="aligned")

        if info.get("placement"):
            style["hz_line_width"] = 1
            style["vt_line_width"] = 1
        leaf.set_style(style)

    from ete3 import NodeStyle as _NodeStyle  # type: ignore

    for phylum, leaves in phylum_leaves.items():
        if not phylum or len(leaves) < 2:
            continue
        color = phylum_to_color(phylum)
        if color == "#e0e0e0":
            continue
        try:
            clade = tree.get_common_ancestor(leaves)
        except Exception:
            continue
        try:
            style = clade._get_style()  # type: ignore[attr-defined]
        except Exception:
            style = None
        if style is None:
            style = _NodeStyle()
        style["bgcolor"] = lighten_color(color, factor=0.82)
        clade.set_style(style)


def _add_support_markers(tree, min_support: float = 0.7) -> None:
    for node in tree.traverse():
        if node.is_leaf():
            continue
        value = getattr(node, "support", None)
        if value is None:
            try:
                value = float(getattr(node, "name", ""))
            except Exception:
                continue
        try:
            support = float(value)
        except Exception:
            continue
        if support > 1.0:
            support = support / 100.0
        if support < min_support:
            continue
        marker = _bootstrap_face("solid" if support >= 0.95 else "hollow")
        marker.margin_left = -2
        marker.margin_right = 0
        node.add_face(marker, column=0, position="branch-right")


def _load_tree_mapping(dir_path: str) -> pd.DataFrame:
    path = Path(dir_path) / "classify" / "gtdbtk.bac120.tree.mapping.tsv"
    if not path.exists():
        return pd.DataFrame(columns=["user_genome", "class_tree_mapped"])
    df = pd.read_csv(path, sep="\t", dtype=str)
    if not df.empty and "user_genome" in df.columns:
        df["user_genome"] = df["user_genome"].map(_normalize_id)
    return df


def _class_tree_path(dir_path: str, tree_id: str | int) -> Path | None:
    path = Path(dir_path) / "classify" / f"gtdbtk.bac120.classify.tree.{tree_id}.tree"
    return path if path.exists() else None


def _backbone_tree_path(dir_path: str) -> Path | None:
    base = Path(dir_path)
    for candidate in (
        base / "classify" / "gtdbtk.backbone.bac120.classify.tree",
        base / "gtdbtk.backbone.bac120.classify.tree",
    ):
        if candidate.exists():
            return candidate
    candidates = sorted((base / "classify").glob("gtdbtk*.tree"))
    for candidate in candidates:
        if "backbone" in candidate.name:
            return candidate
    return candidates[-1] if candidates else None


def discover_tree_for_targets(
    dir_path: str, target_ids: Sequence[str], prefer_class_tree: bool = True
) -> Path:
    target_norm = [_normalize_id(target) for target in target_ids if _normalize_id(target)]
    if not target_norm:
        raise ValueError("No target IDs were provided")
    if prefer_class_tree:
        mapping = _load_tree_mapping(dir_path)
        if not mapping.empty and "class_tree_mapped" in mapping.columns:
            subset = mapping[mapping["user_genome"].isin(target_norm)]
            class_ids = sorted(
                {str(x) for x in subset["class_tree_mapped"].dropna().tolist() if str(x).strip()}
            )
            if len(class_ids) == 1:
                tree_path = _class_tree_path(dir_path, class_ids[0])
                if tree_path is not None:
                    return tree_path
    backbone = _backbone_tree_path(dir_path)
    if backbone is None:
        raise FileNotFoundError(f"No GTDB backbone tree found under: {dir_path}")
    return backbone


def group_targets_by_class_tree(dir_path: str, target_ids: Sequence[str]) -> dict[str, list[str]]:
    mapping = _load_tree_mapping(dir_path)
    if mapping.empty or "class_tree_mapped" not in mapping.columns:
        return {
            "backbone": sorted(
                {_normalize_id(target) for target in target_ids if _normalize_id(target)}
            )
        }
    target_norm = {_normalize_id(target) for target in target_ids if _normalize_id(target)}
    subset = mapping[mapping["user_genome"].isin(target_norm)].copy()
    groups: dict[str, list[str]] = {}
    for tree_id, group in subset.groupby("class_tree_mapped"):
        key = str(tree_id) if pd.notna(tree_id) and str(tree_id).strip() else "backbone"
        groups[key] = sorted(group["user_genome"].dropna().astype(str).unique().tolist())
    missing = sorted(target_norm - set(subset["user_genome"].dropna().astype(str).tolist()))
    if missing:
        groups.setdefault("backbone", []).extend(missing)
        groups["backbone"] = sorted(set(groups["backbone"]))
    return groups


def _select_subtree_targets(
    gtdb_out: str, max_leaves: int = DEFAULT_MAX_LEAVES, focal_bins: Sequence[str] | None = None
) -> tuple[list[str], list[str], dict[str, str | None]]:
    max_leaves = max(10, int(max_leaves))
    bins_quota = max(1, round(max_leaves * 0.7))
    df_all = _load_summary_table(gtdb_out)

    user_col = None
    classification_col = None
    closest_ref_col = None
    closest_tax_col = None
    other_refs_col = None
    for column in df_all.columns:
        low = column.lower()
        if user_col is None and (
            "user_genome" in low or low == "user" or ("genome" in low and "closest" not in low)
        ):
            user_col = column
        if (
            classification_col is None
            and "classification" in low
            and "method" not in low
            and "note" not in low
        ):
            classification_col = column
        if closest_ref_col is None and (
            "closest_genome_reference" in low or ("closest" in low and "reference" in low)
        ):
            closest_ref_col = column
        if closest_tax_col is None and (
            "closest_genome_taxonomy" in low or ("closest" in low and "taxonomy" in low)
        ):
            closest_tax_col = column
        if other_refs_col is None and "other_related_references" in low:
            other_refs_col = column
    if user_col is None:
        user_col = df_all.columns[0]

    focal_set = {_normalize_id(target) for target in (focal_bins or []) if _normalize_id(target)}
    bins: list[str] = []
    bin_taxonomy: dict[str, str] = {}
    bin_genus: dict[str, str] = {}
    bin_family: dict[str, str] = {}
    bin_order: dict[str, str] = {}
    bin_closest_ref: dict[str, str | None] = {}

    for _, row in df_all.iterrows():
        bin_id = _normalize_id(row.get(user_col))
        if not bin_id or bin_id.lower() == "nan":
            continue
        if focal_set and bin_id not in focal_set:
            continue
        if bin_id in bin_taxonomy:
            continue
        taxonomy = (
            str(row.get(classification_col, "") or "") if classification_col is not None else ""
        )
        bins.append(bin_id)
        bin_taxonomy[bin_id] = taxonomy
        bin_genus[bin_id] = _extract_rank(taxonomy, "g__") or "unclassified"
        bin_family[bin_id] = _extract_rank(taxonomy, "f__")
        bin_order[bin_id] = _extract_rank(taxonomy, "o__")
        if closest_ref_col is not None and not _is_missing(row.get(closest_ref_col)):
            bin_closest_ref[bin_id] = _extract_leaf_accession(row.get(closest_ref_col))
        else:
            bin_closest_ref[bin_id] = None

    if not bins:
        raise RuntimeError(
            "No focal bins found in GTDB summary; check --targets or summary contents."
        )

    if len(bins) <= bins_quota:
        selected_bins = list(bins)
    else:
        by_genus: dict[str, list[str]] = {}
        for bin_id in bins:
            by_genus.setdefault(bin_genus.get(bin_id) or "unclassified", []).append(bin_id)
        selected_bins = []
        indices = dict.fromkeys(by_genus, 0)
        genera = sorted(by_genus)
        while len(selected_bins) < bins_quota:
            progressed = False
            for genus in genera:
                index = indices[genus]
                genus_bins = by_genus[genus]
                if index < len(genus_bins):
                    selected_bins.append(genus_bins[index])
                    indices[genus] = index + 1
                    progressed = True
                    if len(selected_bins) >= bins_quota:
                        break
            if not progressed:
                break

    available_for_refs = max(0, max_leaves - len(selected_bins))
    ref_info: dict[str, dict[str, Any]] = {}
    for _, row in df_all.iterrows():
        bin_id = _normalize_id(row.get(user_col))
        if bin_id not in selected_bins:
            continue

        def add_ref(
            ref_id: Any, label: str | None, ani_val: float | None, *, source_bin: str = bin_id
        ) -> None:
            accession = _extract_leaf_accession(ref_id)
            if not accession:
                return
            entry = ref_info.setdefault(
                accession,
                {
                    "ani_max": None,
                    "is_type": False,
                    "family": bin_family.get(source_bin, ""),
                    "order": bin_order.get(source_bin, ""),
                },
            )
            if ani_val is not None:
                current = _to_float(entry.get("ani_max"))
                if current is None or ani_val > current:
                    entry["ani_max"] = ani_val
            if label and ("(T)" in str(label) or str(label).endswith("_T")):
                entry["is_type"] = True

        if closest_ref_col is not None:
            ani_col = next(
                (column for column in df_all.columns if "closest_genome_ani" in column.lower()),
                None,
            )
            add_ref(
                row.get(closest_ref_col),
                row.get(closest_tax_col),
                _to_float(row.get(ani_col)) if ani_col else None,
            )

        if other_refs_col is not None:
            cell = row.get(other_refs_col)
            if isinstance(cell, str) and cell.strip() and cell.upper() != "N/A":
                for item in [part.strip() for part in cell.split(";") if part.strip()]:
                    parts = [part.strip() for part in item.split(",")]
                    if len(parts) >= 4:
                        add_ref(parts[0], parts[1] if len(parts) > 1 else None, _to_float(parts[3]))

    selected_refs: list[str] = []
    if available_for_refs > 0 and ref_info:
        family_type: dict[str, list[tuple[str, dict[str, Any]]]] = {}
        family_other: dict[str, list[tuple[str, dict[str, Any]]]] = {}
        for accession, info in ref_info.items():
            family = str(info.get("family") or "unclassified")
            bucket = family_type if bool(info.get("is_type")) else family_other
            bucket.setdefault(family, []).append((accession, info))
        for bucket in (family_type, family_other):
            for family in bucket:
                bucket[family].sort(
                    key=lambda item: _to_float(item[1].get("ani_max")) or 0.0, reverse=True
                )
        for bucket in (family_type, family_other):
            indices = dict.fromkeys(bucket, 0)
            families = sorted(bucket)
            while len(selected_refs) < available_for_refs and families:
                progressed = False
                for family in families:
                    index = indices[family]
                    values = bucket[family]
                    if index < len(values):
                        accession, _ = values[index]
                        if accession not in selected_refs:
                            selected_refs.append(accession)
                        indices[family] = index + 1
                        progressed = True
                        if len(selected_refs) >= available_for_refs:
                            break
                if not progressed:
                    break

    targets: list[str] = []
    for bin_id in selected_bins:
        closest_ref = bin_closest_ref.get(bin_id)
        targets.append(closest_ref or bin_id)
    for accession in selected_refs:
        if accession not in targets:
            targets.append(accession)
    return targets, selected_bins, bin_closest_ref


def draw_gtdb_subtree_with_ani(
    tree_file: str | Path,
    gtdb_out_dir: str | Path,
    output_path: str | Path,
    target_ids: list[str] | None = None,
    ani_reference: str | None = None,
    max_leaves: int = DEFAULT_MAX_LEAVES,
    highlight_ids: list[str] | None = None,
    width: int = 1000,
    height: int = 800,
    circular: bool = True,
    metadata_tsv: str | Path | None = None,
    arc_start: float = -180.0,
    arc_span: float = 360.0,
) -> str:
    _prepare_qt_env()
    full_tree = _load_tree(str(tree_file))
    results = load_gtdb_results(gtdb_out_dir)

    target_norm = (
        set(results.keys())
        if target_ids is None
        else {
            _normalize_core_gtdb_id(target)
            for target in target_ids
            if _normalize_core_gtdb_id(target)
        }
    )
    leaves_by_norm: dict[str, list[Any]] = {}
    for leaf in full_tree.iter_leaves():
        leaves_by_norm.setdefault(_normalize_core_gtdb_id(leaf.name), []).append(leaf)

    selected_leaves: list[Any] = []
    for key in target_norm:
        selected_leaves.extend(leaves_by_norm.get(key, []))
    if not selected_leaves:
        raise ValueError("No target leaves found in the backbone tree for the provided IDs.")

    lca = full_tree.get_common_ancestor(selected_leaves)
    anchor = lca
    threshold = max(100, int(max_leaves or DEFAULT_MAX_LEAVES))
    try:
        while anchor.up is not None and len(anchor.get_leaves()) < threshold:
            anchor = anchor.up
    except Exception:
        anchor = lca

    subtree = anchor.copy()
    try:
        all_leaves = list(subtree.iter_leaves())
        total_leaves = len(all_leaves)
        desired_total = int(max_leaves or DEFAULT_MAX_LEAVES)
        mandatory_cores: set[str] = set()
        mandatory_cores.update(
            {_normalize_core_gtdb_id(value) for value in (target_ids or []) if value}
        )
        mandatory_cores.update(
            {_normalize_core_gtdb_id(value) for value in (highlight_ids or []) if value}
        )

        leaf_core_map: dict[str, list[Any]] = {}
        for leaf in all_leaves:
            leaf_core_map.setdefault(_normalize_core_gtdb_id(leaf.name), []).append(leaf)

        mandatory_leaves: list[Any] = []
        for core in mandatory_cores:
            for leaf in leaf_core_map.get(core, []):
                if leaf not in mandatory_leaves:
                    mandatory_leaves.append(leaf)

        remaining_slots = max(0, desired_total - len(mandatory_leaves))
        collapse_min_size = 8
        from ete3 import TextFace as _TextFace  # type: ignore

        genus_map: dict[str, list[Any]] = {}
        for leaf in all_leaves:
            taxonomy = str(
                results.get(_normalize_core_gtdb_id(leaf.name), {}).get("taxonomy") or ""
            )
            genus_map.setdefault(_extract_genus(taxonomy) or "unclassified", []).append(leaf)

        collapse_nodes: list[tuple[Any, int, str]] = []
        for genus, genus_leaves in genus_map.items():
            if len(genus_leaves) < collapse_min_size:
                continue
            if any(leaf in mandatory_leaves for leaf in genus_leaves):
                continue
            try:
                genus_lca = subtree.get_common_ancestor(genus_leaves)
            except Exception:
                continue
            if set(genus_lca.get_leaves()) == set(genus_leaves) and genus_lca.up is not None:
                collapse_nodes.append((genus_lca, len(genus_leaves), genus))

        for node, leaf_count, genus in sorted(collapse_nodes, key=lambda item: -item[1]):
            parent = node.up
            if parent is None:
                continue
            label = f"{genus} ({leaf_count})"
            collapsed_leaf = parent.add_child(name=label)
            size = 8 + int(min(18, max(0, leaf_count // 4)))
            triangle = _TextFace("▲", fsize=size, fgcolor="#444444")
            count = _TextFace(f" {leaf_count}", fsize=max(8, int(size * 0.6)), fgcolor="#444444")
            collapsed_leaf.add_face(triangle, column=0, position="branch-right")
            collapsed_leaf.add_face(count, column=1, position="branch-right")
            node.detach()

        if total_leaves <= desired_total:
            keep = set(all_leaves)
        elif len(all_leaves) > desired_total:
            genus_buckets: dict[str, list[Any]] = {}
            for leaf in all_leaves:
                if leaf in mandatory_leaves:
                    continue
                taxonomy = str(
                    results.get(_normalize_core_gtdb_id(leaf.name), {}).get("taxonomy") or ""
                )
                genus_buckets.setdefault(_extract_genus(taxonomy) or "unclassified", []).append(
                    leaf
                )
            selected_bg: list[Any] = []
            indices = dict.fromkeys(genus_buckets, 0)
            genera = sorted(genus_buckets)
            while len(selected_bg) < remaining_slots and genera:
                progressed = False
                for genus in genera:
                    index = indices[genus]
                    bucket = genus_buckets[genus]
                    if index < len(bucket):
                        selected_bg.append(bucket[index])
                        indices[genus] = index + 1
                        progressed = True
                        if len(selected_bg) >= remaining_slots:
                            break
                if not progressed:
                    break
            if len(selected_bg) < remaining_slots:
                leftovers = [
                    leaf
                    for leaf in all_leaves
                    if leaf not in mandatory_leaves and leaf not in selected_bg
                ]
                if leftovers:
                    step = max(1, len(leftovers) // (remaining_slots - len(selected_bg) + 1))
                    for index in range(0, len(leftovers), step):
                        selected_bg.append(leftovers[index])
                        if len(selected_bg) >= remaining_slots:
                            break
            keep = set(mandatory_leaves) | set(selected_bg)
        else:
            keep = set(all_leaves)
        if keep:
            subtree.prune(list(keep), preserve_branch_length=True)
    except Exception:
        pass

    try:
        midpoint = subtree.get_midpoint_outgroup()
        if midpoint is not None:
            subtree.set_outgroup(midpoint)
    except Exception:
        pass

    metadata = _load_metadata_tsv(metadata_tsv)
    annotate_tree_with_gtdb(
        subtree, results, ani_reference=ani_reference, metadata=metadata or None
    )
    _add_support_markers(subtree)

    from ete3 import NodeStyle, RectFace, TextFace  # type: ignore

    focal_color = "#111111"
    ref_color = "#334E68"
    branch_color = "#d3d3d3"
    highlight_norm = {_normalize_core_gtdb_id(value) for value in (highlight_ids or []) if value}
    target_norms = {_normalize_core_gtdb_id(value) for value in (target_ids or []) if value}
    ref_norms = target_norms - highlight_norm

    # build identity color map for highlight bins (dual-coding)
    identity_map: dict[str, str] = {}
    if highlight_ids:
        ordered = [_normalize_core_gtdb_id(v) for v in highlight_ids if _normalize_core_gtdb_id(v)]
        # assign high-contrast identity colors in order
        for idx, core_id in enumerate(sorted(set(ordered))):
            identity_map[core_id] = IDENTITY_COLORS[idx % len(IDENTITY_COLORS)]

    for node in subtree.traverse():
        try:
            style = node._get_style()  # type: ignore[attr-defined]
        except Exception:
            style = None
        if style is None:
            style = NodeStyle()
        style["hz_line_color"] = branch_color
        style["vt_line_color"] = branch_color
        style["hz_line_width"] = 1
        style["vt_line_width"] = 1
        style["bgcolor"] = "#ffffff"
        node.set_style(style)

    existing_cols: set[int] = set()
    for leaf in subtree.iter_leaves():
        core = _normalize_core_gtdb_id(leaf.name)
        try:
            style = leaf._get_style()  # type: ignore[attr-defined]
        except Exception:
            style = None
        if style is None:
            style = NodeStyle()
        if core in highlight_norm:
            ident_color = identity_map.get(core, focal_color)
            style["hz_line_color"] = ident_color
            style["vt_line_color"] = ident_color
            # user requested 2.5px vs background 1px; ETE3/Qt requires integer widths
            style["hz_line_width"] = 3
            style["vt_line_width"] = 3
        elif core in ref_norms:
            style["hz_line_color"] = ref_color
            style["vt_line_color"] = ref_color
            style["hz_line_width"] = 1
            style["vt_line_width"] = 1
        else:
            style["hz_line_color"] = "#d3d3d3"
            style["vt_line_color"] = "#d3d3d3"
            style["hz_line_width"] = 1
            style["vt_line_width"] = 1
        leaf.set_style(style)
        with contextlib.suppress(Exception):
            existing_cols.update(int(key) for key in leaf.faces.aligned)

    base_col = (max(existing_cols) + 1) if existing_cols else 0
    abundance_values: list[float] = []
    if metadata:
        for leaf in subtree.iter_leaves():
            meta = metadata.get(_normalize_core_gtdb_id(leaf.name), {})
            for key in ("relative_abundance", "abundance", "rel_abundance", "abund"):
                value = _to_float(meta.get(key))
                if value is not None:
                    abundance_values.append(max(1e-9, value))
                    break
    max_abundance = 1.0
    if abundance_values:
        max_abundance = max(abundance_values)

    for leaf in subtree.iter_leaves():
        core = _normalize_core_gtdb_id(leaf.name)
        taxonomy = str(results.get(core, {}).get("taxonomy") or "")
        strip_color = phylum_to_color(_extract_phylum(taxonomy))
        strip = RectFace(width=34, height=10, fgcolor=strip_color, bgcolor=strip_color)
        strip.opacity = 0.7
        strip.margin_left = 28
        strip.margin_right = 6
        leaf.add_face(strip, column=base_col, position="aligned")

        meta = (
            (metadata.get(core) or metadata.get(_normalize_id(leaf.name)) or {}) if metadata else {}
        )
        for offset, gene in enumerate(("dsrAB", "mcrA"), start=1):
            present = False
            value = meta.get(gene)
            if value is not None:
                text = str(value).strip().lower()
                present = text in {"1", "true", "yes", "y"}
                if not present:
                    numeric = _to_float(value)
                    present = numeric is not None and numeric > 0
            gene_face = _binary_presence_face(present)
            if gene_face is not None:
                gene_face.margin_left = 3
                gene_face.margin_right = 3
                leaf.add_face(gene_face, column=base_col + offset, position="aligned")

        abundance = None
        for key in ("relative_abundance", "abundance", "rel_abundance", "abund"):
            abundance = _to_float(meta.get(key))
            if abundance is not None:
                break
        if abundance is not None:
            bubble = _bubble_face(abundance, vmax=max_abundance, fill="#7EA2BE")
            if bubble is not None:
                bubble.margin_left = 2
                bubble.margin_right = 6
                leaf.add_face(bubble, column=base_col + 3, position="aligned")

        if core in highlight_norm:
            ident_color = identity_map.get(core, "#111111")
            sym = _identity_symbol_face(ident_color, shape="star", size=12)
            sym.margin_left = 2
            sym.margin_right = 4
            leaf.add_face(sym, column=base_col + 4, position="aligned")
            label = TextFace(str(leaf.name), fsize=10, ftype="Arial", fgcolor="#111111", bold=True)
            label.margin_left = 2
            label.margin_right = 4
            leaf.add_face(label, column=base_col + 4, position="aligned")

    target_path = Path(output_path)
    if target_path.suffix.lower() != ".svg":
        target_path = target_path.with_suffix("")
        target_path = target_path.with_name(target_path.name + "_with_legend.svg")
    elif not target_path.stem.endswith("_with_legend"):
        target_path = target_path.with_name(target_path.stem + "_with_legend.svg")

    tree_style = make_tree_style(circular=circular, arc_start=arc_start, arc_span=arc_span)
    _pad_aligned_face_columns(subtree)
    subtree.render(str(target_path), w=width, h=height, tree_style=tree_style)
    _postprocess_svg_add_legend(target_path, subtree, results, highlight_set=highlight_norm)
    return str(target_path)


def draw_subtree_from_gtdb_output(
    gtdb_out_dir: str,
    target_ids: Sequence[str],
    output_path: str,
    tree_file: str | None = None,
    width: int = 1000,
    height: int = 800,
    circular: bool = True,
    quality_file: str | None = None,
    reference_count: int = 3,
    arc_start: float = -180.0,
    arc_span: float = 360.0,
    max_leaves: int = DEFAULT_MAX_LEAVES,
    prefer_class_tree: bool = True,
    ani_reference: str | None = None,
) -> str:
    del reference_count
    chosen_tree = (
        Path(tree_file)
        if tree_file
        else discover_tree_for_targets(
            gtdb_out_dir, target_ids, prefer_class_tree=prefer_class_tree
        )
    )
    selected_targets, selected_bins, _bin_closest_ref = _select_subtree_targets(
        gtdb_out_dir, max_leaves=max_leaves, focal_bins=target_ids
    )

    leaf_names = set(_load_tree(str(chosen_tree)).get_leaf_names())

    def map_to_leaf(target: str) -> str | None:
        if not target:
            return None
        core = _normalize_core_gtdb_id(target)
        if target in leaf_names:
            return target
        if core in leaf_names:
            return core
        for leaf_name in leaf_names:
            if core and core in leaf_name:
                return leaf_name
        for prefix in ("RS_", "GB_"):
            candidate = prefix + core
            if candidate in leaf_names:
                return candidate
        return None

    mapped_targets: list[str] = []
    for target in selected_targets:
        mapped = map_to_leaf(target)
        if mapped and mapped not in mapped_targets:
            mapped_targets.append(mapped)
    if not mapped_targets:
        mapped_targets = list(selected_targets)

    highlight_ids: list[str] = []
    for bin_id in selected_bins:
        mapped = map_to_leaf(bin_id)
        if mapped and mapped not in highlight_ids:
            highlight_ids.append(mapped)

    return draw_gtdb_subtree_with_ani(
        tree_file=str(chosen_tree),
        gtdb_out_dir=gtdb_out_dir,
        output_path=output_path,
        target_ids=mapped_targets,
        ani_reference=ani_reference,
        max_leaves=max_leaves,
        highlight_ids=highlight_ids,
        width=width,
        height=height,
        circular=circular,
        metadata_tsv=quality_file,
        arc_start=arc_start,
        arc_span=arc_span,
    )


def draw_grouped_subtrees(
    gtdb_out_dir: str,
    target_ids: Sequence[str],
    output_dir: str,
    width: int = 1000,
    height: int = 800,
    circular: bool = True,
    quality_file: str | None = None,
    reference_count: int = 3,
    arc_start: float = -180.0,
    arc_span: float = 360.0,
    max_leaves: int = DEFAULT_MAX_LEAVES,
) -> list[str]:
    del reference_count
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[str] = []
    for group_id, ids in group_targets_by_class_tree(gtdb_out_dir, target_ids).items():
        tree_path = None if group_id == "backbone" else _class_tree_path(gtdb_out_dir, group_id)
        out_path = out_dir / f"gtdb_subtree_{group_id}.svg"
        outputs.append(
            draw_subtree_from_gtdb_output(
                gtdb_out_dir=gtdb_out_dir,
                target_ids=ids,
                output_path=str(out_path),
                tree_file=str(tree_path) if tree_path is not None else None,
                width=width,
                height=height,
                circular=circular,
                quality_file=quality_file,
                arc_start=arc_start,
                arc_span=arc_span,
                max_leaves=max_leaves,
                prefer_class_tree=(group_id != "backbone"),
            )
        )
    return outputs


def _add_global_tree_legend(tree_style: Any) -> None:
    try:
        from ete3 import TextFace  # type: ignore
    except Exception:
        return
    try:
        tree_style.legend.add_face(
            TextFace("Legend", fsize=11, ftype="Arial", fgcolor="#222222", fstyle="italic"),
            column=0,
        )
        tree_style.legend.add_face(
            TextFace(
                "Muted phylum strip, ANI bar, metadata dots and bubbles", fsize=9, ftype="Arial"
            ),
            column=0,
        )
    except Exception:
        pass


def _pad_aligned_face_columns(tree) -> None:
    try:
        from ete3 import TextFace  # type: ignore
    except Exception:
        return

    max_col = -1
    for leaf in tree.iter_leaves():
        try:
            cols = [int(key) for key in leaf.faces.aligned]
        except Exception:
            cols = []
        if cols:
            max_col = max(max_col, max(cols))

    if max_col < 0:
        return

    for leaf in tree.iter_leaves():
        try:
            existing = {int(key) for key in leaf.faces.aligned}
        except Exception:
            existing = set()
        for column in range(max_col + 1):
            if column in existing:
                continue
            placeholder = TextFace("", fsize=1)
            placeholder.margin_left = 0
            placeholder.margin_right = 0
            leaf.add_face(placeholder, column=column, position="aligned")


def _postprocess_svg_add_legend(
    svg_path: str | Path,
    tree,
    results: dict[str, dict[str, Any]],
    highlight_set: set[str] | None = None,
) -> None:
    svg_path = str(svg_path)
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    tree_xml = ET.parse(svg_path)
    root = tree_xml.getroot()

    view_box = root.get("viewBox")
    width = root.get("width")
    height = root.get("height")
    svg_w: int | None = None
    svg_h: int | None = None
    if view_box:
        try:
            parts = [float(value) for value in view_box.strip().split()]
            if len(parts) >= 4:
                svg_w = int(parts[2])
                svg_h = int(parts[3])
        except Exception:
            svg_w = None
    if svg_w is None:
        try:
            svg_w = int(float(str(width or "1200").replace("px", "").replace("mm", "")))
        except Exception:
            svg_w = 1200
    if svg_h is None:
        try:
            svg_h = int(float(str(height or "800").replace("px", "").replace("mm", "")))
        except Exception:
            svg_h = 800

    padding = 40
    legend_w = 360
    legend_h = 250
    desired_w = svg_w + legend_w + padding * 2
    root.set("viewBox", f"0 0 {desired_w} {svg_h}")
    if isinstance(width, str) and width.endswith("mm"):
        try:
            original_mm = float(width.replace("mm", ""))
            new_mm = original_mm * (desired_w / float(svg_w or 1))
            root.set("width", f"{new_mm:.3f}mm")
        except Exception:
            root.set("width", str(desired_w))
    else:
        root.set("width", str(desired_w))

    x0 = desired_w - legend_w - padding
    y0 = padding

    def add(elem: ET.Element) -> None:
        root.append(elem)

    for element in root.iter():
        if element.tag.endswith("text"):
            element.set("font-family", "Arial, Helvetica, sans-serif")

    background = ET.Element(
        "{http://www.w3.org/2000/svg}rect",
        {
            "x": str(x0),
            "y": str(y0),
            "width": str(legend_w),
            "height": str(legend_h),
            "fill": "#ffffff",
            "fill-opacity": "0.92",
            "stroke": "#cccccc",
            "stroke-width": "1",
            "rx": "6",
            "ry": "6",
        },
    )
    add(background)

    title = ET.Element(
        "{http://www.w3.org/2000/svg}text",
        {
            "x": str(x0 + 10),
            "y": str(y0 + 18),
            "font-size": "12",
            "font-family": "Arial, Helvetica, sans-serif",
            "fill": "#222222",
            "font-weight": "bold",
        },
    )
    title.text = "Legend"
    add(title)

    phylum_count: dict[str, int] = {}
    phylum_including: dict[str, int] = {}
    for leaf in tree.iter_leaves():
        taxonomy = str(results.get(_normalize_core_gtdb_id(leaf.name), {}).get("taxonomy") or "")
        phylum = _extract_phylum(taxonomy) or "unknown"
        phylum_count[phylum] = phylum_count.get(phylum, 0) + 1
        if highlight_set and _normalize_core_gtdb_id(leaf.name) in highlight_set:
            phylum_including[phylum] = phylum_including.get(phylum, 0) + 1

    yy = y0 + 34
    col_x = [x0 + 10, x0 + 180]
    for index, (phylum, count) in enumerate(
        sorted(phylum_count.items(), key=lambda item: (-item[1], item[0]))[:8]
    ):
        column_index = index % 2
        row_index = index // 2
        block_x = col_x[column_index]
        block_y = yy + row_index * 18
        swatch = ET.Element(
            "{http://www.w3.org/2000/svg}rect",
            {
                "x": str(block_x),
                "y": str(block_y - 10),
                "width": "12",
                "height": "12",
                "fill": phylum_to_color(phylum),
                "fill-opacity": "0.7",
                "stroke": "#888888",
                "stroke-width": "0.3",
            },
        )
        add(swatch)
        label = ET.Element(
            "{http://www.w3.org/2000/svg}text",
            {
                "x": str(block_x + 18),
                "y": str(block_y),
                "font-size": "10",
                "font-family": "Arial, Helvetica, sans-serif",
                "fill": "#222222",
            },
        )
        incl = phylum_including.get(phylum, 0)
        if incl:
            label.text = f"{phylum} (n={count}, including {incl} bins from this study)"
        else:
            label.text = f"{phylum} (n={count})"
        add(label)
    yy += 76

    grad_id = "legend_ani_grad"
    defs = ET.Element("{http://www.w3.org/2000/svg}defs")
    gradient = ET.Element(
        "{http://www.w3.org/2000/svg}linearGradient", {"id": grad_id, "x1": "0%", "x2": "100%"}
    )
    for index, color in enumerate(ANI_BLUE_PALETTE):
        offset = int(100.0 * index / max(1, len(ANI_BLUE_PALETTE) - 1))
        gradient.append(
            ET.Element(
                "{http://www.w3.org/2000/svg}stop", {"offset": f"{offset}%", "stop-color": color}
            )
        )
    defs.append(gradient)
    add(defs)

    grad_rect = ET.Element(
        "{http://www.w3.org/2000/svg}rect",
        {
            "x": str(x0 + 10),
            "y": str(yy + 4),
            "width": "160",
            "height": "12",
            "fill": f"url(#{grad_id})",
            "stroke": "#888888",
            "stroke-width": "0.3",
        },
    )
    add(grad_rect)
    gradient_y = yy + 4
    threshold_x = x0 + 10 + int(160 * 0.5)
    threshold = ET.Element(
        "{http://www.w3.org/2000/svg}line",
        {
            "x1": str(threshold_x),
            "y1": str(gradient_y - 2),
            "x2": str(threshold_x),
            "y2": str(gradient_y + 14),
            "stroke": "#8b1e3f",
            "stroke-width": "1",
            "stroke-dasharray": "2,2",
        },
    )
    add(threshold)
    for label_text, offset in (("90%", 0), ("95%", 72), ("100%", 138)):
        label = ET.Element(
            "{http://www.w3.org/2000/svg}text",
            {
                "x": str(x0 + 10 + offset),
                "y": str(gradient_y + 26),
                "font-size": "9",
                "font-family": "Arial, Helvetica, sans-serif",
                "fill": "#222222",
            },
        )
        label.text = label_text
        add(label)

    ani_title = ET.Element(
        "{http://www.w3.org/2000/svg}text",
        {
            "x": str(x0 + 10),
            "y": str(gradient_y - 6),
            "font-size": "10",
            "font-family": "Arial, Helvetica, sans-serif",
            "fill": "#222222",
        },
    )
    ani_title.text = "ANI"
    add(ani_title)

    bootstrap_y = gradient_y + 36
    bootstrap_title = ET.Element(
        "{http://www.w3.org/2000/svg}text",
        {
            "x": str(x0 + 10),
            "y": str(bootstrap_y + 10),
            "font-size": "10",
            "font-family": "Arial, Helvetica, sans-serif",
            "fill": "#222222",
        },
    )
    bootstrap_title.text = "Bootstrap"
    add(bootstrap_title)

    sample_supports = [0.70, 0.95]
    sample_x = x0 + 10
    for support in sample_supports:
        is_high = support >= 0.95
        circle = ET.Element(
            "{http://www.w3.org/2000/svg}circle",
            {
                "cx": str(sample_x + 5),
                "cy": str(bootstrap_y + 28),
                "r": "3",
                "fill": "#111111" if is_high else "#ffffff",
                "stroke": "#111111",
                "stroke-width": "0.9",
            },
        )
        add(circle)
        label_x = sample_x + 12
        label = ET.Element(
            "{http://www.w3.org/2000/svg}text",
            {
                "x": str(label_x),
                "y": str(bootstrap_y + 32),
                "font-size": "9",
                "font-family": "Arial, Helvetica, sans-serif",
                "fill": "#222222",
            },
        )
        label.text = f">= {int(support * 100)}%"
        add(label)
        sample_x = label_x + 52

    scale_y = bootstrap_y + 56
    scale_title = ET.Element(
        "{http://www.w3.org/2000/svg}text",
        {
            "x": str(x0 + 10),
            "y": str(scale_y),
            "font-size": "10",
            "font-family": "Arial, Helvetica, sans-serif",
            "fill": "#222222",
        },
    )
    scale_title.text = "Scale bar"
    add(scale_title)
    scale_line = ET.Element(
        "{http://www.w3.org/2000/svg}line",
        {
            "x1": str(x0 + 12),
            "y1": str(scale_y + 16),
            "x2": str(x0 + 92),
            "y2": str(scale_y + 16),
            "stroke": "#222222",
            "stroke-width": "1.2",
        },
    )
    add(scale_line)
    for tick_x in (x0 + 12, x0 + 92):
        tick = ET.Element(
            "{http://www.w3.org/2000/svg}line",
            {
                "x1": str(tick_x),
                "y1": str(scale_y + 12),
                "x2": str(tick_x),
                "y2": str(scale_y + 20),
                "stroke": "#222222",
                "stroke-width": "1.2",
            },
        )
        add(tick)
    scale_label = ET.Element(
        "{http://www.w3.org/2000/svg}text",
        {
            "x": str(x0 + 100),
            "y": str(scale_y + 20),
            "font-size": "9",
            "font-family": "Arial, Helvetica, sans-serif",
            "fill": "#222222",
        },
    )
    scale_label.text = "0.1 substitutions/site"
    add(scale_label)

    tree_xml.write(svg_path, encoding="utf-8", xml_declaration=True)


__all__ = [
    "discover_tree_for_targets",
    "group_targets_by_class_tree",
    "draw_subtree_from_gtdb_output",
    "draw_grouped_subtrees",
    "draw_gtdb_subtree_with_ani",
    "annotate_tree_with_gtdb",
    "load_gtdb_results",
    "_add_global_tree_legend",
]
