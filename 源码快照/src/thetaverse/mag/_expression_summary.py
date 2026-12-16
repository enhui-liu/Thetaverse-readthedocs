"""TPM / functional roll-ups used by Anammox metaT and CompSul steps.

Pure table transforms — no external binaries. Match Pipeline scripts
``make_tpm_*``, ``annotate_transport.py`` (KO + identity filters).
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import pandas as pd

__all__ = [
    "aggregate_tpm_by_key",
    "load_transport_db",
    "match_transport_annotations",
    "parse_salmon_quant_sf",
    "summarize_gene_tpm_matrix",
]


def load_transport_db(path: str | Path) -> dict[str, tuple[str, str, str, str]]:
    """Load ``transport_system.txt``: KO → (gene, ko, gene_name, system)."""
    db: dict[str, tuple[str, str, str, str]] = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        cols = line.split("\t")
        if len(cols) < 5:
            continue
        ko = cols[0].strip()
        db[ko] = (cols[1].strip(), cols[2].strip(), cols[3].strip(), cols[4].strip())
    return db


def match_transport_annotations(
    kegg_table: pd.DataFrame | str | Path,
    transport_db: Mapping[str, tuple[str, str, str, str]] | str | Path,
    *,
    min_pident: float = 40.0,
    min_qcovhsp: float = 80.0,
    ko_col: str | int = "ko",
    pident_col: str | int = "pident",
    qcovhsp_col: str | int = "qcovhsp",
    qseqid_col: str | int = "qseqid",
    evalue_col: str | int = "evalue",
) -> pd.DataFrame:
    """Filter KEGG hits and attach CompSul transport system labels.

    Accepts either a DataFrame with named columns or a Pipeline-style
    ``KEGG_des_ko_*.txt`` where column 8 (index 7) is the KO and columns
    0/2/4/5 are qseqid/pident/qcovhsp/evalue (0-based).
    """
    if isinstance(transport_db, (str, Path)):
        db = load_transport_db(transport_db)
    else:
        db = dict(transport_db)

    if isinstance(kegg_table, (str, Path)):
        # Pipeline files are often headerless with ≥8 columns
        raw = pd.read_csv(kegg_table, sep="\t", header=None)
        if raw.shape[1] >= 8:
            frame = pd.DataFrame(
                {
                    "qseqid": raw.iloc[:, 0].astype(str),
                    "pident": pd.to_numeric(raw.iloc[:, 2], errors="coerce"),
                    "qcovhsp": pd.to_numeric(raw.iloc[:, 4], errors="coerce"),
                    "evalue": raw.iloc[:, 5],
                    "ko": raw.iloc[:, 7].astype(str),
                }
            )
        else:
            frame = pd.read_csv(kegg_table, sep="\t")
    else:
        frame = kegg_table.copy()

    def _col(name: str | int, default: str) -> str:
        if isinstance(name, int):
            return frame.columns[name]
        if name in frame.columns:
            return name
        return default if default in frame.columns else str(name)

    # normalize column names when present
    rename: dict[Any, str] = {}
    for src, dst in [
        (qseqid_col, "qseqid"),
        (pident_col, "pident"),
        (qcovhsp_col, "qcovhsp"),
        (evalue_col, "evalue"),
        (ko_col, "ko"),
    ]:
        if isinstance(src, int) and src < len(frame.columns):
            rename[frame.columns[src]] = dst
        elif isinstance(src, str) and src in frame.columns and src != dst:
            rename[src] = dst
    if rename:
        frame = frame.rename(columns=rename)

    for c in ("pident", "qcovhsp"):
        if c in frame.columns:
            frame[c] = pd.to_numeric(frame[c], errors="coerce")
    if "ko" not in frame.columns:
        raise KeyError("kegg table needs a 'ko' column")

    keep = frame.loc[
        (frame["pident"] >= float(min_pident))
        & (frame["qcovhsp"] >= float(min_qcovhsp))
        & (frame["ko"].astype(str).isin(db.keys()))
    ].copy()
    if keep.empty:
        return pd.DataFrame(
            columns=[
                "qseqid",
                "pident",
                "qcovhsp",
                "evalue",
                "ko",
                "gene",
                "ko_transport",
                "gene_name",
                "system",
            ]
        )

    genes, ko2s, names, systems = [], [], [], []
    for ko in keep["ko"].astype(str):
        gene, ko2, gene_name, system = db[ko]
        genes.append(gene)
        ko2s.append(ko2)
        names.append(gene_name)
        systems.append(system)
    keep = keep.assign(
        gene=genes,
        ko_transport=ko2s,
        gene_name=names,
        system=systems,
    )
    cols = [
        "qseqid",
        "pident",
        "qcovhsp",
        "evalue",
        "ko",
        "gene",
        "ko_transport",
        "gene_name",
        "system",
    ]
    present = [c for c in cols if c in keep.columns]
    return keep[present].reset_index(drop=True)


def parse_salmon_quant_sf(path: str | Path) -> pd.DataFrame:
    """Read a salmon ``quant.sf`` into Name, Length, EffectiveLength, TPM, NumReads."""
    return pd.read_csv(path, sep="\t")


def summarize_gene_tpm_matrix(
    quant_tables: Mapping[str, pd.DataFrame | str | Path],
    *,
    name_col: str = "Name",
    tpm_col: str = "TPM",
) -> pd.DataFrame:
    """Build gene × sample TPM matrix from per-sample quant tables.

    Parameters
    ----------
    quant_tables
        Mapping sample_id → quant.sf path or DataFrame.
    """
    series_list: list[pd.Series] = []
    for sample, table in sorted(quant_tables.items()):
        frame = parse_salmon_quant_sf(table) if isinstance(table, (str, Path)) else table
        s = pd.Series(
            pd.to_numeric(frame[tpm_col], errors="coerce").fillna(0.0).to_numpy(),
            index=frame[name_col].astype(str),
            name=sample,
        )
        series_list.append(s)
    if not series_list:
        return pd.DataFrame()
    mat = pd.concat(series_list, axis=1).fillna(0.0)
    mat.index.name = "Gene"
    return mat.sort_index()


def aggregate_tpm_by_key(
    gene_tpm: pd.DataFrame,
    gene_to_key: Mapping[str, str] | pd.Series | pd.DataFrame,
    *,
    key_name: str = "key",
    gene_col: str = "gene",
    key_col: str = "key",
) -> pd.DataFrame:
    """Sum gene-level TPM to annotation keys (KO, module, system, …).

    Parameters
    ----------
    gene_tpm
        Genes × samples.
    gene_to_key
        Mapping gene → key, a Series, or a two-column DataFrame.
    """
    if isinstance(gene_to_key, pd.DataFrame):
        gcol = gene_col if gene_col in gene_to_key.columns else gene_to_key.columns[0]
        kcol = key_col if key_col in gene_to_key.columns else gene_to_key.columns[1]
        mapping = (
            gene_to_key[[gcol, kcol]]
            .dropna()
            .astype(str)
            .drop_duplicates(subset=[gcol])
            .set_index(gcol)[kcol]
        )
    elif isinstance(gene_to_key, pd.Series):
        mapping = gene_to_key.astype(str)
    else:
        mapping = pd.Series({str(k): str(v) for k, v in gene_to_key.items()})

    keys = gene_tpm.index.astype(str).map(lambda g: mapping.get(g, None))
    frame = gene_tpm.copy()
    frame.index = pd.Index(keys, name=key_name)
    frame = frame.loc[frame.index.notna()]
    if frame.empty:
        return pd.DataFrame(columns=gene_tpm.columns)
    return frame.groupby(level=0).sum().sort_index()
