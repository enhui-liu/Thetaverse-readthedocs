#!/usr/bin/env python3
"""Generate the synthetic tutorial dataset under ``docs/tutorials/data/``.

Every notebook under ``docs/tutorials/`` reads only ``data/`` and writes only
``output/``; this script produces the whole ``data/`` tree deterministically
(one fixed-seed generator, no timestamps), so the fixtures can be regenerated
and committed byte-for-byte. Re-running simply overwrites the files.

The per-tool tables under ``data/results/`` copy the byte layouts pinned in
``tests/test_io_*.py`` — the same columns, separators and index conventions the
real workflows emit — scaled down to six samples (``s1``-``s6``, the same
naming the project-reader tests use, so one sample space spans every tool).
The dbCAN table writer and the eggNOG COG counter are inlined below, so the
fixtures cannot drift from what the readers are tested against.

Usage (from the repository root, with thetaverse installed)::

    python docs/_scripts/generate_tutorial_data.py
"""

from __future__ import annotations

import re
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20260719

#: Everything lands here, derived from this file's location so the script works
#: from any working directory.
DATA = Path(__file__).resolve().parents[1] / "tutorials" / "data"
RESULTS = DATA / "results"

#: Sample space shared by every per-tool result table, mirroring
#: ``tests/test_io_project.py`` (bins named after the samples they came from).
TOOL_SAMPLES = ["s1", "s2", "s3", "s4", "s5", "s6"]

#: (path, data rows) for the summary printed at the end.
_WRITTEN: list[tuple[Path, int]] = []


def _record(path: Path, rows: int) -> Path:
    _WRITTEN.append((path, rows))
    return path


def _write_tsv(frame: pd.DataFrame, path: Path, *, index: bool) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=index)
    return _record(path, len(frame))


# --------------------------------------------------------------------------- #
# Inlined table-layout helpers for the dbCAN / eggNOG summary layouts.
# These are the exact semantics the io readers are tested against; they used
# to be shared with the (now removed) tool-running layer.
# --------------------------------------------------------------------------- #

_DBCAN_HIT_COLUMNS = [
    "sample",
    "query",
    "family",
    "class",
    "coverage",
    "tool",
    "source_file",
    "raw_annotation",
    "score",
]
_CAZY_CLASS_ORDER = ["GH", "GT", "PL", "CE", "AA", "CBM"]


def _count_matrix(
    hits: pd.DataFrame, group_col: str = "sample", feature_col: str = "family"
) -> pd.DataFrame:
    if hits is None or hits.empty:
        return pd.DataFrame()
    work = hits[[group_col, feature_col]].dropna().copy()
    work[group_col] = work[group_col].astype(str)
    work[feature_col] = work[feature_col].astype(str)
    matrix = work.groupby([group_col, feature_col]).size().unstack(fill_value=0)
    matrix.index.name = group_col
    matrix.columns.name = feature_col
    if feature_col == "class":
        ordered = [feature for feature in _CAZY_CLASS_ORDER if feature in matrix.columns]
        ordered += [feature for feature in matrix.columns if feature not in ordered]
        matrix = matrix.loc[:, ordered]
    else:
        matrix = matrix.loc[:, matrix.sum(axis=0).sort_values(ascending=False).index]
    return matrix.astype(int)


def _matrix_to_long(matrix: pd.DataFrame, group_name: str, feature_name: str) -> pd.DataFrame:
    if matrix is None or matrix.empty:
        return pd.DataFrame(columns=[group_name, feature_name, "count"])
    long_df = matrix.stack().reset_index(name="count")
    long_df.columns = [group_name, feature_name, "count"]
    return long_df.loc[long_df["count"] > 0].reset_index(drop=True)


def _write_dbcan_tables(
    hits: pd.DataFrame, out_dir: Path, prefix: str = "dbcan", group_col: str = "sample"
) -> dict[str, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    family_counts = _count_matrix(hits, group_col=group_col, feature_col="family")
    class_counts = _count_matrix(hits, group_col=group_col, feature_col="class")
    family_long = _matrix_to_long(family_counts, group_col, "family")
    class_long = _matrix_to_long(class_counts, group_col, "class")
    outputs = {
        "hits": out_dir / f"{prefix}_hits.tsv",
        "family_counts": out_dir / f"{prefix}_family_counts.tsv",
        "family_counts_long": out_dir / f"{prefix}_family_counts_long.tsv",
        "class_counts": out_dir / f"{prefix}_class_counts.tsv",
        "class_counts_long": out_dir / f"{prefix}_class_counts_long.tsv",
        "counts": out_dir / f"{prefix}_counts.tsv",
    }
    hits.to_csv(outputs["hits"], sep="\t", index=False)
    family_counts.to_csv(outputs["family_counts"], sep="\t")
    family_counts.to_csv(outputs["counts"], sep="\t")
    family_long.to_csv(outputs["family_counts_long"], sep="\t", index=False)
    class_counts.to_csv(outputs["class_counts"], sep="\t")
    class_long.to_csv(outputs["class_counts_long"], sep="\t", index=False)
    return outputs


def _split_cog(value: object) -> list[str]:
    text = str(value).strip()
    if not text or text == "-" or text.lower() == "nan":
        return []
    if ";" in text or "," in text:
        return [item.strip() for item in re.split(r"[;,]", text) if item.strip()]
    if len(text) > 1 and all(char.isalpha() for char in text):
        return list(text)
    return [text]


def _find_cog_column(df: pd.DataFrame) -> str | None:
    for column in df.columns:
        lowered = str(column).lower()
        if "cog" in lowered and "category" in lowered:
            return column
    for column in df.columns:
        if "cog" in str(column).lower():
            return column
    return None


def _cog_counts(emapper_df: pd.DataFrame, sample_name: str) -> pd.Series:
    cog_col = _find_cog_column(emapper_df)
    if cog_col is None:
        raise ValueError("Could not find a COG category column in annotations")
    exploded = emapper_df.assign(_cog=emapper_df[cog_col].apply(_split_cog)).explode("_cog")
    # Drop empty splits and NaN cells from explode on empty lists (pandas
    # stringifies those as the literal "nan", which is not a COG category).
    exploded = exploded[exploded["_cog"].notna()]
    exploded["_cog"] = exploded["_cog"].astype(str).str.strip()
    exploded = exploded[(exploded["_cog"] != "") & (exploded["_cog"].str.lower() != "nan")]
    if exploded.empty:
        return pd.Series(name=sample_name, dtype=float)
    counts = exploded.groupby("_cog").size().astype(float)
    counts.name = sample_name
    return counts


# --------------------------------------------------------------------------- #
# counts.tsv / samples.tsv: a small taxonomy tdata with a case/ctrl signal
# --------------------------------------------------------------------------- #

N_SAMPLES = 24
SAMPLES = [f"S{i:02d}" for i in range(1, N_SAMPLES + 1)]

#: Four phyla, fifteen genera each: phylum, class, order, family, genera.
_PHYLA: list[tuple[str, str, str, str, list[str]]] = [
    (
        "Bacteroidota",
        "Bacteroidia",
        "Bacteroidales",
        "Bacteroidaceae",
        [
            "Bacteroides",
            "Prevotella",
            "Alistipes",
            "Parabacteroides",
            "Odoribacter",
            "Tannerella",
            "Porphyromonas",
            "Dysgonomonas",
            "Butyricimonas",
            "Barnesiella",
            "Coprobacter",
            "Muribaculum",
            "Duncaniella",
            "Paramuribaculum",
            "Paludibacter",
        ],
    ),
    (
        "Firmicutes_A",
        "Clostridia",
        "Oscillospirales",
        "Ruminococcaceae",
        [
            "Faecalibacterium",
            "Roseburia",
            "Eubacterium",
            "Ruminococcus",
            "Blautia",
            "Dorea",
            "Coprococcus",
            "Anaerostipes",
            "Oscillibacter",
            "Flavonifractor",
            "Intestinimonas",
            "Subdoligranulum",
            "Agathobacter",
            "Lachnospira",
            "Fusicatenibacter",
        ],
    ),
    (
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Enterobacterales",
        "Enterobacteriaceae",
        [
            "Escherichia",
            "Klebsiella",
            "Salmonella",
            "Enterobacter",
            "Citrobacter",
            "Sutterella",
            "Parasutterella",
            "Bilophila",
            "Desulfovibrio",
            "Proteus",
            "Morganella",
            "Hafnia",
            "Edwardsiella",
            "Plesiomonas",
            "Leminorella",
        ],
    ),
    (
        "Actinobacteriota",
        "Coriobacteriia",
        "Coriobacteriales",
        "Coriobacteriaceae",
        [
            "Bifidobacterium",
            "Collinsella",
            "Eggerthella",
            "Gordonibacter",
            "Slackia",
            "Adlercreutzia",
            "Asaccharobacter",
            "Enterorhabdus",
            "Parvibacter",
            "Coriobacterium",
            "Atopobium",
            "Olsenella",
            "Cryptobacterium",
            "Denitrobacterium",
            "Enorma",
        ],
    ),
]

#: Genera enriched in the case samples, so ``group`` has a detectable signal.
_MARKER_GENERA = [
    "Bacteroides",
    "Prevotella",
    "Blautia",
    "Escherichia",
    "Klebsiella",
    "Bilophila",
    "Collinsella",
    "Eggerthella",
]

_FEATURE_LABELS = [
    f"d__Bacteria;p__{phylum};c__{klass};o__{order};f__{family};g__{genus}"
    for phylum, klass, order, family, genera in _PHYLA
    for genus in genera
]


def _write_counts(rng: np.random.Generator) -> None:
    """Taxonomy table: 60 features as rows x 24 samples as columns, NB counts."""
    n_features = len(_FEATURE_LABELS)
    means = rng.uniform(10.0, 400.0, size=n_features)
    folds = np.ones((n_features, N_SAMPLES))
    marker_idx = [
        i
        for i, label in enumerate(_FEATURE_LABELS)
        if any(label.endswith(f"g__{g}") for g in _MARKER_GENERA)
    ]
    folds[np.ix_(marker_idx, range(12))] = rng.uniform(6.0, 14.0, size=len(marker_idx))[:, None]
    mu = means[:, None] * folds
    dispersion = 6.0
    counts = rng.negative_binomial(dispersion, dispersion / (dispersion + mu))
    frame = pd.DataFrame(counts, index=pd.Index(_FEATURE_LABELS, name="feature"), columns=SAMPLES)
    _write_tsv(frame, DATA / "counts.tsv", index=True)

    metadata = pd.DataFrame(
        {
            "group": ["case"] * 12 + ["ctrl"] * 12,
            "batch": ["A" if i % 2 == 0 else "B" for i in range(N_SAMPLES)],
            "site": (["north"] * 6 + ["south"] * 6) * 2,
        },
        index=pd.Index(SAMPLES, name="sample"),
    )
    _write_tsv(metadata, DATA / "samples.tsv", index=True)


# --------------------------------------------------------------------------- #
# results/card: RGI hit table plus the four count matrices the workflow writes
# --------------------------------------------------------------------------- #

#: Column order as RGI writes it, after the workflow prepends sample/source_file
#: (mirrors ``tests/test_io_card.py::HITS_COLUMNS``).
CARD_HITS_COLUMNS = [
    "sample",
    "source_file",
    "ORF_ID",
    "Contig",
    "Start",
    "Stop",
    "Orientation",
    "Cut_Off",
    "Best_Hit_ARO",
    "Best_Identities",
    "ARO",
    "Model_type",
    "Drug Class",
    "Resistance Mechanism",
    "AMR Gene Family",
    "Percentage Length of Reference Sequence",
]

#: gene -> (ARO accession, drug class, resistance mechanism, AMR gene family).
_CARD_GENES: dict[str, tuple[str, str, str, str]] = {
    "tetM": (
        "3000186",
        "tetracycline antibiotic",
        "antibiotic target protection",
        "tetracycline-resistant ribosomal protection protein",
    ),
    "tetQ": (
        "3000190",
        "tetracycline antibiotic",
        "antibiotic target protection",
        "tetracycline-resistant ribosomal protection protein",
    ),
    "acrB": (
        "3000216",
        "fluoroquinolone antibiotic",
        "antibiotic efflux",
        "resistance-nodulation-cell division (RND) antibiotic efflux pump",
    ),
    "mdtB": (
        "3000794",
        "macrolide antibiotic; fluoroquinolone antibiotic",
        "antibiotic efflux",
        "resistance-nodulation-cell division (RND) antibiotic efflux pump",
    ),
    "vanA": (
        "3000010",
        "glycopeptide antibiotic",
        "antibiotic target alteration",
        "glycopeptide resistance gene cluster",
    ),
    "blaTEM": (
        "3001001",
        "beta-lactam antibiotic",
        "antibiotic inactivation",
        "TEM beta-lactamase",
    ),
    "ermB": (
        "3000375",
        "macrolide antibiotic",
        "antibiotic target alteration",
        "Erm 23S ribosomal RNA methyltransferase",
    ),
    "sul1": (
        "3000419",
        "sulfonamide antibiotic",
        "antibiotic target replacement",
        "sulfonamide resistant sul",
    ),
    "qnrS": (
        "3002532",
        "fluoroquinolone antibiotic",
        "antibiotic target protection",
        "pentapeptide repeat protein",
    ),
}

#: Which genes each sample carries (one entry per ORF hit).
_CARD_PLAN: dict[str, list[str]] = {
    "s1": ["tetM", "tetM", "acrB", "ermB"],
    "s2": ["vanA", "acrB"],
    "s3": ["blaTEM", "blaTEM", "sul1"],
    "s4": ["tetQ", "mdtB", "qnrS"],
    "s5": ["ermB", "blaTEM", "vanA"],
    "s6": ["sul1", "acrB", "tetM"],
}


def _write_card(rng: np.random.Generator) -> None:
    out = RESULTS / "card"
    identities = iter(rng.uniform(70.0, 99.9, size=32).round(1))
    lengths = iter(rng.integers(900, 3600, size=32))
    rows = []
    for sample, genes in _CARD_PLAN.items():
        for position, gene in enumerate(genes):
            aro, drug_class, mechanism, family = _CARD_GENES[gene]
            identity = float(next(identities))
            start = 120 + 137 * position
            stop = start + int(next(lengths)) - 1
            rows.append(
                {
                    "sample": sample,
                    "source_file": f"/raw_rgi/{sample}.txt",
                    "ORF_ID": f"{sample}_contig{position % 3 + 1}_{position + 1}",
                    "Contig": f"{sample}_contig{position % 3 + 1}",
                    "Start": str(start),
                    "Stop": str(stop),
                    "Orientation": "+" if position % 2 == 0 else "-",
                    "Cut_Off": "Perfect" if identity >= 97.0 else "Strict",
                    "Best_Hit_ARO": gene,
                    "Best_Identities": f"{identity:.1f}",
                    "ARO": aro,
                    "Model_type": "protein homolog model",
                    "Drug Class": drug_class,
                    "Resistance Mechanism": mechanism,
                    "AMR Gene Family": family,
                    "Percentage Length of Reference Sequence": f"{min(identity + 0.6, 100.0):.1f}",
                }
            )
    hits = pd.DataFrame(rows, columns=CARD_HITS_COLUMNS)
    _write_tsv(hits, out / "card_hits.tsv", index=False)

    def _pivot(frame: pd.DataFrame) -> pd.DataFrame:
        matrix = frame.pivot_table(
            index="sample", columns="_feature", aggfunc="size", fill_value=0
        ).sort_index(axis=1)
        # The workflow's build_matrix leaves the sample names in an unnamed
        # leading column; keep that layout byte-faithful.
        matrix.index.name = None
        return matrix

    gene_matrix = _pivot(hits.assign(_feature=hits["Best_Hit_ARO"]))
    # A multi-valued Drug Class cell ("a; b") counts once towards each class,
    # exactly as the reader splits it at level="drug_class".
    drug_matrix = _pivot(
        hits.assign(_feature=hits["Drug Class"].str.split("; ")).explode("_feature")
    )
    mechanism_matrix = _pivot(hits.assign(_feature=hits["Resistance Mechanism"]))
    _write_tsv(gene_matrix, out / "card_gene_counts.tsv", index=True)
    _write_tsv(drug_matrix, out / "card_drug_class_counts.tsv", index=True)
    _write_tsv(drug_matrix, out / "card_counts.tsv", index=True)  # written twice by the workflow
    _write_tsv(mechanism_matrix, out / "card_mechanism_counts.tsv", index=True)


# --------------------------------------------------------------------------- #
# results/dbcan: written by the workflow's own writer, so it cannot drift
# --------------------------------------------------------------------------- #

_DBCAN_CLASS = {
    family: prefix
    for prefix, families in {
        "GH": ["GH13", "GH2", "GH43"],
        "GT": ["GT2", "GT4"],
        "PL": ["PL1", "PL9"],
        "CE": ["CE4"],
        "AA": ["AA3"],
        "CBM": ["CBM6"],
    }.items()
    for family in families
}

#: (sample, query, family, tool, coverage); one row per (query, family, tool).
_DBCAN_PLAN: list[tuple[str, str, str, str, float | None]] = [
    ("s1", "s1_00001", "GH13", "overview", 0.91),
    ("s1", "s1_00002", "GH13", "hmmer", 0.88),
    ("s1", "s1_00003", "GT2", "diamond", None),
    ("s1", "s1_00004", "CE4", "overview", 0.72),
    ("s1", "s1_00005", "AA3", "hmmer", 0.66),
    ("s2", "s2_00001", "GH2", "overview", 0.95),
    ("s2", "s2_00002", "PL1", "overview", 0.60),
    ("s2", "s2_00002", "PL1", "hmmer", None),
    ("s2", "s2_00003", "GT4", "diamond", None),
    ("s3", "s3_00001", "GH43", "overview", 0.83),
    ("s3", "s3_00002", "GH43", "hmmer", 0.79),
    ("s3", "s3_00003", "CBM6", "overview", 0.55),
    ("s3", "s3_00004", "GH13", "overview", 0.71),
    ("s4", "s4_00001", "PL9", "overview", 0.68),
    ("s4", "s4_00002", "GT2", "diamond", None),
    ("s4", "s4_00003", "GH2", "hmmer", 0.90),
    ("s5", "s5_00001", "CE4", "overview", 0.77),
    ("s5", "s5_00002", "GH43", "overview", 0.81),
    ("s5", "s5_00003", "AA3", "diamond", None),
    ("s5", "s5_00004", "GH13", "hmmer", 0.85),
    ("s5", "s5_00005", "PL1", "overview", 0.58),
    ("s6", "s6_00001", "GT4", "overview", 0.74),
    ("s6", "s6_00002", "CBM6", "hmmer", 0.62),
]

_DBCAN_RAW = {
    "overview": lambda family: family,
    "hmmer": lambda family: f"{family}.hmm",
    "diamond": lambda family: f"gb|ACD12345.1|{family}",
}
_DBCAN_SOURCE = {
    "overview": "overview.tsv",
    "hmmer": "hmmer.out",
    "diamond": "diamond.out",
}


def _write_dbcan() -> None:
    rows = [
        {
            "sample": sample,
            "query": query,
            "family": family,
            "class": _DBCAN_CLASS[family],
            "coverage": coverage,
            "tool": tool,
            "source_file": f"/runs/{sample}/{_DBCAN_SOURCE[tool]}",
            "raw_annotation": _DBCAN_RAW[tool](family),
            "score": "312" if tool == "diamond" else None,
        }
        for sample, query, family, tool, coverage in _DBCAN_PLAN
    ]
    hits = pd.DataFrame(rows, columns=_DBCAN_HIT_COLUMNS)
    outputs = _write_dbcan_tables(hits, RESULTS / "dbcan", prefix="dbcan", group_col="sample")
    for path in outputs.values():
        _record(path, sum(1 for _ in path.open(encoding="utf-8")) - 1)


# --------------------------------------------------------------------------- #
# results/emapper: eggNOG hit table plus the COG count matrices
# --------------------------------------------------------------------------- #

EMAPPER_HITS_COLUMNS = [
    "sample",
    "source_file",
    "query",
    "seed_ortholog",
    "evalue",
    "score",
    "eggNOG_OGs",
    "max_annot_lvl",
    "COG_category",
    "Description",
    "Preferred_name",
    "PFAMs",
]

#: letter -> (description, preferred name), for realistic hit rows.
_COG_DETAILS: dict[str, tuple[str, str]] = {
    "J": ("30S ribosomal protein S1", "rpsA"),
    "K": ("DNA-directed RNA polymerase subunit beta", "rpoB"),
    "E": ("aspartate kinase", "lysC"),
    "G": ("phosphoglycerate kinase", "pgk"),
    "P": ("ABC transporter permease", "potA"),
    "C": ("NADH dehydrogenase subunit G", "nuoG"),
    "M": ("UDP-N-acetylmuramate--L-alanine ligase", "murC"),
    "O": ("molecular chaperone DnaK", "dnaK"),
    "L": ("DNA polymerase III subunit alpha", "dnaE"),
    "S": ("hypothetical protein", "-"),
    "-": ("hypothetical protein", "-"),
}

#: COG categories per sample; joined letters ("EG") count once per letter.
_EMAPPER_PLAN: dict[str, list[str]] = {
    "s1": ["J", "EG", "K", "S", "P", "C"],
    "s2": ["E", "JK", "M", "S", "G", "O"],
    "s3": ["S", "-", "J", "L", "C", "G"],
    "s4": ["P", "E", "M", "K", "S", "O"],
    "s5": ["G", "C", "L", "J", "EG", "S"],
    "s6": ["-", "S", "K", "M", "P", "J"],
}


def _write_emapper() -> None:
    out = RESULTS / "emapper"
    rows = []
    for sample, categories in _EMAPPER_PLAN.items():
        for position, category in enumerate(categories):
            description, preferred = _COG_DETAILS[category[0]]
            rows.append(
                {
                    "sample": sample,
                    "source_file": f"/runs/{sample}/{sample}.emapper.annotations",
                    "query": f"{sample}_{position + 1:05d}",
                    "seed_ortholog": "1234.ABC001",
                    "evalue": "1.2e-40",
                    "score": "150.5",
                    "eggNOG_OGs": "COG0001@1|root,COG0001@2|Bacteria",
                    "max_annot_lvl": "2|Bacteria",
                    "COG_category": category,
                    "Description": description,
                    "Preferred_name": preferred,
                    "PFAMs": "ABC_tran",
                }
            )
    hits = pd.DataFrame(rows, columns=EMAPPER_HITS_COLUMNS)
    _write_tsv(hits, out / "eggnog_hits.tsv", index=False)

    # The wide matrix exactly as the summary layout derives it.
    series = [_cog_counts(group, str(sample)) for sample, group in hits.groupby("sample")]
    counts = pd.DataFrame(series).fillna(0)
    counts.index = [item.name for item in series]
    counts.index.name = "sample"
    counts = counts.sort_index().sort_index(axis=1)
    _write_tsv(counts, out / "eggnog_cog_counts.tsv", index=True)
    _write_tsv(counts, out / "eggnog_counts.tsv", index=True)

    long_counts = counts.reset_index().melt(
        id_vars="sample", var_name="category", value_name="count"
    )
    long_counts = long_counts[long_counts["count"] > 0].copy()
    _write_tsv(long_counts, out / "eggnog_cog_counts_long.tsv", index=False)


# --------------------------------------------------------------------------- #
# results/vfdb: hit table, count matrices, and raw DIAMOND .m8 output
# --------------------------------------------------------------------------- #

#: gene -> (vf_id, category, full VFDB subject title).
_VFDB_GENES: dict[str, tuple[str, str, str]] = {
    "fimA": (
        "VFG000123(gb|WP_000111222)",
        "Adherence",
        "VFG000123(gb|WP_000111222) (fimA) type 1 fimbriae major subunit "
        "[Type 1 fimbriae (VF0221) - Adherence (VFC0001)] [Escherichia coli K-12]",
    ),
    "fimH": (
        "VFG000124(gb|WP_000111223)",
        "Adherence",
        "VFG000124(gb|WP_000111223) (fimH) type 1 fimbriae adhesin "
        "[Type 1 fimbriae (VF0221) - Adherence (VFC0001)] [Escherichia coli K-12]",
    ),
    "hlyA": (
        "VFG000777(gb|WP_000222333)",
        "Exotoxin",
        "VFG000777(gb|WP_000222333) (hlyA) hemolysin A "
        "[Hemolysin (VF0342) - Exotoxin (VFC0235)] [Escherichia coli K-12]",
    ),
    "plc1": (
        "VFG003386(gb|WP_001081735)",
        "Exotoxin",
        "VFG003386(gb|WP_001081735) (plc1) phospholipase C "
        "[PLC (VF0470) - Exotoxin (VFC0235)] [Bacillus cereus ATCC 14579]",
    ),
    "entB": (
        "VFG000999(gb|WP_000333444)",
        "Nutritional/Metabolic factor",
        "VFG000999(gb|WP_000333444) (entB) enterobactin synthase "
        "[Enterobactin (VF0228) - Nutritional/Metabolic factor (VFC0272)] "
        "[Escherichia coli K-12]",
    ),
    "fliC": (
        "VFG002222(gb|WP_000444555)",
        "Motility",
        "VFG002222(gb|WP_000444555) (fliC) flagellin "
        "[Flagella (VF0246) - Motility (VFC0273)] [Salmonella enterica]",
    ),
    "icaA": (
        "VFG005555(gb|WP_000666777)",
        "Biofilm",
        "VFG005555(gb|WP_000666777) (icaA) intercellular adhesin synthase "
        "[Polysaccharide intercellular adhesin (VF0195) - Biofilm (VFC0345)] "
        "[Staphylococcus epidermidis]",
    ),
}

_VFDB_PLAN: dict[str, list[str]] = {
    "s1": ["fimA", "fimH", "hlyA", "entB"],
    "s2": ["fimA", "plc1"],
    "s3": ["entB", "fliC", "hlyA"],
    "s4": ["icaA", "fimH", "plc1"],
    "s5": ["hlyA", "fliC"],
    "s6": ["fimA", "entB", "icaA", "plc1"],
}


def _write_vfdb(rng: np.random.Generator) -> None:
    out = RESULTS / "vfdb"
    rows = []
    for sample, genes in _VFDB_PLAN.items():
        for position, gene in enumerate(genes):
            vf_id, category, _title = _VFDB_GENES[gene]
            rows.append(
                {
                    "sample": sample,
                    "query_id": f"{sample}_q{position + 1:02d}",
                    "vf_id": vf_id,
                    "category": category,
                    "gene": gene,
                }
            )
    hits = pd.DataFrame(rows, columns=["sample", "query_id", "vf_id", "category", "gene"])
    _write_tsv(hits, out / "vfdb_hits.tsv", index=False)

    matrix = hits.pivot_table(index="sample", columns="category", aggfunc="size", fill_value=0)
    matrix.columns.name = "category"
    _write_tsv(matrix, out / "vfdb_category_counts.tsv", index=True)
    _write_tsv(matrix, out / "vfdb_counts.tsv", index=True)
    long_counts = matrix.reset_index().melt(
        id_vars="sample", var_name="category", value_name="count"
    )
    long_counts = long_counts[long_counts["count"] > 0].copy()
    _write_tsv(long_counts, out / "vfdb_category_counts_long.tsv", index=False)

    # Raw DIAMOND output for the first three samples: query, subject, pident,
    # evalue, bitscore, full subject title — one line per kept hit.
    pidents = iter(rng.uniform(45.0, 99.9, size=24).round(1))
    bitscores = iter(rng.uniform(80.0, 450.0, size=24).round(1))
    evalues = iter(["1e-80", "1e-40", "1e-30", "1e-20", "1e-11", "1e-06"] * 4)
    for sample in TOOL_SAMPLES[:3]:
        lines = []
        for position, gene in enumerate(_VFDB_PLAN[sample]):
            vf_id, _category, title = _VFDB_GENES[gene]
            subject = vf_id.split("(")[0]
            lines.append(
                "\t".join(
                    [
                        f"{sample}_q{position + 1:02d}",
                        subject,
                        f"{next(pidents):.1f}",
                        next(evalues),
                        f"{next(bitscores):.1f}",
                        title,
                    ]
                )
            )
        path = out / "raw_vfdb" / f"{sample}.vfdb.m8"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        _record(path, len(lines))


# --------------------------------------------------------------------------- #
# results/plasmidfinder
# --------------------------------------------------------------------------- #

PLASMIDFINDER_HIT_COLUMNS = [
    "sample",
    "database",
    "plasmid",
    "identity",
    "coverage",
    "contig_name",
    "positions_in_contig",
    "position_in_ref",
    "accession",
    "note",
    "hit_id",
    "source_file",
]

_PLASMID_ACCESSION = {
    "IncFIB(AP001918)": "AP001918",
    "IncX1": "EU370913",
    "IncI2": "AP004855",
    "Col156": "JX140654",
}

_PLASMID_PLAN: dict[str, list[tuple[str, float]]] = {
    "s1": [("IncFIB(AP001918)", 100.0), ("IncFIB(AP001918)", 99.2), ("IncX1", 95.5)],
    "s2": [("IncFIB(AP001918)", 88.0)],
    "s3": [("IncI2", 97.4), ("Col156", 99.9)],
    "s4": [("IncX1", 92.3)],
    "s5": [("IncFIB(AP001918)", 96.1), ("IncI2", 90.8)],
    "s6": [("Col156", 98.2)],
}


def _write_plasmidfinder() -> None:
    out = RESULTS / "plasmidfinder"
    rows = []
    hit_number = 0
    for sample, hits_plan in _PLASMID_PLAN.items():
        for position, (plasmid, identity) in enumerate(hits_plan):
            hit_number += 1
            rows.append(
                {
                    "sample": sample,
                    "database": "enterobacteriaceae",
                    "plasmid": plasmid,
                    "identity": identity,
                    "coverage": round(0.6 + 0.4 * (identity / 100.0), 2),
                    "contig_name": f"contig{position + 1}",
                    "positions_in_contig": "1..682",
                    "position_in_ref": "1..682",
                    "accession": _PLASMID_ACCESSION[plasmid],
                    "note": "",
                    "hit_id": f"hit{hit_number}",
                    "source_file": f"/raw/{sample}/data.json",
                }
            )
    hits = pd.DataFrame(rows, columns=PLASMIDFINDER_HIT_COLUMNS)
    _write_tsv(hits, out / "plasmidfinder_hits.tsv", index=False)

    # Pivot hits into the PlasmidFinder summary layout.
    grouped = hits.groupby(["sample", "plasmid"], dropna=False).size().rename("count").reset_index()
    matrix = grouped.pivot_table(
        index="sample", columns="plasmid", values="count", aggfunc="sum", fill_value=0
    ).astype(int)
    matrix = matrix.loc[:, matrix.sum(axis=0).sort_values(ascending=False).index]
    _write_tsv(matrix, out / "plasmidfinder_plasmid_counts.tsv", index=True)
    _write_tsv(matrix, out / "plasmidfinder_counts.tsv", index=True)
    _write_tsv(grouped, out / "plasmidfinder_plasmid_counts_long.tsv", index=False)


# --------------------------------------------------------------------------- #
# results/gtdbtk: the classify_wf summary layout
# --------------------------------------------------------------------------- #

GTDBTK_SUMMARY_COLUMNS = [
    "user_genome",
    "classification",
    "closest_genome_reference",
    "closest_genome_ani",
    "closest_genome_af",
    "closest_placement_reference",
    "closest_placement_ani",
    "classification_method",
    "note",
    "other_related_references(genome_id,species_name,radius,ANI,AF)",
    "msa_percent",
    "translation_table",
    "red_value",
    "warnings",
]

#: (sample, classification, closest reference, ANI, AF, method); one row per bin.
_GTDBTK_PLAN: list[tuple[str, str, str, str, str, str]] = [
    (
        "s1",
        "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis",
        "GCF_000009925.1",
        "98.7",
        "0.91",
        "ANI/Placement",
    ),
    (
        "s2",
        "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides uniformis",
        "GCF_000154205.1",
        "96.2",
        "0.85",
        "ANI",
    ),
    (
        "s3",
        "d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Oscillospirales;"
        "f__Ruminococcaceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii",
        "GCF_000162015.1",
        "95.1",
        "0.78",
        "taxonomic classification defined by topology and ANI",
    ),
    (
        "s4",
        "d__Bacteria;p__Firmicutes;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__;s__",
        "N/A",
        "N/A",
        "N/A",
        "taxonomic classification fully defined by topology",
    ),
    (
        "s5",
        "d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria;o__Enterobacterales;"
        "f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
        "GCF_000005845.2",
        "99.1",
        "0.96",
        "ANI/Placement",
    ),
    (
        "s6",
        "d__Bacteria;p__Actinobacteriota;c__Coriobacteriia;o__Coriobacteriales;"
        "f__Coriobacteriaceae;g__Collinsella;s__Collinsella aerofaciens",
        "GCF_000169235.1",
        "94.3",
        "0.72",
        "ANI",
    ),
]


def _write_gtdbtk() -> None:
    rows = []
    for sample, classification, reference, ani, af, method in _GTDBTK_PLAN:
        classified = reference != "N/A"
        rows.append(
            {
                "user_genome": sample,
                "classification": classification,
                "closest_genome_reference": reference,
                "closest_genome_ani": ani,
                "closest_genome_af": af,
                "closest_placement_reference": reference,
                "closest_placement_ani": ani,
                "classification_method": method,
                "note": "N/A",
                "other_related_references(genome_id,species_name,radius,ANI,AF)": "N/A",
                "msa_percent": "92.31" if classified else "71.40",
                "translation_table": "11",
                "red_value": "N/A" if classified else "0.87",
                "warnings": "N/A",
            }
        )
    frame = pd.DataFrame(rows, columns=GTDBTK_SUMMARY_COLUMNS)
    _write_tsv(frame, RESULTS / "gtdbtk" / "gtdbtk.bac120.summary.tsv", index=False)


# --------------------------------------------------------------------------- #
# results/bakta: merged feature table plus per-bin metrics
# --------------------------------------------------------------------------- #

BAKTA_MERGED_COLUMNS = [
    "sequence_id",
    "type",
    "start",
    "stop",
    "strand",
    "locus_tag",
    "gene",
    "product",
    "dbxrefs",
    "feature_length",
    "bin",
]

_BAKTA_DBXREF = {"cds": "SO:0001217", "trna": "SO:0000253", "rrna": "SO:0001000"}

#: (type, gene, product, contig, start, stop, strand) per bin.
_BAKTA_PLAN: dict[str, list[tuple[str, str, str, str, int, int, str]]] = {
    "s1": [
        ("cds", "dnaA", "chromosomal replication initiator protein DnaA", "contig_1", 1, 900, "+"),
        ("cds", "rpoB", "DNA-directed RNA polymerase subunit beta", "contig_1", 1000, 2200, "+"),
        ("trna", "", "tRNA-Ala(tgc)", "contig_1", 2500, 2575, "-"),
        ("rrna", "rrs", "16S ribosomal RNA", "contig_2", 10, 1550, "+"),
    ],
    "s2": [
        ("cds", "recA", "recombinase RecA", "contig_9", 5, 704, "+"),
        ("cds", "murC", "UDP-N-acetylmuramate--L-alanine ligase", "contig_9", 900, 2150, "+"),
        ("trna", "", "tRNA-Gly(gcc)", "contig_9", 2300, 2375, "+"),
    ],
    "s3": [
        ("cds", "gyrA", "DNA gyrase subunit A", "contig_4", 20, 2520, "+"),
        ("cds", "dnaN", "DNA polymerase III subunit beta", "contig_4", 2600, 3700, "-"),
        ("rrna", "rrs", "16S ribosomal RNA", "contig_5", 100, 1640, "+"),
    ],
    "s4": [
        ("cds", "ftsZ", "cell division protein FtsZ", "contig_7", 40, 1150, "+"),
        ("trna", "", "tRNA-Leu(caa)", "contig_7", 1300, 1385, "-"),
    ],
    "s5": [
        ("cds", "groL", "60 kDa chaperonin", "contig_3", 60, 1700, "+"),
        ("cds", "tuf", "elongation factor Tu", "contig_3", 1800, 2980, "+"),
        ("cds", "holA", "DNA polymerase III subunit delta", "contig_3", 3100, 4000, "-"),
        ("rrna", "rrs", "16S ribosomal RNA", "contig_8", 5, 1545, "+"),
    ],
    "s6": [
        ("cds", "ligA", "DNA ligase", "contig_6", 30, 1900, "+"),
        ("trna", "", "tRNA-Phe(gaa)", "contig_6", 2000, 2076, "+"),
    ],
}

#: Fixed assembly length per bin, used for the metrics table.
_BAKTA_GENOME_LENGTH = {"s1": 4200, "s2": 3100, "s3": 3900, "s4": 2000, "s5": 5400, "s6": 2600}


def _write_bakta(rng: np.random.Generator) -> None:
    out = RESULTS / "bakta"
    gc_values = dict(zip(TOOL_SAMPLES, rng.uniform(35.0, 55.0, size=len(TOOL_SAMPLES)).round(2)))
    rows = []
    metrics = []
    for sample in TOOL_SAMPLES:
        total_length = 0
        for position, (ftype, gene, product, contig, start, stop, strand) in enumerate(
            _BAKTA_PLAN[sample]
        ):
            length = stop - start + 1
            total_length += length
            rows.append(
                {
                    "sequence_id": contig,
                    "type": ftype,
                    "start": start,
                    "stop": stop,
                    "strand": strand,
                    "locus_tag": f"{sample.upper()}_{position + 1:05d}",
                    "gene": gene,
                    "product": product,
                    "dbxrefs": _BAKTA_DBXREF[ftype],
                    "feature_length": length,
                    "bin": sample,
                }
            )
        genome_length = _BAKTA_GENOME_LENGTH[sample]
        fraction = round(total_length / genome_length, 4)
        metrics.append(
            {
                "bin": sample,
                "total_feature_length": total_length,
                "genome_length": genome_length,
                "feature_length_fraction": fraction,
                "coding_density": fraction,
                "estimated_genome_size_bp": genome_length,
                "gc_content": gc_values[sample],
            }
        )
    merged = pd.DataFrame(rows, columns=BAKTA_MERGED_COLUMNS)
    _write_tsv(merged, out / "bakta_merged.tsv", index=False)
    _write_tsv(pd.DataFrame(metrics), out / "bakta_feature_metrics.tsv", index=False)


# --------------------------------------------------------------------------- #
# bins/ + manifest.csv: tiny assemblies for the annotate dry-run tutorial
# --------------------------------------------------------------------------- #

BIN_IDS = ["Bin_001", "Bin_002", "Bin_003"]


def _write_bins_and_manifest(rng: np.random.Generator) -> None:
    bins_dir = DATA / "bins"
    bins_dir.mkdir(parents=True, exist_ok=True)
    for bin_id in BIN_IDS:
        lines = []
        for contig in range(1, 5):
            sequence = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=400)])
            lines.append(f">{bin_id}_contig_{contig}")
            lines.extend(textwrap.wrap(sequence, 60))
        path = bins_dir / f"{bin_id}.fna"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        _record(path, 4)

    manifest = pd.DataFrame(
        {
            "ID": BIN_IDS,
            "assembly": [f"bins/{bin_id}.fna" for bin_id in BIN_IDS],
            "group": ["case", "case", "ctrl"],
        }
    )
    path = DATA / "manifest.csv"
    manifest.to_csv(path, index=False)
    _record(path, len(manifest))


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #


def main() -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    _write_counts(rng)
    _write_card(rng)
    _write_dbcan()
    _write_emapper()
    _write_vfdb(rng)
    _write_plasmidfinder()
    _write_gtdbtk()
    _write_bakta(rng)
    _write_bins_and_manifest(rng)

    total_bytes = 0
    print(f"Wrote {len(_WRITTEN)} files under {DATA} (seed {SEED}):\n")
    for path, rows in _WRITTEN:
        size = path.stat().st_size
        total_bytes += size
        print(f"  {path.relative_to(DATA.parent)!s:<58} {rows:>4} row(s)  {size:>7,} B")
    print(
        f"\n  {'TOTAL':<58} {'':>10} {total_bytes:>7,} B "
        f"({total_bytes / 1024:.1f} KiB, target < 150 KiB)"
    )


if __name__ == "__main__":
    main()
