#!/usr/bin/env python3
"""Generate the self-contained synthetic MAG tutorial fixtures.

The records are teaching data. They were not produced by CheckM, CoverM,
GTDB-Tk, Bakta or dbCAN. The generator keeps identifiers, sample axes and
annotation records consistent so the tutorial can demonstrate a complete
MAG-to-project path without pretending to validate a real bioinformatics run.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "docs" / "tutorials" / "data" / "mag"

SAMPLES = [
    ("S01", "influent", "north", 4.2),
    ("S02", "influent", "north", 3.8),
    ("S03", "influent", "south", 4.5),
    ("S04", "influent", "south", 4.0),
    ("S05", "effluent", "north", 4.1),
    ("S06", "effluent", "north", 3.9),
    ("S07", "effluent", "south", 4.4),
    ("S08", "effluent", "south", 4.2),
]

MAGS = [
    ("MAG01", 96.0, 1.2, 2_100_000, "Bacteroidota", "Bacteroides", "Bacteroides fragilis"),
    ("MAG02", 92.0, 2.5, 1_850_000, "Pseudomonadota", "Pseudomonas", "Pseudomonas aeruginosa"),
    ("MAG03", 88.0, 4.0, 2_400_000, "Bacillota", "Bacillus", "Bacillus subtilis"),
    (
        "MAG04",
        76.0,
        6.5,
        1_550_000,
        "Actinomycetota",
        "Mycobacterium",
        "Mycobacterium tuberculosis",
    ),
    ("MAG05", 42.0, 13.5, 850_000, "Pseudomonadota", "Pseudomonas", "Pseudomonas sp."),
    ("MAG06", 98.0, 0.7, 2_250_000, "Bacteroidota", "Prevotella", "Prevotella copri"),
]

TPM = {
    "MAG01": [80, 95, 70, 90, 25, 30, 20, 28],
    "MAG02": [50, 55, 60, 58, 70, 75, 68, 72],
    "MAG03": [35, 40, 38, 42, 45, 50, 47, 49],
    "MAG04": [20, 22, 25, 24, 12, 15, 10, 14],
    "MAG05": [8, 10, 9, 11, 6, 7, 5, 8],
    "MAG06": [30, 28, 32, 31, 18, 20, 17, 19],
}

FAMILIES = ["GH13", "GT2", "CE4", "GH5", "PL1", "AA3", "CBM6", "GH43"]


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=False, lineterminator="\n")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    if DATA.exists():
        shutil.rmtree(DATA)
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "dbcan").mkdir(exist_ok=True)

    samples = pd.DataFrame(
        SAMPLES, columns=["sample_id", "group", "site", "sequencing_depth_millions"]
    )
    write_tsv(samples, DATA / "samples.tsv")
    assemblies = pd.DataFrame({"assembly_id": ["assembly01"], "strategy": ["coassembly"]})
    assembly_samples = samples[["sample_id"]].assign(assembly_id="assembly01")
    write_tsv(assemblies, DATA / "assemblies.tsv")
    write_tsv(assembly_samples, DATA / "assembly_samples.tsv")

    quality = pd.DataFrame(
        [(mag, comp, cont, size) for mag, comp, cont, size, *_ in MAGS],
        columns=["Name", "Completeness", "Contamination", "Genome size"],
    )
    write_tsv(quality, DATA / "mag_quality.tsv")

    coverm = pd.DataFrame(
        [[mag, *TPM[mag]] for mag, *_ in MAGS],
        columns=["Genome", *[f"{sample} TPM" for sample, *_ in SAMPLES]],
    )
    write_tsv(coverm, DATA / "coverm_wide.tsv")

    taxonomy_rows = []
    lower_ranks = {
        "Bacteroides": ("Bacteroidia", "Bacteroidales", "Bacteroidaceae"),
        "Prevotella": ("Bacteroidia", "Bacteroidales", "Prevotellaceae"),
        "Pseudomonas": ("Gammaproteobacteria", "Enterobacterales", "Pseudomonadaceae"),
        "Bacillus": ("Bacilli", "Bacillales", "Bacillaceae"),
        "Mycobacterium": ("Actinomycetia", "Mycobacteriales", "Mycobacteriaceae"),
    }
    for mag, _comp, _cont, _size, phylum, genus, species in MAGS:
        class_name, order_name, family_name = lower_ranks[genus]
        lineage = (
            "d__Bacteria"
            f";p__{phylum}"
            f";c__{class_name}"
            f";o__{order_name}"
            f";f__{family_name}"
            f";g__{genus}"
            f";s__{species}"
        )
        taxonomy_rows.append(
            {
                "user_genome": mag,
                "classification": lineage,
                "closest_genome_reference": f"SYNTH_{mag}",
                "closest_genome_ani": 99.0,
                "closest_genome_af": 0.95,
                "classification_method": "synthetic-fixture",
                "note": "Teaching record; not a GTDB-Tk classification.",
            }
        )
    write_tsv(pd.DataFrame(taxonomy_rows), DATA / "gtdbtk.bac120.summary.tsv")

    ani = pd.DataFrame(
        [
            ("MAG01", "REF_A", 99.2, 920, 1000),
            ("MAG02", "REF_B", 97.0, 900, 1000),
            ("MAG03", "REF_C", 98.5, 500, 1000),
            ("MAG04", "REF_D", 96.8, 880, 1000),
            ("MAG05", "REF_E", 95.5, 840, 1000),
            ("MAG06", "REF_F", 99.4, 940, 1000),
        ],
        columns=["query", "reference", "ani", "matches", "fragments"],
    )
    write_tsv(ani, DATA / "ani.tsv")

    contig_rows = []
    gene_rows = []
    membership_rows = []
    bakta_rows = []
    overview_rows = {mag: [] for mag, *_ in MAGS}
    gene_counter = 0

    for mag_index, (mag, *_rest) in enumerate(MAGS):
        for contig_index, length in enumerate((5000, 4200), start=1):
            contig = f"{mag}_c{contig_index}"
            contig_rows.append({"contig_id": contig, "length": length, "assembly_id": "assembly01"})
            membership_rows.append(
                {"contig_id": contig, "genome_id": mag, "assembly_id": "assembly01"}
            )
            for gene_index, start in enumerate((120, 1800, 3300), start=1):
                gene_counter += 1
                gene = f"{mag}_g{gene_counter:02d}"
                end = start + 899
                strand = "+" if (gene_index + contig_index) % 2 else "-"
                gene_rows.append(
                    {
                        "gene_id": gene,
                        "contig_id": contig,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "coordinate_system": "1-based-inclusive",
                        "assembly_id": "assembly01",
                    }
                )
                bakta_rows.append(
                    {
                        "sequence_id": contig,
                        "type": "CDS",
                        "start": start,
                        "stop": end,
                        "strand": strand,
                        "locus_tag": gene,
                        "gene": f"synthetic_{gene_counter:03d}",
                        "product": "synthetic teaching protein",
                        "dbxrefs": "SO:0001217",
                        "feature_length": 900,
                        "bin": mag,
                    }
                )
                if gene_index == 1:
                    family = FAMILIES[(mag_index * 2 + contig_index - 1) % len(FAMILIES)]
                    overview_rows[mag].append({"Gene ID": gene, "HMMER": f"{family}(1-90)"})
            bakta_rows.append(
                {
                    "sequence_id": contig,
                    "type": "tRNA",
                    "start": 4000,
                    "stop": 4075,
                    "strand": "+",
                    "locus_tag": f"{contig}_tRNA",
                    "gene": "",
                    "product": "tRNA-Ala",
                    "dbxrefs": "SO:0000253",
                    "feature_length": 76,
                    "bin": mag,
                }
            )

    write_tsv(pd.DataFrame(contig_rows), DATA / "contigs.tsv")
    write_tsv(pd.DataFrame(gene_rows), DATA / "genes.tsv")
    write_tsv(pd.DataFrame(membership_rows), DATA / "membership.tsv")
    write_tsv(pd.DataFrame(bakta_rows), DATA / "bakta_merged.tsv")
    for mag, rows in overview_rows.items():
        write_tsv(pd.DataFrame(rows), DATA / "dbcan" / f"{mag}.overview.tsv")

    files = {
        "samples.tsv": "Eight synthetic samples with influent and effluent labels.",
        "assemblies.tsv": "One explicit coassembly strategy record.",
        "assembly_samples.tsv": "Eight explicit coassembly contributors.",
        "mag_quality.tsv": "Six synthetic CheckM-style quality rows.",
        "coverm_wide.tsv": "Six synthetic MAGs by eight samples in CoverM wide TPM layout.",
        "gtdbtk.bac120.summary.tsv": "Six synthetic GTDB-Tk-style classification rows.",
        "ani.tsv": "Six synthetic FastANI-style pairwise rows.",
        "contigs.tsv": "Twelve synthetic contigs.",
        "genes.tsv": "Thirty-six synthetic CDS records with explicit coordinates.",
        "membership.tsv": "Explicit synthetic contig-to-MAG membership.",
        "bakta_merged.tsv": "Synthetic Bakta-style feature rows for the same six MAGs.",
    }
    manifest = {
        "schema": "thetaverse.mag-tutorial-fixture/v2",
        "status": "synthetic_teaching_data",
        "warning": (
            "No record was produced by the named bioinformatics tools. Values demonstrate "
            "formats, object semantics and reproducible analysis only."
        ),
        "files": {
            name: {"description": description, "sha256": sha256(DATA / name)}
            for name, description in files.items()
        },
        "dbcan": {
            f"dbcan/{path.name}": {
                "sha256": sha256(path),
                "description": "Synthetic dbCAN overview layout.",
            }
            for path in sorted((DATA / "dbcan").glob("*.tsv"))
        },
    }
    (DATA / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Wrote synthetic MAG tutorial fixtures to {DATA}")


if __name__ == "__main__":
    main()
