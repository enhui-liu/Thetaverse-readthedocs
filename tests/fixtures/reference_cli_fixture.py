"""Constructed CLI outputs for software orchestration tests, not biology."""

import json
import shutil
import sys
from pathlib import Path

tool, *args = sys.argv[1:]


def option(*flags):
    for flag in flags:
        if flag in args:
            return args[args.index(flag) + 1]
    raise AssertionError((tool, flags, args))


def write(path, content):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(content)


fasta = ">c1\n" + "ATG" * 1700 + "\n"
if tool == "fastp":
    for src, dst in [(option("-i"), option("-o")), (option("-I"), option("-O"))]:
        Path(dst).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    write(option("--html", "-h"), "fixture QC")
    write(option("--json", "-j"), json.dumps({"fixture": True}))
elif tool == "bowtie2-build":
    for suffix in ["1", "2", "3", "4", "rev.1", "rev.2"]:
        write(args[-1] + "." + suffix + ".bt2l", "fixture index")
elif tool == "bowtie2":
    write(option("-S"), "fixture alignment")
elif tool == "samtools":
    if args[0] == "index":
        write(args[1] + ".bai", "fixture bam index")
    elif args[0] == "fastq":
        for mate in [1, 2]:
            write(option("-" + str(mate)), f"@r/{mate}\nACGT\n+\nIIII\n")
        for flag in ["-0", "-s"]:
            write(option(flag), "")
    else:
        write(option("-o"), "fixture bam")
elif tool == "megahit":
    output = Path(option("--out-dir"))
    assert not output.exists()
    assert output.parent.is_dir()
    write(output / "final.contigs.fa", fasta)
elif tool == "quast":
    write(Path(option("-o")) / "report.tsv", "Assembly\tfixture\n# contigs\t1\n")
elif tool == "jgi_summarize_bam_contig_depths":
    write(
        option("--outputDepth"),
        "contigName\tcontigLen\ttotalAvgDepth\tsample.bam\tsample.bam-var\nc1\t5100\t10\t10\t0\n",
    )
elif tool == "metabat2":
    write(option("--outFile") + ".1.fa", fasta)
elif tool == "run_MaxBin.pl":
    write(option("-out") + ".001.fasta", fasta)
    write(option("-out") + ".summary", "fixture maxbin")
elif tool == "cut_up_fasta.py":
    write(option("-b"), "c1\t0\t5100\tc1.concoct_part_0\n")
    print(">c1.concoct_part_0\n" + "ATG" * 1700)
elif tool == "concoct_coverage_table.py":
    print("contig\tsample\nc1.concoct_part_0\t10")
elif tool == "concoct":
    write(
        Path(option("-b")) / "clustering_gt1000.csv", "contig_id,cluster_id\nc1.concoct_part_0,0\n"
    )
elif tool == "merge_cutup_clustering.py":
    print("contig_id,cluster_id\nc1,0")
elif tool == "DAS_Tool":
    for file in option("-i").split(","):
        assert Path(file).read_text().split()[0] == "c1"
    write(option("-o") + "_DASTool_bins/bin.1.fa", fasta)
elif tool == "checkm2":
    write(
        Path(option("--output-directory")) / "quality_report.tsv",
        "Name\tCompleteness\tContamination\n" + "bin.1\t90\t1\n",
    )
elif tool == "gunc":
    assert "-d" in args and "-i" not in args
    write(
        Path(option("-o")) / "GUNC.progenomes_2.1.maxCSS_level.tsv",
        "genome\tclade_separation_score\tpass.GUNC\nbin.1\t0.1\tTrue\n",
    )
elif tool == "gtdbtk":
    write(
        Path(option("--out_dir")) / "gtdbtk.bac120.summary.tsv",
        "user_genome\tclassification\nbin.1\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__S\n",
    )
elif tool == "prodigal":
    write(option("-a"), ">c1_1 # 1 # 300 # 1 # ID=1_1;partial=00\n" + "M" * 100 + "\n")
    write(option("-d"), ">c1_1\n" + "ATG" * 100 + "\n")
    write(option("-o"), "##gff-version 3\nc1\tProdigal\tCDS\t1\t300\t.\t+\t0\tID=1_1;partial=00\n")
elif tool == "amrfinder":
    write(option("-o"), "Protein identifier\tElement symbol\tMethod\nc1_1\tfixture_ARG\tHMM\n")
elif tool == "run_dbcan":
    write(
        Path(option("--out_dir")) / "overview.txt",
        "Gene ID\tHMMER\tDIAMOND\nc1_1\tGH5(1-90)\tGH5\n",
    )
elif tool == "genomad":
    write(
        Path(args[-2]) / (Path(args[-3]).stem + "_summary") / "fixture_plasmid_summary.tsv",
        "seq_name\tlength\tplasmid_score\nc1\t5100\t0.99\n",
    )
elif tool == "metaphlan":
    assert "--offline" in args and "--index" in args
    write(
        option("-o"),
        "#clade_name\tNCBI_tax_id\trelative_abundance\nk__Bacteria|p__P|c__C|o__O|f__F|g__G|s__S\t1\t100\n",
    )
    write(option("--bowtie2out"), "fixture marker mapping")
elif tool == "humann":
    assert Path(option("--taxonomic-profile")).exists()
    for kind, header, value in [
        ("genefamilies", "Gene Family", "4"),
        ("pathabundance", "Pathway", "2"),
        ("pathcoverage", "Pathway", "0.5"),
    ]:
        write(
            Path(option("--output")) / ("sample_2_" + kind + ".tsv"),
            "# " + header + "\tsample\nF1\t" + value + "\n",
        )
else:
    raise AssertionError(tool)
