# Antimicrobial resistance annotation reports

Use this guide when AMRFinderPlus, CARD or another supported caller has already produced a report. Keep the original file and record the tool, reference release, observation scope and filtering rules. The ThetaVerse source API documents supported inputs under `tv.arg`, including `read_amrfinderplus`, `read_card` and `read_arg_reports`.

Define the denominator before comparing results. Counts of hits, counts of distinct loci and sample-level abundance represent different quantities. Distinguish a screened sample with zero reported hits from a sample with no report. Use [gene–contig–MAG relations](../../MuThetaData/inspect-gene-contig-mag-evidence.ipynb) to review genome context for imported annotations. Keep predicted resistance and observed phenotype separate in the interpretation.

The [workflow planning page](../primary-analysis-from-paired-reads.md) describes the wider scope of reference B.
