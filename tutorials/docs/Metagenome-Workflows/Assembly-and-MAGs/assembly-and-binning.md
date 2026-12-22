# Check the files passed between genome recovery steps

Reference B plans per-sample assembly and read mapping, three binning branches, bin selection and MAG quality assessment. If resuming from an existing result, start at the first handoff for which the inputs and reference identity are known.

| Files already available | Next step | What to check before continuing |
| --- | --- | --- |
| Prepared, paired reads | [Assemble contigs](assemble-contigs.ipynb) | Sample ID and assembly scope |
| Contig FASTA and corresponding reads | [Map reads and recover bins](map-reads-and-bin-contigs.ipynb) | BAM and depth table refer to the same FASTA |
| Bin FASTA and contig assignments | [Screen MAG quality](screen-mag-quality.ipynb) | Bin IDs identify the exact FASTA files assessed |
| Screened bins and their quality reports | [Select MAG representatives](select-mag-representatives.ipynb) | Candidate IDs and filters are recorded in the catalog |

To inspect annotation context after binning, use the [MuThetaData gene–contig–MAG example](../../MuThetaData/inspect-gene-contig-mag-evidence.ipynb).
