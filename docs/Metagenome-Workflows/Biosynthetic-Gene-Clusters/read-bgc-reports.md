# Read antiSMASH and GECCO region reports

Start with an existing report and the identifier of the assembly that the caller analysed. Import one assembly per call. Keep the native report, caller version, database version where applicable and the contig identifiers.

| Input report | ThetaVerse reader | Fields to check |
| --- | --- | --- |
| antiSMASH results JSON with `records[].areas` | `tv.bgc.read_antismash(path, genome_id=...)` | Contig ID, region ID, product labels and the origin-spanning flag |
| GECCO `clusters.tsv` | `tv.bgc.read_gecco(path, genome_id=...)` | Sequence ID, cluster ID, type labels and any score columns |

The antiSMASH reader retains zero-based, half-open coordinates and marks intervals spanning the origin of a circular sequence. The GECCO reader carries coordinates with a GECCO-native label. Establish the producer's convention and assembly identity before comparing intervals.

Keep each prediction method's results identifiable. Summarize distinct regions and region–label assignments separately, as in [the BGC counting notebook](count-bgc-regions-and-product-labels.ipynb). The labels describe predicted classes.
