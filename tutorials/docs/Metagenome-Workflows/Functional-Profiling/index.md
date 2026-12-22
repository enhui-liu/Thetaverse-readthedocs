# Functional profiling and gene annotation

| Starting material | Analysis | Output to retain |
| --- | --- | --- |
| Paired shotgun FASTQ | [Plan reference A](../primary-analysis-from-paired-reads.ipynb#read-based-reference-a), including read QC, host removal and a species profile passed to the functional profiler. | Taxonomic and functional assays |
| Reads prepared for functional profiling | Use the standalone `functional` recipe to plan functional profiling. | Gene-family abundance, pathway abundance and pathway coverage reports |
| Existing functional-profile tables | [Inspect the pathway tables](inspect-humann-pathway-tables.ipynb) before comparing samples. | Separate assays for pathway abundance and coverage |
| Assembled contigs | [Plan gene prediction and functional annotation](annotate-assembled-genes.ipynb). | Predicted genes, contig coordinates and functional assignments |
| Contigs assigned to MAGs | Attach imported annotations to their gene IDs and preserve contig-to-MAG membership. | Genome-resolved functional evidence |
| Existing functional-annotation summaries | [Import the tables](import-dbcan-and-eggnog-summaries.ipynb) as separate assays. | Counts by functional category or enzyme family |

Record versions and reference releases. For functional profiles, retain the abundance unit and choice of stratification. For genome-resolved work, keep the gene model, source and count unit. Predicted functional potential and measured expression address different questions. See [Beghini et al., 2021](https://doi.org/10.7554/eLife.65088) for the profiling methods.

## Advanced sample-alignment check

When separate pathway and species reports must be compared, use the
[sample-alignment check](audit-profile-sample-alignment.ipynb) to inspect report
availability, missing features and the sample IDs included in the comparison.

```{toctree}
:hidden:

inspect-humann-pathway-tables
audit-profile-sample-alignment
annotate-assembled-genes
import-dbcan-and-eggnog-summaries
```
