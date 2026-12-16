# Functional profiling and gene annotation

| Starting material | Analysis | Output to retain |
| --- | --- | --- |
| Paired shotgun FASTQ | [Plan reference A](../primary-analysis-from-paired-reads.md#read-based-reference-a), including read QC, host removal and a MetaPhlAn profile passed to HUMAnN. | Taxonomic and functional assays |
| Reads prepared for functional profiling | Use the standalone `functional` recipe to plan HUMAnN. | Gene-family abundance, pathway abundance and pathway coverage reports |
| Existing HUMAnN tables | [Inspect the pathway tables](inspect-humann-pathway-tables.ipynb) before comparing samples. | Separate assays for pathway abundance and coverage |
| Separate pathway reports to compare with a species profile | [Audit sample alignment and missing values](audit-profile-sample-alignment.ipynb) before joining measurements. | Report availability, missing features and the sample IDs included in the comparison |
| Assembled contigs | [Plan gene prediction and eggNOG-mapper](annotate-assembled-genes.md). | Predicted genes, contig coordinates and functional assignments |
| Contigs assigned to MAGs | Attach imported annotations to their gene IDs and preserve contig-to-MAG membership. | Genome-resolved functional evidence |
| Existing eggNOG or dbCAN summaries | [Import the tables](import-dbcan-and-eggnog-summaries.ipynb) as separate assays. | Counts by functional category or enzyme family |

Record versions and reference releases. For HUMAnN, retain the abundance unit and choice of stratification. For genome-resolved work, keep the gene model, source and count unit. Predicted functional potential and measured expression address different questions. See [Beghini et al., 2021](https://doi.org/10.7554/eLife.65088) for the bioBakery 3 profiling methods.

```{toctree}
:hidden:

inspect-humann-pathway-tables
audit-profile-sample-alignment
annotate-assembled-genes
import-dbcan-and-eggnog-summaries
```
