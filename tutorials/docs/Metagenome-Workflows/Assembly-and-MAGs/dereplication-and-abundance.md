# Quantify representative MAGs across samples

Start from the [representative catalog](select-mag-representatives.ipynb), its membership map and prepared reads per sample. Abundance is estimated against a fixed set of representative FASTA files. Record sample IDs independently of read filenames.

To quantify a new sample, ThetaVerse's optional `tv.external.CovermRunner.genome_abundance` adapter takes the reads and the representative FASTA files or directory. Use the same catalog across samples intended for comparison. The adapter requires the corresponding local abundance-mapping executable.

For a wide report with several metrics, select the metric in `tv.mag.read_coverm` and check it against the original headers. With long-form sample and genome columns, omitting `method` preserves the legacy value-header priority and sums duplicate sample-feature rows. For new workflows, pass an explicit `method` or `value_col`; duplicate rows then fail unless `duplicate_policy="sum"` is requested. Confirm the selected column and retain the reported sample–genome keys. The [abundance audit](inspect-mag-quality-and-abundance.ipynb) shows how metric selection and a zero-filled pivot affect the imported matrix. Keep the mapping settings and the representative catalog used to generate the report.

This is a separate analysis following bin recovery. Reference B ends with the per-sample relation project and bundle.
