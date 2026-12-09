# Sample and community analysis

Use this track when the unit of analysis is a sample and the main question is
how communities differ across samples, groups, batches, or cohorts.

The track moves through upstream data landing, preprocessing, downstream
community analysis, and cohort integration.

## Upstream: land and declare the table

- [Data import and export](io.md)
- [ThetaData and input preparation](ThetaData/index.md)
- [Import abundance tables and sample metadata](ThetaData/import-abundance-and-metadata.ipynb)
- [ThetaData: Measurement units, layers, and provenance](ThetaData/measurement-layers-and-provenance.ipynb)

## Preprocessing: choose the analysis matrix

- [Count-table quality control and transformations](ThetaData/filter-and-transform-counts.ipynb)
- [Quickstart: your first ThetaVerse analysis](quickstart.md)
- [Diversity and ordination](diversity.md)

Record the filtering universe, transformation, raw-count layer, and before/after
dimensions before comparing results.

## Downstream: ask community and feature questions

- [Community statistics and differential abundance](Community-Statistics/index.md)
- [Community composition and diversity from ASV counts](Community-Statistics/profile-community-from-asv-counts.ipynb)
- [Community ordination with Bray–Curtis PCoA and CLR–PCA](Community-Statistics/compare-bray-curtis-pcoa-and-clr-pca.ipynb)
- [Compare genus-level differential abundance methods](Community-Statistics/compare-genus-differential-abundance-tests.ipynb)
- [Differential abundance and phylum-level enrichment](Community-Statistics/test-feature-abundance-and-phylum-enrichment.ipynb)
- [Longitudinal analysis, networks, and classification](Analysis-Extensions/index.md)

Keep community-level tests such as PERMANOVA separate from feature-level
differential abundance, and report the dispersion caveat with PERMANOVA.

### Visualization example

The plotting notebook generates category palettes and continuous colour maps
from the same stored analysis objects.

```{image} _static/examples/plotting-categorical.png
:alt: ThetaVerse categorical colour palettes
:width: 100%
```

```{image} _static/examples/plotting-continuous.png
:alt: ThetaVerse continuous colour maps
:width: 100%
```

## Integration: combine cohorts deliberately

- [Cohort integration](integrate.md)
- [Leave-one-cohort-out validation for colorectal cancer](Analysis-Extensions/validate-crc-classification-across-cohorts.ipynb)

Verify feature overlap, assay semantics, source cohort labels, and group-by-cohort
confounding before applying any batch adjustment.

## Next track

Continue to [Genome-resolved analysis](genome-resolved.md) when contigs, MAGs,
genes, or annotation regions are the unit of interest.
