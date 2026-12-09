# Case studies

Case studies combine multiple tutorial steps around a concrete dataset or
research question. They are best used after the core learning path.

## Synthetic end-to-end study

- [End-to-end study](end_to_end.md)

This study runs the complete downstream chain on the bundled 24-sample count
fixture, saves the `ThetaData`, assembles a synthetic annotation project, and
demonstrates the semantic guard that prevents MAG rows from being treated as
sample replicates.

## Published cohort: Zeller 2014 colorectal cancer

- [Case study: The Zeller 2014 colorectal cancer cohort](Community-Statistics/zeller-2014-colorectal-cancer.ipynb)

This example uses published stool metagenome profiles to examine diversity,
community composition, and differential abundance. It is a reanalysis example,
not a new clinical validation.

## Archived public MAG: CAZyme evidence

- [Trace CAZyme evidence in a public activated-sludge MAG](MuThetaData/trace-cazyme-evidence-in-a-public-mag.ipynb)

This example checks archived domain hits against gene and contig records, then
repeats the comparison after saving and reloading the project. The counts
describe predictions from one MAG.

```{image} _static/examples/cazyme-family-counts.png
:alt: Archived dbCAN domain hits and distinct annotated genes for the public MAG
:width: 100%
```

| Family | Domain hits | Distinct annotated genes |
| --- | ---: | ---: |
| GH13 | 214 | 9 |
| GH30 | 37 | 5 |
| GH2 | 23 | 1 |
| GT2 | 17 | 15 |
| AA1 | 13 | 5 |
| CE1 | 13 | 13 |

A family can contain many domain hits from the same gene. The two columns are
therefore reported separately rather than treated as interchangeable counts.

## Cross-cohort classification

- [Leave-one-cohort-out validation for colorectal cancer](Analysis-Extensions/validate-crc-classification-across-cohorts.ipynb)

This example evaluates whether a classifier transfers across cohorts. Keep the
split unit, cohort identity, feature universe, and performance denominator with
the result.

```{image} _static/examples/cross-cohort-auc.png
:alt: Leave-one-cohort-out ROC AUC for five colorectal cancer cohorts
:width: 100%
```

| Held-out cohort | Test samples | ROC AUC |
| --- | ---: | ---: |
| FengQ_2015 | 107 | 0.855 |
| HanniganGD_2017 | 55 | 0.613 |
| VogtmannE_2016 | 104 | 0.764 |
| YuJ_2015 | 128 | 0.888 |
| ZellerG_2014 | 157 | 0.818 |

The pooled random-split AUC is 0.843, while the leave-one-cohort-out mean is
0.788. The difference is a reminder that cohort structure affects apparent
classifier performance.

## Reporting checklist

For every case study, preserve:

- input identity and provenance;
- sample and feature orientation;
- filtering and transformation choices;
- group, batch, cohort, and subject structure;
- full result tables and denominators;
- software and database versions;
- failed or skipped steps;
- limitations and recommended validation.

A successful computational case study does not by itself establish causality,
mechanism, diagnosis, or experimental validity.
