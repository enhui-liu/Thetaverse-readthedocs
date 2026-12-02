# Biosynthetic gene clusters

First [choose the reader for the available antiSMASH or GECCO report](read-bgc-reports.md) and record the assembly and coordinate convention. Then use the [region-counting notebook](count-bgc-regions-and-product-labels.ipynb) to distinguish predicted regions from their product labels.

An antiSMASH region can have multiple product labels. Count distinct regions by identity and count label assignments by region and label. The notebook plots both denominators on synthetic records. Each reader retains its source coordinate convention. Chemical production requires other evidence beyond a predicted product class.

```{toctree}
:hidden:

read-bgc-reports
count-bgc-regions-and-product-labels
```
