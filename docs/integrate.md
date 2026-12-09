# Cohort integration

Multi-cohort integration has two separate problems: aligning feature spaces and
separating technical batch structure from biology. ThetaVerse makes the
mechanical merge explicit and preserves the uncorrected object so the effect of
any adjustment can be inspected.

This chapter derives two cohorts from the bundled `site` column. The same code
applies to independent studies after you verify compatible feature IDs, assay
semantics, and units.

## Load and split the fixture

```python
import thetaverse as tv

base = tv.io.read_abundance_table(
    "data/counts.tsv",
    sample_metadata="data/samples.tsv",
    assay_type="taxonomy",
)

cohorts = {
    "north": base.subset(obs=base.obs["site"] == "north"),
    "south": base.subset(obs=base.obs["site"] == "south"),
}

for label, cohort in cohorts.items():
    cohort.obs["cohort"] = label
    print(label, cohort.shape)
```

In a real study, keep the source cohort on every sample even before merging.
Do not infer cohort from filename order.

## Inspect feature overlap

```python
shared = tv.integrate.shared_features(list(cohorts.values()))
print("shared features:", len(shared))
print("union features:", len(set().union(*(set(c.var_names) for c in cohorts.values()))))
```

- `join="inner"` keeps only features measured in every cohort.
- `join="outer"` keeps the union and fills absent features.

An outer join with `fill_value=0` asserts that an absent feature was measured
and not found. That may be false when cohorts used different reference
databases. Prefer an inner join when the distinction matters, or preserve
missingness explicitly.

## Merge with source labels

```python
merged = tv.integrate.merge_tdata(
    cohorts,
    join="outer",
    batch_key="cohort",
    sample_prefix=True,
    name="north-south",
)

print(merged.shape)
print(merged.obs.groupby(["cohort", "group"]).size())
```

`sample_prefix=True` prevents collisions when independent cohorts reuse sample
IDs. The mapping keys become the values in `obs["cohort"]`.

`merge_tdata` refuses conflicting measurement contracts or feature-database
annotations. Use `merge_projects` when you need to preserve alternative
semantics instead of forcing them into one matrix.

## Summarize batch structure before correcting

```python
summary = tv.integrate.batch_summary(merged, batch_key="cohort")
print(summary)
```

Review:

- sample count per cohort;
- mean and median depth;
- mean richness;
- number of detected features;
- the group-by-cohort table from the merge step.

## Run result

The `site` column in the bundled metadata produces two balanced cohorts:

| Cohort | case | ctrl |
| --- | ---: | ---: |
| north | 6 | 6 |
| south | 6 | 6 |

| Cohort | Samples | Mean depth | Median depth | Mean richness | Features detected |
| --- | ---: | ---: | ---: | ---: | ---: |
| north | 12 | 20,945.5 | 20,079.5 | 60.0 | 60 |
| south | 12 | 20,426.3 | 18,759.5 | 60.0 | 60 |

```{image} _static/examples/cohort-summary.png
:alt: Mean sequencing depth and observed richness for the north and south synthetic cohorts
:width: 100%
```

Depth and richness are similar in this fixture, and both cohorts contain the
same case/control balance. That makes the example suitable for demonstrating
the merge and correction API without perfect cohort–biology confounding.

If every case is in one cohort and every control in another, cohort and biology
are perfectly confounded. No adjustment can recover that contrast.

## Transform before location/scale correction

Batch correction is additive. Apply it to an appropriate transformed matrix,
not raw counts.

```python
relative = tv.pp.relative_abundance(merged)
transformed = tv.pp.clr(relative)

print(sorted(transformed.layers))
```

The raw counts and relative-abundance matrices remain available as layers.
Keep `transformed` as the uncorrected evidence.

## Apply a transparent correction

```python
corrected = tv.integrate.correct_batch_effect(
    transformed,
    batch_key="cohort",
    method="center",
    out_layer="cohort_centered",
    group_key="group",
)

tv.pp.validate(corrected, allow_negative=True)
print(sorted(corrected.layers))
print(corrected.provenance.operations()[-3:])
```

`method="center"` subtracts each cohort's per-feature mean and adds the global
mean back. `method="standardize"` also equalizes spread, but requires at least
two samples per cohort.

This is a transparent location/scale adjustment, not ComBat. It has no
empirical-Bayes shrinkage and can be noisy with few samples. `group_key` makes
complete confounding visible; it does not add biology to the correction model.

## Compare branches explicitly

A defensible report keeps both branches:

```python
uncorrected_path = tv.io.save_tdata(
    transformed, "output/integrate/uncorrected", overwrite=True
)
corrected_path = tv.io.save_tdata(
    corrected, "output/integrate/cohort-centered", overwrite=True
)

print(uncorrected_path)
print(corrected_path)
```

For each downstream result, state which branch produced it, which features were
shared, how missing features were handled, and whether the conclusion changes
under reasonable alternatives.

## Harness equivalent

In ThetaVerse Harness, `thetaverse_integrate_cohorts` performs a reviewed merge
and optional correction through MCP. The Data workspace should already record
cohort, batch, group, assay semantics, and input paths. The tool returns a
durable job; inspect its manifest and outputs before accepting the result.

See the [Harness: managed execution for ThetaVerse](harness.md) for the CLI/Web workflow and the
[scientific workflow contract](harness.md#scientific-workflow-discipline).

## Common errors

- **Zero-filling unmeasured features** — choose inner join or explicit
  missingness when zero does not mean “measured and absent.”
- **Correcting raw counts** — use a transformed matrix appropriate for additive
  adjustment.
- **Discarding the uncorrected branch** — save it for sensitivity analysis.
- **Claiming batch removal proves biology** — report confounding, effect sizes,
  and sensitivity to the adjustment choice.

## Next

Continue to [Multi-assay projects](project.md) to connect multiple assays and explicit
evidence in one `MuThetaData`.
