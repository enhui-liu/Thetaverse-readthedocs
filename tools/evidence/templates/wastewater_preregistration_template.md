# Wastewater and receiving-water preregistration template

Status: **not_started**

> This is a template, not a preregistration or a result. Replace every `[pending]`
> with a decision made before outcome inspection. Do not populate inferred values.
> The readiness checker assesses declared metadata only; it does not establish
> biological independence, treatment effects, mobility, host linkage or validation.

## 1. Study identity and frozen materials

- Study title: [pending]
- Preregistration version and date: [pending]
- Protocol and analysis-code commit: [pending]
- Manifest SHA256: [pending]
- Metadata SHA256: [pending]
- Raw-read file checksums: [pending]
- Workflow, tool and container versions: [pending]
- ARG, MGE, CAZyme, taxonomy and host-reference database versions/checksums: [pending]
- Cohort access and governance approvals: [pending]

## 2. Cohort and analysis unit

- Primary statistical unit: one independent biological sample.
- Discovery cohort definition and target size: [pending]
- Independent validation cohort definition and target size: [pending]
- Required stages: influent, treatment, effluent, receiving water.
- Per-stage sample targets: [pending]
- Site, season, depth and batch definitions: [pending]
- Inclusion criteria: [pending]
- Exclusion criteria, fixed before outcome inspection: [pending]
- Repeated-measures, pairing and coassembly handling: [pending]
- Explicit `independent_sample` declaration rule: [pending]
- How declared independence will be reviewed without treating row count as proof: [pending]

## 3. Hypotheses

### H1 — Total ARG and MGE-evidence ARG are not equivalent

Treatment may reduce total ARG abundance without a proportional reduction in ARG
with same-contig MGE evidence. State the directional or equivalence hypothesis,
contrast and decision rule: [pending]

### H2 — Evidence levels produce different risk rankings

Abundance-only, same-contig, same-MAG and imported host-prediction evidence may
produce different high-priority ARG/MGE combinations. State the ranking comparison
and agreement metric: [pending]

### H3 — A small set of host lineages maintains ARG/MGE reservoirs

A small number of high-quality MAGs may be associated with multiple ARG or MGE
features across stages. State the quality threshold, persistence definition and
evidence-type restriction: [pending]

### H4 — Host function may explain environmental persistence

Hosts carrying high-priority ARG/MGE relations may show particular CAZyme,
carbon-utilisation or environmental-adaptation functions. State the functional
contrast and limits on causal interpretation: [pending]

## 4. Endpoints and feature definitions

- Primary endpoint(s): [pending]
- Secondary endpoint(s): [pending]
- Total ARG abundance definition and normalisation: [pending]
- Same-contig MGE-associated ARG definition: [pending]
- Same-MAG ARG/MGE definition: [pending]
- Imported host-prediction definition and provenance fields: [pending]
- Housekeeping-gene negative-control definition: [pending]
- Missing, zero and below-detection handling: [pending]
- Compositional transformation and zero replacement, if used: [pending]
- Evidence type/status retained for every relation: [pending]

## 5. Statistical models

- Primary model family and link function: [pending]
- Fixed effects: treatment stage, site, season, depth, batch and prespecified covariates.
- Repeated-measures or pairing random effects/intercepts: [pending]
- Coassembly or site clustering strategy: [pending]
- Model diagnostics and misspecification criteria: [pending]
- Covariate selection and confounding rules: [pending]
- Multi-feature or multi-endpoint testing family: [pending]
- Software, versions and seeds: [pending]

## 6. Power analysis and minimum detectable effect

- Power-analysis method and software/version: [pending]
- Assumptions for effect size, variance, dispersion and missingness: [pending]
- Alpha and target power: [pending]
- Minimum detectable effect for each primary endpoint: [pending]
- Per-stage and total independent-sample justification: [pending]
- Plan if observed independence or power is lower than declared: [pending]

## 7. Multiplicity, effect sizes and uncertainty

- Primary testing family and BH-FDR procedure: [pending]
- BH-FDR threshold: `q < 0.05` unless changed here before inspection: [pending]
- Effect-size measure for each endpoint/model: [pending]
- Two-sided 95% confidence-interval method: [pending]
- Reporting of all tested features, including null and failed tests: [pending]
- Rules for distinguishing statistical significance from biological relevance: [pending]

## 8. Negative controls

- Non-mobile housekeeping genes: [pending]
- Randomised-relation network/enrichment controls: [pending]
- Permutation scheme and number of permutations: [pending]
- Systematic false-positive criterion and pause rule: [pending]
- Lab/technical blanks or extraction controls, if available: [pending]

## 9. Sensitivity analyses

- MAG completeness/contamination quality thresholds: [pending]
- Alternative database versions or frozen database subsets: [pending]
- Relation status/evidence-level restrictions: [pending]
- Alternative compositional or zero-handling choices: [pending]
- Pairing/coassembly and batch-model alternatives: [pending]
- Stage, site, season or depth subset checks: [pending]

## 10. Independent validation

- Validation cohort is declared by `cohort=validation`; this is not a result.
- Primary direction-of-effect criterion: [pending]
- Effect-size or ranking agreement criterion: [pending]
- Features/endpoints carried into validation without reselection: [pending]
- Validation model refitting and covariate handling: [pending]
- BH-FDR scope within validation: [pending]
- Discordance and failed-replication reporting rule: [pending]

## 11. Interpretation limits

- Co-occurrence is not co-location.
- Same-MAG membership is not confirmed host linkage.
- Imported host prediction is not experimental confirmation.
- MGE association is not demonstrated mobility.
- Environmental association is not horizontal transfer.
- A negative H1-H4 result is valid and will be reported as negative.

## 12. Deviations and reporting

- Prespecified deviation categories and approval process: [pending]
- All deviations will be dated and reported with rationale: [pending]
- Result tables will retain evidence type/status and provenance: [pending]
- Analysis status remains `not_started` until execution evidence exists: [pending]
