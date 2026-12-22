# ThetaVerse dev scientific audit and roadmap revision

Audit date 2026-12-04. Scope covers the Framework-only plan, senior
collaborator feedback, the current `dev` working tree, MAG tutorials,
package and website changes, and recent methodological papers (2023–2026). All
repository changes remain local and uncommitted. This audit made no commits,
pushes, tags, package-index releases, website deployments, or DNS edits.

## Audit methodology

This audit separates evidence into five classes to prevent runnable software
from being presented as established science:

| Evidence class | What it proves | What it does not prove |
| --- | --- | --- |
| Code and unit tests | Interfaces, contracts, and local numerical behavior | Real-tool equivalence or biological effects |
| Synthetic fixtures and notebooks | Teaching paths, object semantics, reproducible outputs | Real-cohort conclusions or external validity |
| Real-tool smoke tests | Executability under pinned versions and parameters | Cross-tool, cross-database, or cross-cohort robustness |
| Independent reference comparisons | Numerical or behavioral agreement on fixed inputs | All edge cases or scientific applicability |
| Real data and independent validation | Reproducible patterns within specific cohorts | Universal causal mechanisms or all settings |

L0–L4 maturity from the plan remains the maturity vocabulary, while this audit
additionally separates software contracts, reference equivalence, real-data
validation, and biological validation. Evidence requirements must be partitioned
by claim: schema competence, round-trip fidelity, numerical correctness,
scalability, provenance, and usability are legitimate primary results for a
framework paper without requiring prior biological validation, whereas real-tool
equivalence, real-cohort effects, and mechanistic claims require corresponding
levels of evidence.

Literature searches used primary papers and clearly labeled preprints,
recording retrieval dates, queries, venues, DOIs, evidence classes, and
limitations. Top-journal prestige was used only to prioritize screening, never
as a substitute for inspecting a paper's actual evidence.

## Summary conclusion

The current `dev` MAG-first direction aligns with senior feedback and
Framework-only positioning, and the four notebooks complete the software loop
from finished reports to a relational project. However, current work establishes
only that ThetaVerse can organize, query, and export MAG-related evidence—not
that it has completed scientific validation for MAG analysis or established the
plan's wastewater main case or full replay target.

The most severe problem is not missing APIs, but remaining disconnects among
scientific objects, validation evidence, and manuscript claims. Example scripts
mixed fixture identifier universes; the main tutorial track relies primarily
on synthetic data; real-tool, real-cohort, and external-user evidence remain
open; and packaging, release, and website work continued consuming effort needed
for core scientific closure.

Expanding feature count or pursuing an immediate public release is therefore not
recommended. The next stage should converge on one independently reproducible,
real-data-verifiable, externally user-testable MAG evidence workflow and rewrite
the manuscript narrative and tutorial structure around it.

## Code and tutorial audit

Recent `dev` edits concentrated on docs, notebooks, fixtures, CI, and the
website without altering `src/thetaverse`, `pyproject.toml`, `setup.py`, or
`MANIFEST.in`, making that round a narrative and instructional refactor rather
than core scientific closure.

Both the baseline and the `dev` delta matter. The repository already had a
frozen ThetaSpec, broad readers, typed relations/evidence, integrity-checked
bundles, numerical-reference tests, and fresh-kernel notebook checks. The
added value of `dev` lies in the MAG-first instructional entry, unified
synthetic fixtures, embedded outputs, output comparisons, and the wine-red
website; it did not close real-tool or biological validation gaps.

| Layer | Existing baseline | Added in dev | Still open |
| --- | --- | --- | --- |
| Data model | ThetaSpec 1.0, entities/relations/evidence, loss report | Tutorials show relation queries | Schema expressiveness and performance at real scale |
| I/O and bundles | Multi-tool readers, Parquet/Zarr bundles, round-trip tests | Coherent MAG fixtures and output comparison | Real-tool version matrix and full analysis artifact delivery |
| Numerics and statistics | Alpha/beta/ordination/PERMANOVA/PERMDISP reference tests | Sample-level MAG notebook | Statistical contract, real cohorts, independent validation |
| Provenance | Lineage graph, cache/resume, fault injection | Run manifest and input hashes | RO-Crate, separate acceptance for E7a–E7d |
| Instruction and site | Legacy module-centric notebooks | MAG-first IA, embedded outputs, wine-red theme | External-user summative study, real case |

| Severity | Finding | Evidence anchor | Assessment |
| --- | --- | --- | --- |
| High | `examples/mag.py` mixed `MAG1–MAG3` with Bakta `s1–s6` identifier universes | `examples/mag.py:43-45,64-67`; `tests/test_examples.py:64-76` | Script runs, but does not represent one coherent biological project; MAG3 exclusion works, leaving cross-report coherence |
| Medium | End-to-end bundle round-trips only the relational project by default; abundance, stats, quality/ANI tables, and manifest are external artifacts | `src/thetaverse/io/_bundle.py:171-179,245-260`; `docs/tutorials/mag/04-end-to-end.ipynb:363-401` | Scope wording issue, not data loss; narrow copy, register artifacts, or use `include_artifacts=True` |
| High | Tutorial project lacked sample–assembly–contig links | `src/thetaverse/integrate/_builder.py:285-306`; `docs/tutorials/mag/03-annotation-relations.ipynb:600-619` | Builder already supports per-sample/coassembly; fixture simply omitted assemblies |
| Medium | `assign_shared_unique_genomes` aliased AF as gene fraction | `src/thetaverse/mag/_mag.py:678-681,695-706` | Fallback was documented, but AF and gene fraction are not independent evidence and cannot share semantics |
| Medium | Path-based MIMAG screening retained only canonical quality columns | `docs/adr/0089-mimag-evidence-screen.md:12-26`; `src/thetaverse/mag/_mag.py:353-361`; `tests/test_mag_quality.py:102-107` | Accepted design, not an unknown defect; add marker-aware import or document file-based limits |
| Medium | Numerical parity tests are software-contract evidence, not biological validation | `tests/test_s3_numerical_reference.py:183-212,235-298`; `src/thetaverse/diversity/_stats.py:459-467,906-910` | Supports numerical correctness claims, not real-cohort conclusions |
| Medium | Real-tool, CAMI, external-user, and wastewater evidence remain open | `docs/developer/dev-handoff-2026-12-03.md:54-60`; `tests/test_e4_evidence.py:98-102,338-346` | 3813 passed does not imply L3–L4 completion |

### Must preserve

- MAG-first ordering for the initial tutorial track, clearly labeled preliminary.
- Sample-by-MAG orientation, post-filtering normalization, and explicit thresholds.
- Distinctions among quality scores, high screening, MIMAG evidence, and pairwise ANI.
- Typed relations, evidence status, loss reports, and the rule against promoting predictions to observations.
- Honest boundaries on the provenance graph: lineage does not equal exact replay.
- Fresh-kernel notebook execution and canonical output comparisons.

### Must fix

1. Unify identifier universes in `examples/mag.py` and add cross-report join assertions.
2. Clarify bundle scope: narrow full-path wording, register analysis artifacts, or use `include_artifacts=True` when full delivery is needed.
3. Add per-sample or co-assembly metadata and sample–assembly–contig links to the tutorial project.
4. Remove the `gene_frac = af` equivalence or require a truly independent gene-fraction column.
5. Add marker-aware import for path-based MIMAG screening, or clearly document that the file-based API returns `insufficient_evidence`.
6. Label abundance exports as percent of retained-MAG TPM so they are not misread as original community composition.

### Should remove or pause

- Cosmetic website and visual packaging polish before scientific coherence issues are closed (clean installs, pinned environments, and OS validation are not pauseable).
- Describing notebook runs, synthetic fixtures, reader tests, or bundle round-trips as biological validation or L4.
- Using shared/unique counts as strong conclusions while ANI, AF, and gene-fraction semantics remain conflated.

### Defer without deleting

Real assembly/binning, CAMI/mock, wastewater, GCMeta, and external-user studies remain plan requirements or planned evidence and cannot be replaced by the MAG-first tutorial.

## Tensions within the plan itself

The Framework-only plan states a clear problem, yet its text blends goals,
hypotheses, and delivered capabilities on the same level, creating scope creep:

| Plan statement | Current fact | Required handling |
| --- | --- | --- |
| Core question includes full replay | Provenance graph records lineage, not exact executable replay | Reframe core question around traceable, auditable, reproducible execution; mark exact replay as follow-on research |
| Contributions include two reference workflows | `dev` v1 has only a finished-report-to-project MAG software loop; neither read-based nor real genome-resolved has reached L4 | v1 delivery may focus on one slice, but manuscript scope needs an explicit owner decision; do not permanently delete the other |
| Main story is wastewater and receiving water | No qualifying real cohort exists; synthetic samples cannot substitute | Keep the main case as an unverified hypothesis; first validate methods on public or mock data |
| H1–H4 are scientific hypotheses | No real effects, independent cohorts, or mechanistic evidence exist yet | Write them in the manuscript as hypotheses and analysis plans, not results |
| "Metagenomics-native relational analysis framework" tagline | Lacks single-cell-grade unified representation, scale validation, and community adoption evidence | Retain as long-term vision, not a current scientific finding |

These tensions do not invalidate the plan; they mean targets must be split
into verifiable claims without sacrificing scientific boundaries for speed.

## Deep read of recent literature

This section is a structured narrative review, not a PRISMA systematic review.
Retrieval date: 2026-12-04, covering 2023-01-01 through 2026-12-04. MAG queries
used Europe PMC verified against DOI metadata; statistics, provenance, and
notebook queries used OpenAlex verified via Crossref. Preprints are labeled
separately and excluded from load-bearing evidence. Findings below indicate
consistency with the cited papers rather than proof of optimality.

### MAGs, pangenomes, and long reads

| Paper | Evidence type | Key implication for ThetaVerse |
| --- | --- | --- |
| Chklovski A, Parks DH, Woodcroft BJ, Tyson GW. **CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning.** *Nature Methods* 20, 2023. [DOI](https://doi.org/10.1038/s41592-023-01940-w) | Method benchmark plus experimental validation | CheckM2 completeness/contamination are first-class QC predictions, not complete MIMAG evidence; retain tool, model, database versions, and raw scores |
| Kim J, Kim N, Cha JH, Ma J, Lee I. **Comprehensive benchmarking of metagenomic binning tools reveals key factors for improved genome recovery.** *Nature Communications* 17, 2026. [DOI](https://doi.org/10.1038/s41467-026-71521-w) | CAMI, simulated, and real-data benchmarks | Binning mode, sample count, depth, chimerism, and bin integration must enter the workflow profile; avoid claiming a universal best binner |
| Han H, Wang Z, Zhu S. **Benchmarking metagenomic binning tools on real datasets across sequencing platforms and binning modes.** *Nature Communications* 16, 2025. [DOI](https://doi.org/10.1038/s41467-025-57957-6) | Cross-platform real-data benchmark | Short-read, long-read, hybrid, and single/co/multi-sample modes must be recorded and compared separately; predicted host/strain is not confirmed biology |
| Alvarez Saravia D, Rosenbaum A, Straub D, et al. *Bioinformatics* 42, 2026. [DOI](https://doi.org/10.1093/bioinformatics/btag628) | Community workflow software paper | Adopt pinned tool/container/database profiles and modular workflows without equating tool count to novelty or runnable pipelines to validated accuracy |
| Hennecart B, Belda E, de Lahondès R, Zucker JD, Prifti E. **StrainMake: reproducible hybrid metagenomics with MAG recovery and strain-level resolution.** *Bioinformatics* 42, 2026. [DOI](https://doi.org/10.1093/bioinformatics/btag212) | CAMI II strain-madness workflow evaluation | Dereplication and per-sample strain metrics should be explicit stages; higher contiguity from hybrid reads does not guarantee universal strain accuracy |
| Markkanen M, Putkuri H, Kičiatovas D, Mustonen V, Virta M, Karkman A. **Long-read metagenomics and methylation-based binning support the discovery of antibiotic resistance gene-host associations in complex communities.** *Genome Biology* 27, 2026. [DOI](https://doi.org/10.1186/s13059-026-04200-0) | Mock-community validation plus real wastewater analysis | Long-read phasing, methylation-supported binning, locus context, and host linkage must remain distinct evidence types; host association is not proof of HGT |
| Trinh P, Clausen DS, Willis AD. **happi: a hierarchical approach to pangenomics inference.** *Genome Biology* 24, 2023. [DOI](https://doi.org/10.1186/s13059-023-03040-6) | Simulations plus published real MAG cohorts | Pangenome/gene enrichment needs quality-aware denominators, assessed/unassessed genome sets, and QC sensitivity |
| Majernik SN, Beaver L, Bradley PH. **Small amounts of misassembly can have disproportionate effects on pangenome-based metagenomic analyses.** *mSphere* 10, 2025. [DOI](https://doi.org/10.1128/msphere.00857-24) | Real-cohort reanalysis | Contamination below 5% does not guarantee gene/pangenome safety; gene-to-species consistency and contamination diagnostics are needed |

### Statistics, provenance, workflows, and notebooks

| Paper | Evidence type | Key implication for ThetaVerse |
| --- | --- | --- |
| Wirbel J, Essex M, Forslund SK, Zeller G. **A realistic benchmark for differential abundance testing and confounder adjustment in human microbiome studies.** *Genome Biology* 25, 2024. [DOI](https://doi.org/10.1186/s13059-024-03390-9) | Comparative benchmark | Do not merely assert "DA works"; cover sparsity, zeros, effect size, confounding, cohort structure, and failure rates |
| Lin H, Peddada SD. **Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures.** *Nature Methods* 21, 2024. [DOI](https://doi.org/10.1038/s41592-023-02092-7) | Method development and evaluation | Add a sample-level repeated-measures contract; loci/genes cannot substitute for the biological experimental unit |
| Nickols WA, Kuntz T, Shen J, et al. **MaAsLin 3: refining and extending generalized multivariable linear models for meta-omic association discovery.** *Nature Methods* 23, 2026. [DOI](https://doi.org/10.1038/s41592-025-02923-9) | Method/software paper | Provenance must capture formula, normalization, offset, random effects, reference level, convergence, and software version—not scattered parameters |
| Chan LS, Li G. **Zero is not absence: censoring-based differential abundance analysis for microbiome data.** *Bioinformatics* 40, 2024. [DOI](https://doi.org/10.1093/bioinformatics/btae071) | Method paper | Add a zero policy separating structural zeros, sampling zeros, detection limits, and missingness; preserve raw and analyzed layers |
| Ramdas A, Barber RF, Candès EJ, Tibshirani RJ. **Permutation Tests Using Arbitrary Permutation Distributions.** *Sankhya A*, 2023. [DOI](https://doi.org/10.1007/s13171-023-00308-8) | Theoretical statistics | Permutations require justified distributions and exchangeability; record scheme, unit, seed, count, resolution, and Monte Carlo uncertainty |
| Leo S, Crusoe MR, Rodríguez-Navas L, et al. **Recording provenance of workflow runs with RO-Crate.** *PLOS ONE* 19, e0309210, 2024. [DOI](https://doi.org/10.1371/journal.pone.0309210) | Standard/software contribution | Export RO-Crate while separating provenance capture, lineage queries, bit-level replay, and semantic replay into four capabilities |
| Patel Y, Zhu C, Yamaguchi TN, et al. *Bioinformatics* 40, 2024. [DOI](https://doi.org/10.1093/bioinformatics/btae081) | Software paper | Workflow testing must cover parameter forwarding, expected outputs, failure propagation, cache invalidation, and clean-environment runs |
| Samuel S, Mietchen D. **Computational reproducibility of Jupyter notebooks from biomedical publications.** *GigaScience* 13, 2024. [DOI](https://doi.org/10.1093/gigascience/giad113) | Empirical audit | Notebooks must run cleanly top-to-bottom with pinned environments and archived inputs/outputs/seeds; executability does not equal scientific correctness or usability |
| Nguyen T, Gill W, Gulzar MA. **Are the Majority of Public Computational Notebooks Pathologically Non-Executable?** *MSR*, 2025. [DOI](https://doi.org/10.1109/MSR66628.2025.00070) | Large-scale empirical software study | Lint for hidden state, out-of-order cells, absolute paths, missing data, and stale outputs; "Run all" is only the minimum bar |
| Lin Y, Yang L, Li H, Qu H, Moritz D. **InterLink: Linking Text with Code and Output in Computational Notebooks.** *CHI*, 2025. [DOI](https://doi.org/10.1145/3706598.3714104) | Interactive system and user study | Tutorials should be narrative-first, linking each claim to its producing cell, output, parameters, and provenance |

### Literature-supported route assessment

Recent literature is consistent with ThetaVerse's framework-first positioning,
while showing that MAG recovery, QC, gene content, strain signals, and host
linkage cannot be collapsed into a single confidence score, nor can MAGs serve
as independent biological samples.

| Route | Contents | Advantages | Costs and risks | Assessment |
| --- | --- | --- | --- | --- |
| A. Importer-first relational/evidence layer | Typed importers, relation queries, round-trip, provenance | Fastest path to L1–L3; directly tests framework contributions | Looks like a format layer alone without reference analysis | Necessary architecture, insufficient alone as scientific contribution |
| B. Pinned short-read MAG reference workflow | QC/host removal, assembly, one default binning mode, CheckM2/GUNC, dereplication, per-sample abundance, annotation, relations; other modes as explicit profiles | Strongest first-paper story; executable, benchmarkable, replayable | High compute and database cost; tool/default drift; multi-mapping and co-assembly abundance ambiguity | Recommended as provisional v1 scientific slice once one default mode is chosen |
| C. Long-read/hybrid-first | HiFi/ONT/hybrid, methylation/phasing, strain candidates, long-read host/locus links | Higher resolution for repeats, haplotypes, mobile elements, and host linkage | High cost, platform dependence, heavier strain/host validation burden | v1.1 or small validation subset, not default v1 |

Adopt A as the architecture, B as the first deliverable scientific slice, and C
as typed evidence import and follow-on expansion. This combination is a
provisional scope under current evidence, not a literature-proven unique
optimum. ThetaSpec, schema competence, round-trip fidelity, numerical
correctness, provenance, and usability remain primary framework-paper evidence,
and choosing B must not delete the plan's two-workflow goal.

## Counter-evidence and scope adjustments

An independent counter-evidence search further bounded the route above; each
paper below was used to revise the audit rather than confirm prior advice.

| Paper | Counter-evidence | Audit revision |
| --- | --- | --- |
| Eisenhofer R, Nesme J, Santos-Bay L, et al. **A comparison of short-read, HiFi long-read, and hybrid strategies for genome-resolved metagenomics.** *Microbiology Spectrum*, 2024. [DOI](https://doi.org/10.1128/spectrum.03590-23) | Across 22 mouse fecal extracts, no single strategy won on all metrics: long reads led on assembly stats, 40 Gbp short reads led on refined bins, and hybrid led on continuity and mapping | Keep short reads as default, but add a P1 hybrid/long-read validation subset or explicitly exclude continuity, rare-biosphere, and host-linkage claims |
| Belliardo C, Maurice N, Pere A, et al. **Accurate MAG reconstruction from a complex soil microbiome through combined short- and HiFi long-reads metagenomics.** *Environmental Microbiome*, 2026. [DOI](https://doi.org/10.1186/s40793-026-00952-1) | Adding short-read coverage to HiFi contig binning raised MAG recovery by 24% in complex soil, mostly from low-abundance diverse lineages | Promote the hybrid stress test from P2 to P1; short-read-only v1 cannot claim full rare-biosphere coverage |
| Han H, Wang Z, Zhu S. **Benchmarking metagenomic binning tools on real datasets across sequencing platforms and binning modes.** *Nature Communications*, 2025. [DOI](https://doi.org/10.1038/s41467-025-57957-6) | Benchmarking 13 binners across platforms showed multi-sample binning outperformed single-sample across data types | One pinned workflow is insufficient; keep at least short-read single-sample and multi-sample profiles and treat platform and binning mode as scientific variables |
| Piccinno G, Thompson KN, Manghi P, et al. **Pooled analysis of 3,741 stool metagenomes from 18 cohorts for cross-stage and strain-level reproducible microbial biomarkers of colorectal cancer.** *Nature Medicine*, 2025. [DOI](https://doi.org/10.1038/s41591-025-03693-9) | Found reproducible strain-specific CRC signatures across 3,741 metagenomes from 18 cohorts | v1 does not claim universal strain resolution, yet the schema must retain strain entities/evidence tiers and strain biomarkers require targeted validation |
| Keefe CR, Dillon MR, Gehret E, et al. *PLOS Computational Biology*, 2023. [DOI](https://doi.org/10.1371/journal.pcbi.1011676) | Converts recorded provenance into executable code rather than storing and querying lineage alone | Importer-first alone cannot carry the framework contribution; implement at least one executable semantic replay in v1 or explicitly bound claims to E7a/E7b |
| Xu T, Zhu X, Lai X, et al. **Do papers tell the whole story? A benchmark and framework for uncovering hidden implementation gaps in bioinformatics.** *Briefings in Bioinformatics*, 2026. [DOI](https://doi.org/10.1093/bib/bbag509) | Paper–code inconsistencies frequently stem from unmentioned implementation details missed by ordinary unit tests | Add specification-to-code contract tests and separate code defects, scientific underspecification, and missing validation |
| Zhang G, Ristola P, Su H, et al. **BioArchLinux: community-driven fresh reproducible software repository for life sciences.** *Bioinformatics*, 2025. [DOI](https://doi.org/10.1093/bioinformatics/btaf106) | Reproducible software repositories, containers, WSL, and non-root installs are scientific infrastructure, not mere presentation | Pause cosmetic website polish, but never pause clean installs, pinned environments, container digests, or OS/package validation |

Accordingly, the revised route is not A plus one short-read workflow, but A
plus a small B-profile matrix plus a hybrid/strain stress test. This route still
does not claim universal long-read or strain resolution, yet genuinely tests
whether ThetaVerse's relation and evidence semantics work across platforms,
binning modes, and evidence tiers.

## Revised scientific narrative

The current narrative ("MAG analysis with evidence intact") points in the right
direction but is too broad. A more accurate v1 narrative is:

> ThetaVerse is an evidence-preserving relational layer for genome-resolved
> metagenomics, with one pinned short-read MAG reference workflow and typed
> imports for heterogeneous tools.

v1 does not claim best MAG recovery, complete pangenomes, universal strain
resolution, or exact replay. v1 can carry both framework results and one
biological reference slice. Framework claims include:

1. ThetaSpec expresses and validates IDs, coordinates, units, database versions,
   evidence types, and loss reports from heterogeneous MAG reports;
2. `Sample`, `Assembly`, `Contig`, `MAG`, `GeneLocus`, `FunctionConcept`, and
   annotations can be queried, subsetted, merged, and round-tripped in one typed
   project;
3. Numerical contracts, provenance capture, lineage queries, scalability, and
   notebook execution pass E1–E9 tests respectively;
4. One pinned short-read MAG workflow completes independent validation across
   CAMI, mock communities, and a real cohort;
5. Provenance, lineage, replay, and current-database replay are tested and
   reported separately;
6. Tutorials are not merely runnable, but completable by independent target
   users including error recovery.

## Revised tutorial information architecture

| Stage | Task | Additions or fixes needed |
| --- | --- | --- |
| 0 | Explain relations among MAG, assembly, sample, and evidence | Diagram distinguishing catalogue MAG, biological sample, assembly scope, and observation |
| 1 | Import and align quality, taxonomy, ANI, Bakta, dbCAN, CoverM | Unify identifier universe; add cross-report coherence checks |
| 2 | Quality, MIMAG, and redundancy | Fix file-based marker loss and AF/`gene_frac` semantics; preserve raw evidence |
| 3 | Sample-level abundance and statistics | Label percent of retained-MAG TPM; add statistical contract, zero policy, permutation scheme, and effect size |
| 4 | `gene–contig–MAG–sample–function` relations | Add sample–assembly–contig links; distinguish same contig, same MAG, co-abundance, imported prediction, and long-read phased |
| 5 | Real case | One public/mock MAG workflow plus a real-cohort subset; report failures and negative controls |
| 6 | Export and reproduction | Bundle includes abundance, stats, quality/ANI, manifest; export RO-Crate; test capture, query, and replay separately |
| 7 | External usability | Independent users, clean environments, counterbalanced tasks, completion/error/help metrics with CIs |

The current four notebooks may remain as software onboarding, but cannot replace
Stages 5 and 7.

## Statistical and benchmark governance

### Statistical contract required per analysis

- Experimental unit and dependence structure;
- Hierarchy of sample, donor, site, time, batch, and co-assembly;
- Zero policy, missingness policy, and detection limits;
- Compositional transformations and their applicability conditions;
- Hypothesis family, FDR procedure, and family identifier;
- Permutation scheme, exchangeability unit, seed, count, resolution, and Monte
  Carlo uncertainty;
- Effect sizes, confidence intervals, and sensitivity analyses;
- Software version, formula, offset, random effects, reference level, and
  convergence diagnostics.

### Benchmark layers that must stay separate

1. Underlying tool accuracy;
2. Wrapper fidelity;
3. Parser fidelity;
4. Object semantics and round-trip;
5. Relation queries and subset/merge;
6. Performance, memory, disk, and failure recovery;
7. External usability.

CAMI must cover at least low, medium, and high complexity plus strain-similarity
scenarios; mock communities must cover spike-ins, low abundance, strain
ambiguity, plasmid copy number, and abundance-unit recovery; real cohorts must
cover sample-level statistics, independent-cohort replication, and a small
culture/qPCR or isolate-anchored subset.

## Splitting provenance and replay

Plan sections E7–E8 should be split into four independent claims:

| Capability | Acceptance criterion |
| --- | --- |
| E7a provenance capture | Inputs, tools, containers, databases, parameters, outputs, and transformations are completely recorded |
| E7b lineage query | Results trace back to entities, relations, evidence, and sources without parsing log text |
| E7c bit-level replay | Bit-identical outputs under identical inputs, versions, and environment |
| E7d semantic/current-database replay | Result differences under explicit database or environment changes are quantified and explained |

RO-Crate and queryable graphs support E7a/E7b, but do not automatically prove
E7c/E7d.

## Next-round execution tasks

### P0: close concrete semantic and instructional coherence gaps first

| Task | Input | Action | Deliverable | Acceptance |
| --- | --- | --- | --- | --- |
| Unify MAG example | Existing example and fixtures | Use one identifier universe; add cross-report join assertions | Coherent example, TSVs, figures | All reports cover the same MAG/sample set; MAG3 exclusion stays active |
| Add sample–assembly–contig | Builder and tutorials | Supply per-sample/co-assembly metadata and explicit links in tutorials | Typed project | MAGs/loci trace back to samples or co-assembly contributors |
| Fix ANI semantics | `_mag.py` | Remove `gene_frac = af` equivalence or narrow API explicitly to AF screening | API, tests, docs | AF and gene fraction no longer share semantics |
| Clarify MIMAG file boundary | ADR 0089 and reader | Keep accepted design; add marker-aware import or state file-based limits clearly | Docs, optional reader, tests | Missing markers are neither misread as unknown defects nor faked as high-quality |
| Clarify bundle scope | End-to-end notebook and bundle | Narrow prose, register analysis artifacts, or use `include_artifacts=True` | Docs or artifact registry | Full-path wording matches actual reload scope |
| Minimal statistical contract | Stats API and tutorials | Pin experimental unit, zero policy, hypothesis family, permutation scheme, and effect-size fields | Schema, tests, notebook | Every result table traces to complete statistical settings without rewriting all stats APIs |
| Environment and install reproducibility | Package and constraints | Pin Python, dependency lock, container digest, clean install, and OS smoke | Reproducible environment record | Clean install and MAG smoke pass on specified OS without equating site polish to packaging |

### P0 execution results (2026-12-04)

| Task | Status | Evidence |
| --- | --- | --- |
| Unify MAG example | Completed | `examples/mag.py` uses `docs/tutorials/data/mag` exclusively; `tests/test_examples.py` checks MAG ID alignment across quality, CoverM, ANI, and Bakta |
| sample–assembly–contig | Completed | Fixtures add `assemblies.tsv` and `assembly_samples.tsv`; notebook traces reach Assembly and Sample |
| ANI semantics | Completed | `min_gene_frac` disabled by default; missing explicit `gene_frac` raises error; regression tests added |
| MIMAG file boundary | Documented with regression tests | ADR 0089, API docs, and docstrings state canonical path-reader limits; marker-file regression added |
| Bundle scope | Completed | End-to-end bundle includes retained-MAG abundance assay, six registered artifacts, and manifest; reconciled after reload |
| Abundance metric | Completed | Outputs standardized to percent of retained-MAG TPM across tables, figures, and manifest |
| Minimal statistical contract | Completed | Notebook and manifest record experimental unit, dependence, zero policy, hypothesis family, permutation, effect size, and uncertainty |
| Environment and install reproducibility | Retained existing gate | No new container added; constraints, clean install, and CI kept; P1a must add container digest |

P0 targeted regressions: ANI/MIMAG/MAG readers 37 passed, 1 skipped; examples
8 passed; fast doc contracts 206 passed; nbmake 4 passed; output comparison 4
passed. Strict Sphinx, HTML5, local links, and mobile axe all passed. Post-P0
full aggregate runs hung repeatedly in Windows legacy subprocess tests; SRA 29
passed, fastp 19 passed, and fault recovery 26 passed were re-run individually,
so pre-P0 full-suite totals are not presented as post-P0 totals.

### Self-critique after P0

P0 resolved concrete semantic and instructional coherence gaps, but must not be
described as scientific closure. New checks surfaced further limitations:

| Issue | Fact | Impact | Next step |
| --- | --- | --- | --- |
| Bundle still contained absolute paths | Generated `project.thetaverse/manifest.json` still held 20 Windows absolute path markers | File reloads, but cross-machine portability is incomplete | Record relative artifact paths in bundle export and place raw absolute paths in a separate local provenance sidecar |
| Example coherence tests still thin | Tests checked fixture file ID consistency, not actual joins across example outputs | Proves inputs share a universe, not that the example built a coherent project | Add output-level cross-report join and project trace assertions |
| Statistical contract not yet an API contract | Written only to tutorial JSON and manifest | Other analysis paths do not automatically carry these fields | In P1, build a small result-metadata schema before touching all stats APIs |
| Misleading ANI function name | `assign_shared_unique_genomes` actually only performs hit screening | Name may mislead users into assuming shared/unique calling is complete | Add `screen_ani_hits` API and mark old name as deprecated alias |
| Missing MIMAG marker-aware import | Path-based limits only documented | File-based high-quality screening remains unavailable | In P1, add an explicit marker-preserving reader or keep explicitly unsupported |
| Single coassembly case | Only one coassembly with eight contributors | Does not cover per-sample assemblies, duplicate contig IDs, cross-assembly scopes, or scale | Add an assembly-scope matrix in P1 benchmarks |
| Full aggregate regression incomplete | Windows legacy subprocess tests hung during aggregate runs, passing individually | Cannot claim all-green full suite post-P0 | Run full matrix on Linux CI; keep per-file regressions on Windows |

P0 is therefore properly scoped as a semantic and tutorial patch, not framework
validation. Before P1a, finish the three small fixes (bundle relative paths,
output-level coherence tests, and ANI API naming) before entering the real-tool
pilot.

### P0.1 execution results

| Task | Status | Evidence |
| --- | --- | --- |
| Bundle relative paths | Completed | Portable manifests contain no Windows or POSIX absolute paths; artifact payloads use bundle-relative paths; original paths live in `local_provenance.json` sidecar; 40 bundle/project tests pass |
| Output-level coherence | Completed | Example exported quality, CoverM, Bakta, and ANI/AF tables align on retained MAGs; tests check percentages, thresholds, excluded MAGs, and orphan keys; 8 example tests pass |
| ANI API naming | Completed | Added `screen_ani_hits`; old name kept as deprecated alias; explicit `min_gene_frac` still requires an independent column |
| P1a preflight | Implemented, currently `blocked` | `tools/evidence/mag_preflight.py` inventories two short-read profiles; all 8 tools and 2 databases missing locally, no workflow run |

P0.1 remains software and instructional closure, not real-tool or biological
validation. The statistical contract API, MIMAG marker-aware reader,
coassembly-scope matrix, and Linux full regression remain open.

### Framework gates (parallel to pilot, cannot be skipped)

| Gate | Acceptance scope |
| --- | --- |
| E1 schema competence | Positive and negative cases for valid and invalid entities, relations, evidence, units, and versions |
| E2 golden I/O and round-trip | No silent loss of IDs, coordinates, units, sparse structure, conflicts, or loss reports |
| E3 numerical coverage | Reference-implementation parity and boundary conditions for every v1 statistical function |
| E6 relation query and scaling | Reproducible queries, I/O, memory, and latency on real-scale cohorts |
| E8 cache and failure recovery | Explicit evidence for corrupt caches, failed reruns, stale databases, and interrupted recovery |

These gates do not equal biological validation, yet are core Framework-only
evidence that must not be paused while advancing the MAG workflow.

### P1: build scientific closure in phases

| Phase | Task | Deliverables | Gate to next phase |
| --- | --- | --- | --- |
| P1a | Short-read profile matrix pilot | Direct CLI parity, failure artifacts, and cache invalidation on single-sample and multi-sample pinned profiles | Reproducible under fixed versions and databases; wrapper fidelity and tool accuracy reported separately |
| P1b | Hybrid/long-read stress test | Hybrid or long-read subset on a complex community comparing contiguity, mapping, rare-biosphere recovery, and host/locus evidence | Explicit platform-specific strengths and limits without generalizing to universal superiority |
| P1c | Benchmark expansion | CAMI low/medium/high complexity, mock communities, negative controls | Report genome fraction, purity, completeness, ARI, chimerism, HQ/MQ, and abundance recovery |
| P1d | Relation-rich real case | Real-cohort subset with ARG/MGE/CAZyme or host/locus evidence; add targeted strain validation where needed | Clear sample-level statistics, confounding, sensitivity, and independent-validation boundaries |
| P1e | Provenance, specification, and usability | RO-Crate, E7a–E7d, specification-to-code tests, external-user tasks | Four provenance capabilities verified separately; implementation matches scientific contracts; usability reports independent users and CIs |

P1 must not be run as one giant parallel push. Complete P1a first to confirm
tools, databases, compute, and failure modes are under control before entering
P1b/P1c. P1d requires separate approval of data, ethics, compute, and validation
protocols.

P1a preflight was implemented and run on 2026-12-04 (`docs/developer/mag-p1a-preflight.md`,
`tools/evidence/mag_preflight.py`). Local status is `blocked` because all eight
required executables and the GTDB-Tk and CheckM2 databases were absent; no
workflow ran, and no stubs were substituted for real tools.

### P2: follow-on extensions

- Full long-read/hybrid workflows beyond the P1 stress test;
- Complete pangenome and strain-resolved analyses;
- Read-based reference workflow;
- GCMeta interoperability;
- Wastewater main case;
- Agent, GPU, Web, and public deployments.

## Literature search log

MAG searches used Europe PMC `resultType=core` bounded to 2023-01-01 through
2026-12-04 and verified against DOIs.

| Search strand | Representative query | Hits | Use |
| --- | --- | --- | --- |
| MAG/binning broad | `metagenomic binning OR MAG binning OR metagenome-assembled genomes` | 239 | Initial screening |
| Long-read | `long-read metagenomics` | 118 | Selecting long-read and host-linkage evidence |
| Hybrid assembly | `hybrid metagenome assembly` | 3 | Selecting StrainMake |
| Pangenome | `pangenome AND metagenomic` | 64 | Selecting `happi` and misassembly studies |
| Strain-resolved | `strain-resolved AND metagenomic` | 38 | Assessing v1 suitability for strain claims |
| MAG abundance | `MAG abundance` | 7 | Confirming sample-level abundance validation gaps |
| Genome quality | `genome quality AND metagenome` | 29 | Selecting CheckM2 and QC boundaries |
| Dereplication | `dereplication AND genome` | 81 | Confirming dereplication as an explicit stage |

Statistics, provenance, and notebook searches used OpenAlex discovery with
Crossref verification.

| Search strand | Representative query | Hits | Use |
| --- | --- | --- | --- |
| Compositional DA | `compositional microbiome differential abundance zeros ANCOM-BC LINDA` | 48 | Selecting benchmarks, multigroup methods, and zero policies |
| Pseudoreplication | `title.search:pseudoreplication` | 22 | Experimental-unit audit |
| Permutation | `title.search:permutation`; `Bioinformatics permutation microbiome` | 4997; 20 | Theoretical justification (broad query had high noise) |
| Multiple testing | `Bioinformatics multiple testing microbiome` | 221 | Hypothesis-family logging |
| Provenance/replay | `provenance replay lineage scientific workflows reproducibility` | 1060 | Selecting RO-Crate and queryable provenance |
| Workflow | `workflow managers and community workflow collections` | 241; 196; 178 | Selecting NFTest and workflow-testing principles |
| Notebook | `title.search:notebook`; `narrative notebooks` | 3771; 644 | Selecting reproducibility, hidden-state, and narrative-link studies |

Screening was purposive rather than a full PRISMA duplicate-free dual-reviewer
screen. Three initially guessed DOIs that failed lookup were discarded; preprints
were excluded from load-bearing evidence.

The counter-evidence search was likewise performed on 2026-12-04 via Europe PMC
REST and Crossref across short-read vs. HiFi/hybrid comparisons, complex soil
MAG recovery, binning modes, strain-level cohort biomarkers, provenance replay,
paper–code consistency, and reproducible software repositories. Eight
peer-reviewed papers were included to revise the roadmap rather than confirm
prior suggestions.

## Self-critique of this audit

After an independent red-team review, several conclusions in the earlier draft
of this audit were overly strong, overly broad, or risked introducing new scope
drift:

### Problems in the earlier audit draft

1. **Describing a provisional delivery slice as a literature-established route.**
   Selected papers show only that a short-read MAG workflow is executable and
   benchmarkable, not that it is the optimal first paper. Framework-only core
   contributions remain ThetaSpec, unified objects, relation semantics, and
   reproducible infrastructure, and both reference workflows remain plan
   requirements that a single MAG tutorial cannot permanently replace.
2. **Incorrectly gating all main-text claims on biological validation.** Schema
   competence, round-trip fidelity, numerical correctness, scalability,
   provenance, and usability are valid framework results. Restricting main-text
   claims solely to real data and biological validation was overly strict and
   has been replaced with claim-specific evidence rules.
3. **Mistaking an accepted design for a defect.** Dropping marker columns in
   path-based MIMAG reading is an explicit decision in ADR 0089, with tests
   pinning `insufficient_evidence`. The right task is adding marker-aware import
   or documenting the limit, not fixing a nonexistent unknown bug.
4. **Mistaking missing tutorial inputs for missing builder capability.**
   `build_project` already supports per-sample and coassembly metadata; the
   gap was simply that notebooks omitted assemblies.
5. **Treating bundle-scope ambiguity as high-severity data loss.** Bundles
   retain external artifact references by default and support
   `include_artifacts=True`. Narrow copy or register artifacts first rather than
   assuming a format defect.
6. **Overly coarse P0/P1 tasks.** The prior draft lumped full statistical
   contracts, CAMI, mocks, real cohorts, RO-Crate, replay, and summative
   usability into one phase without pilot gates, inviting another unclosed backlog.
7. **Venue and topic bias in literature selection.** Records skewed toward
   software/workflow/notebook venues with thinner coverage of foundational
   schemas, biological cases, and counter-evidence. All route phrasing has
   been downgraded from "literature proves" to "selected literature is
   consistent with".
8. **Counter-evidence overturned a single-profile route.** Cross-platform and
   complex-soil studies show a single short-read profile misses contiguity,
   rare-biosphere, and host-linkage evidence; strain cohort studies show strain
   evidence cannot be absent from the schema layer. The route was revised to a
   small B-profile matrix plus a hybrid/strain stress test.
9. **Treating all packaging work as overhead was too sweeping.** Clean installs,
   dependency locks, container digests, and OS validation are scientific
   reproducibility infrastructure; what should pause is cosmetic polish, not
   environment reproducibility.

### Revised judgment

The soundest path is not freezing a short-read-only route prematurely, but
completing P0 semantic fixes followed by the P1a short-read profile-matrix
pilot. P1a tests faithful tool execution only without bearing biological claims.
P1b hybrid/long-read stress tests and a P1d relation-rich real case then test
ThetaVerse's differentiation: a relation-rich case must include at least one
gene–contig–MAG–ARG/MGE/CAZyme or host/locus evidence layer rather than QC and
abundance alone. Only when such cases hold can Framework-only contributions be
tested on real data.

Whether full long-read/hybrid, pangenome, and strain workflows enter v1 remains
open, though targeted stress tests and strain-aware schemas moved up to P1.
They should neither be deleted by default nor promoted merely for higher
resolution; decisions should hinge on whether the relation schema expresses
their evidence, real data availability, verification cost, and whether existing
platforms already provide equivalent capability.

### Questions still unanswered

- Is ThetaSpec 1.0 expressive enough for pangenomes, strain haplotypes,
  long-read phasing, and methylation-supported binning, or will it need a
  migration?
- How do the relation graph and bundle perform in queries, I/O, and memory on
  real-scale cohorts?
- Compared with existing genome-resolved platforms, does ThetaVerse's
  measurable difference remain relations, evidence, and provenance rather than
  being yet another pipeline?
- Do licenses of real tool databases, reference genomes, and cohort datasets
  permit public benchmark and tutorial redistribution?
- External-user studies belong after workflows stabilize and should not consume
  heavy resources prematurely.

## Final verdict

If stripped down and rebuilt from essentials, what ThetaVerse should defend most
strongly are typed entities, explicit relations, evidence status, measurement
semantics, loss reports, and provenance boundaries. What should be cut first is
using tool counts, notebook counts, website completion, and release engineering
as proxies for scientific progress.

Keep MAG-first without freezing the roadmap prematurely: execute the
importer-first evidence layer, P0 semantic fixes, and a small short-read
profile-matrix pilot first, then evaluate verifiability via hybrid/strain stress
tests and a relation-rich real case. Do not delete full long-read, pangenome,
strain, read-based, or wastewater workflows, and do not promote them into v1
merely from tutorial momentum or literature enthusiasm.
