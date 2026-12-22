# GCMeta development and validation record (2026-11-05)

> **English summary.** This is a historical stage record for the GCMeta import
> prototype, not a completion report for the Framework plan. Current priorities,
> Sample/MAG semantics, L0–L4 status and remaining work are in
> {doc}`../developer/maturity-inventory` and
> {doc}`../developer/thetaspec-freeze-decision`. VF/BGC/defense are not
> first-paper core claims, and GCMeta does not replace the wastewater and
> receiving-water main case.
>
> The stage delivered offline GCMeta import, catalogue objects, several native
> annotation readers and comparison analyses. It did not rebuild the GCMeta
> database, execute every functional layer with real tools or establish complete
> metagenomic coverage. See {doc}`gcmeta-catalogues` for the interface and
> {doc}`../api/catalogue` for the API.

> **Historical stage record.** The run results on this page correspond to the
> GCMeta import prototype, not a completion report for the Framework plan. See
> {doc}`../developer/maturity-inventory` and
> {doc}`../developer/thetaspec-freeze-decision` for current priorities,
> Sample/MAG semantic rework, L0–L4 standing, and remaining work.
> VF/BGC/defense are not first-paper core claims, and GCMeta does not replace
> the wastewater–receiving-water main case.

This stage delivered **Phase 1 of offline GCMeta connection, catalogue objects,
several native annotation readers, and comparative analyses**. It extends the
analytical backbone provided by the external reference workflow, connecting
public resources and existing specialized tools through unified objects. It did
not rebuild the GCMeta database, run all functional layers with real tools, or
support claims of "covering the entire metagenomics domain".

See {doc}`gcmeta-catalogues` for the interface and {doc}`../api/catalogue` for
the API.

## Implemented scope and boundaries

| Module | Actual delivery in this stage | Remaining validation or capabilities |
| --- | --- | --- |
| `tv.catalogue` | Independent MAG identity, multi-catalogue membership, separation of global vs. in-catalogue species clusters, shared/unique species and Jaccard; core/prevalent/out-of-reference genes for supplied gene clusters; functional carriage rate and optional Fisher/BH | Does not automatically perform ANI or gene-sequence clustering; does not infer sampling independence; does not equate catalogue frequency to ecological abundance |
| `tv.io` | Official metadata, single-MAG FASTA/gzip, streaming tar, MD5, and SHA256; contigs scoped per MAG; save/reload catalogue | This real case did not download MAG archives; MD5 verification ran only on small archives in tests |
| `tv.metadata` | Explicit ID alignment, unit validation, preservation of missing values, preservation of cross-catalogue conflicts | Does not automatically impute or curate temperature, salinity, pH, pressure, or BioSample independence |
| `tv.function` | Preserves `tv.enzyme` API; adds native eggNOG gene/KO/module/pathway/EC/CAZy/COG evidence; sparse many-to-many MAG/gene-to-function weighted projection | KO labels do not equal module completeness; weighted MAG TPM does not automatically become gene TPM; no new full KEGG reconstruction engine |
| `tv.taxon` | Compatible with existing `tv.taxonomy`; fixes semantics where MetaPhlAn/SGBs were misclassified as strain | No new classification algorithm; numerical validation across reference catalogues still open |
| `tv.mag` | Reuses existing quality, taxonomy, and coverage tool interfaces; main workflow unchanged in this stage | Still requires a complete real reference workflow on fixed data and reference versions |
| `tv.arg` | Reuses existing readers, adapters, and harmonization | Did not complete a unified ARO/drug-class/mechanism evidence schema or real ARG accuracy experiments |
| `tv.cazyme` | Separates family/subfamily/domain/method in dbCAN overview, plus native CGC and substrate tables; fixes domain coordinates leaking into family IDs and duplicate class-level counting for the same gene | Explicitly supports legacy layout only and cannot claim all dbCAN versions; does not demonstrate substrate-utilization activity or a real MAG–CGC–substrate case |
| `tv.mge` | Reuses geNomad/PlasmidFinder; native IntegronFinder tables; standard interval exchange tables for IS/ICE/transposon; gene–element interval colocalization on the same MAG/contig | Standard table is not an IS/ICE/transposon predictor; adds no automatic execution of those tools; colocalization does not equal transfer events or Hi-C host linkage |
| `tv.vf` | Dedicated task entry reusing the VFDB reader | No new VF caller; still lacks complete gene/MAG-level normalization and real validation |
| `tv.bgc` | antiSMASH `records[].areas` and GECCO `clusters.tsv`, allowing multiple product labels per region | Added readers only; no full BGC execution workflow added or benchmarked; does not represent actual compound expression |
| `tv.defense` | DefenseFinder systems and PADLOC gene/system CSV; separate counting of systems and constituent genes | Still lacks real execution, cross-tool agreement, and ground-truth validation across tools/model versions |
| `tv.integrate` | Preserves full parent-event history and deep-copies on merge; save/reload checks | Not a full provenance DAG, automatic replay, or automatic tracking of external manual edits |

`tv.keystone`, standalone `tv.gene_catalogue` workflows, `tv.ai_dataset`, full
virome, strain/pangenome, long-read/hybrid, Hi-C, eukaryotic MAGs, and
multi-omics extensions were not implemented in this stage. Accepting a
gene-cluster membership table in catalogue objects does not constitute a
standalone sequence-level gene-catalogue construction system.

## Inputs, outputs, and external tools

| Input | Output | Responsibilities of tools and data |
| --- | --- | --- |
| GCMeta `*_all_MAGs.metainfo.txt`, optional FASTA/archives, and MD5 | `Catalogue`; MAGs, memberships, contigs, raw metadata, conflict records, completeness status, and provenance | GCMeta provides the assets; ThetaVerse validates, organizes, and composes them; relies on no undocumented APIs or web scraping |
| antiSMASH JSON / GECCO clusters TSV | BGC region-level evidence | Tools perform prediction; ThetaVerse preserves coordinates, products, probabilities, and counted entities |
| DefenseFinder systems TSV / PADLOC CSV | Defense-system evidence retaining constituent genes | Tools/models perform detection; ThetaVerse avoids double-counting multiple genes as multiple systems |
| dbCAN overview / CGC / substrate | Gene–family, gene–CGC, and substrate-prediction relations | Method disagreements are preserved; votes across predictors are not treated as abundance |
| Native eggNOG annotations + explicit gene→MAG | Standardized evidence with provenance and native columns | Does not guess MAG identity from gene ID strings |
| observation × MAG/gene abundance + many-to-many function weights | observation × function, preserving sparse storage and declared units | Implements composable matrix projection; measurement units depend on study design |
| Complete annotation coverage declaration + evidence | genome × feature carriage rate / entity count and comparison tables | Complete negatives (zero hits) are separated from unmeasured; positive evidence alone does not prove complete coverage |

## Real five-extreme-biome catalogue case

Inputs come from the five all-MAG metadata files on the
[GCMeta official download page](https://gcmeta.wdcm.org/download) for Acid,
Cold, Hot, Pressure, and Saline-alkaline Habitats, totaling 46,228 catalogue
membership records. Deduplicating by MAG ID yields **40,487 distinct MAGs**,
with 4,853 MAGs appearing in multiple catalogues. Catalogues therefore cannot be
treated directly as non-overlapping independent sample groups.

Metadata files and MAG archive MD5 sidecars are provided separately on the
download page. This stage saved the five metadata files and five sidecars and
computed source SHA256 digests; the archives themselves were not downloaded, so
`sequence_archives_verified=false`. The presence of sidecars does not mean the
actual MAG files passed MD5 verification. Because no explicit release tag was
provided in the files, release remains `unknown` rather than inferring a full
database version from the `OTUv1.0` string.

| Catalogue | MAG memberships | Local species clusters | Paper Fig. 4A | Excluded memberships (global cluster conflict) | Global species clusters after exclusion |
| --- | ---: | ---: | ---: | ---: | ---: |
| Acid Habitat | 8,428 | 2,680 | 2,680 | 5 | 2,673 |
| Cold Habitat | 12,169 | 4,375 | 4,375 | 46 | 4,369 |
| Hot Habitat | 7,716 | 4,003 | 4,003 | 8 | 3,996 |
| Pressure Habitat | 9,870 | 5,342 | 5,342 | 40 | 5,333 |
| Saline-alkaline Habitat | 8,045 | 3,487 | 3,487 | 14 | 3,484 |

The five **in-catalogue** species cluster counts match
[gcMeta paper Figure 4A](https://doi.org/10.1093/nar/gkaf1115). This validates
field interpretation and catalogue counts for the specified download snapshot,
not full reproduction of functional analyses.

### Conflicts exposed by real inputs

Fifty-four MAGs have conflicting `Total_OTU_id` and GTDB taxonomy across
catalogue exports, and nine of those also disagree on `Total_OTU_status`. For
example, `GCMeta_00780069`:

| Field | Acid export | Cold export |
| --- | --- | --- |
| `Total_OTU_id` | `gcMeta_totalOTUv1.0_071007` | `gcMeta_totalOTUv1.0_071001` |
| `Total_OTU_status` | representative | member |
| GTDB order | `o__CF-121` | unclassified `o__` |

These discrepancies show that the current download snapshots cannot be treated
directly as a single globally consistent annotation table. This stage does not
judge which catalogue's annotation is more accurate: all raw rows and conflicts
are preserved, disputed shared fields are recorded as missing, and comparisons
explicitly use `missing="exclude"`. Exclusions across the five groups sum to
113 membership rows, corresponding to 54 distinct MAGs. All global species
comparisons across the five biomes are scoped to this exclusion policy.

On the consistent subset, the Hot–Pressure global species Jaccard similarity is
0.2100 (1,619 shared, 7,710 union). This is descriptive overlap across
downloaded catalogues only, not evidence of significance, ecological causality,
or algorithmic superiority. Sampling effort, BioSample overlap, and reference
versions across biomes still require control.

### Reproducible outputs

`examples/gcmeta_extremes.py` generates the following from offline files:

- `catalogue_summary.tsv`, `global_species_presence.tsv`,
  `pairwise_species_overlap.tsv`;
- `genomes.tsv`, `metadata_records.tsv`, `metadata_conflicts.tsv`;
- `annotation_status.tsv`, `catalogue.tvmtdata`, `analysis_scope.json`.

After saving, the project is reloaded and checked to confirm the MAG ID set is
unchanged. Because the metadata-only case has no imported functional layers,
`annotation_status.tsv` contains only its header, and `analysis_scope.json`
explicitly marks all target functional layers as `not_imported` rather than
zero-filling missing functions.

## Software verification vs. biological validation

New tests cover global/local IDs, catalogue overlap and conflicts, coverage
denominators, complete negatives, entity deduplication, Fisher independence /
overlapping-unit restrictions, MD5 compressed bytes, safe streaming archives,
environmental units, native formats, coordinate scoping, hand-verifiable
many-to-many projection, dense/sparse consistency, and parent-provenance
preservation.

eggNOG-mapper, GECCO, and DefenseFinder use small native examples from the
authors' repositories with recorded Git blob identities (see
`tests/data/annotations/README.md`). These verify file-format compatibility,
not real execution of those three tools in this stage. New layouts for
antiSMASH, PADLOC, dbCAN, and IntegronFinder are currently verified mainly
against targeted constructed inputs and cannot claim compatibility across all
versions. See the JUnit and validation environment records in the delivery
directory for details.

The final selected regression run was **584 passed, 2 skipped, 1 deselected**,
not a full-repository test result. The deselected test was the pre-existing
`test_artifact_expands_user_home`: it modifies only `HOME`, whereas Windows
`Path.expanduser()` uses `USERPROFILE`, and the same failure had been observed
before development. That unrelated behavior was left untouched. After building
an unreleased pure-Python wheel and installing it in isolation, all **52 tests**
for the new modules passed. Ruff, formatting, and diff whitespace were checked
for the Python changes in this stage. Sphinx was not installed on that machine,
so the full documentation site was not built, and no server working directory
was modified.

## Next experiments and completion criteria

| Priority | Experiment | Completion criteria |
| --- | --- | --- |
| P0 | External reference workflow | Fix real data, read/MAG/gene IDs, tools, and reference versions; run end-to-end; verify intermediate and final tables; record failures, resources, and rerun behavior |
| P0 | Real execution of annotation tools | Run representative BGC/defense/CGC/MGE tools in isolated environments; record executable/model/database versions, stdout/stderr, negative and failure outputs; verify native outputs against standard evidence |
| P0 | Unified semantic audit | Ensure clear schemas, mapping sources, and ambiguity policies for ARG ARO/drug class/mechanism, KO/module/pathway, entity units, and host relations |
| P1 | GCMeta functional case | Select representative MAGs of manageable scale with available sequences; download and verify MD5 checksums; re-annotate under uniform versions; import ARG/MGE/CAZyme/BGC/defense; do not infer function from metadata |
| P1 | Environment and sampling design | Curate real temperature/pH/salinity/pressure values and units; handle correlation by BioSample, source study, and phylogeny; do not feed overlapping catalogues directly into independent Fisher tests |
| P1 | Cross-tool correctness / reusability | Use independent scripts or original tool outputs as references; report alignment success rates, loss/conflict counts, dense/sparse error, save/reload behavior, and behavior under parameter/reference changes |
| P2 | New scientific extensions | Complete real questions and independent validation for ARG–MGE–host or CAZyme–substrate before deciding whether to expand keystone, AI-ready datasets, or other domains |

Any formal capability checklist for iMeta should follow this evidence
stratification: **interface exists, format tested, tool executed, and real case
validated** are distinct states. Current additions must not be written as a
complete replacement for GCMeta.
