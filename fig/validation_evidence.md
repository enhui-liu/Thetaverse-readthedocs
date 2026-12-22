# Historical ThetaVerse real-tool validation evidence

Historical evidence anchors for ThetaVerse capability claims and the live capability catalog. Every row below is generated
mechanically from `thetaverse.capabilities.capability_matrix()` plus runtime
introspection: the code column is the file that actually defines the row's
primary public API (or its adapter), resolved by importing it — no hand-written
paths. Regenerate with `pixi run python docs/_scripts/build_evidence_ledger.py`.
Catalog drift fails `tests/test_capabilities.py`, which checks the same rows'
APIs, runners and test files exist.

## Audit status on 2026-10-28

The records below are historical reports supplied with this workspace. They
have not been re-executed or independently authenticated in the current
Windows environment. The source logs, referenced production databases and
complete input artifacts are not present here. Numerical values in these
reports must not be presented as measurements from the current audit.

The coverage numerator in record 6 has been corrected arithmetically to
15,000,000 bases for 100,000 reads of 150 bp. This correction does not verify
the reported mapping or CoverM measurements. Current checks and limitations
are documented in [the scientific-validation guide](../docs/usage/scientific-validation.md).

## Real-tool validation records (2026-10-27)

### 1. Deterministic mini-database chain: Kraken 2 → Bracken (7/7 exact)

| Item | Value |
| --- | --- |
| Tools | Kraken 2.17.1 and Bracken 3.1 (real binaries) |
| Adapters driven | `Kraken2Runner.classify` then `BrackenRunner.estimate` |
| Readers exercised | `read_kraken2_report` then `read_bracken` |
| Database | offline self-built mini-DB (256 kb library: 2 species × 2 contigs × 60 kb, each contig prefixed by a 4 kb species-unique barcode; handcrafted minimal NCBI taxonomy with scientific-name entries) |
| Reads | 1,660 × 150 bp: 800 per species with 1% substitution errors + 60 uniform-random noise reads (seeds: setup 20261027, per-species taxid, noise 7) |
| Kraken 2 | 0.08 s; species 1000001 800/800 exact · species 1000002 800/800 exact · unclassified 60/60 · classified 1600/1600 · total 1660/1660 |
| Bracken | `new_est_reads` 800/800 and 800/800 exact at level S (read length 150, threshold 10) |

### 2. Production-database positive control: real E. coli genome

| Item | Value |
| --- | --- |
| Tools | Kraken 2.17.1 + Bracken 3.1 with the 81 GB production Kraken 2 DB at `/media/HD2/database/kraken2_db` (15.0 G minimizers, 50,084 taxonomy nodes) |
| Input | 5,000 × 150 bp reads simulated with 1% substitution errors from the real *E. coli* K-12 MG1655 genome (4,641,652 bp; seed 562) |
| Kraken 2 | 90.9 s @ 16 threads; 5,000/5,000 classified (0 unclassified); species-level direct assignment to *E. coli* (taxid 562): 747 reads (14.9%) — the remainder sit at genus level or on close relatives, the expected LCA conservatism |
| Bracken | 0.51 s; *E. coli* re-estimated to 4,619/5,000 (92.4%), residual ambiguity on its closest relatives (*Shigella flexneri* 141, *E. fergusonii* 29) — biologically the notorious ambiguous sibling taxa |
| Verdict | positive control passes: production DB classifies the real genome as *E. coli*, and the Kraken→Bracken hand-off through ThetaVerse adapters/readers reproduces the textbook LCA-vs-reestimate behavior |

### 3. Correction: the empty root-name was a fixture defect, not a Kraken 2.17 behaviour

An earlier revision of this ledger attributed an empty name on the Kraken report's
root row to Kraken 2.17.1. Deeper investigation traced it to the handcrafted
taxonomy using the `synonym` name class for taxid 1; kraken2 emits the
`scientific name` entry only, so a well-formed taxonomy prints `root`. The
reader's defensive `taxid:<id>` fallback for empty names remains (a malformed
taxonomy can still produce one) and is regression-tested.

Kaiju and mOTUs adapters remain contract-tested (argv pinned in
`tests/test_external_kraken.py`); their output readers are tested byte-for-byte
against the documented output layouts (`tests/test_io_kraken2.py`,
`tests/test_io_motus.py`).

### 4. Batch fan-out: multi-sample Kraken 2 → Bracken (2026-10-28)

| Item | Value |
| --- | --- |
| Feature | `workflows.build_kraken_taxonomy_samples`, per-sample classify→estimate chains, run with `max_workers=3` |
| Samples | 3 synthetic mixtures over the mini-DB (s1: 600/200, s2: 100/700, s3: 400/400 reads; seeds 11/22/33) |
| Result | 6 commands verified; `read_bracken(output_dir)` matrix is **exactly equal** to the per-file reads concatenated, and every cell equals its construction truth |

### 5. Additional real-tool chains (2026-10-28)

| Row | Tool / version | Input | Result |
| --- | --- | --- | --- |
| MAG dereplication and relatedness | skani 0.2.1 via `SkaniRunner.dist`, read with `mag.read_ani_table` | real *E. coli* K-12 MG1655 vs a seeded 1.00%-substituted copy (46,416 sites, seed 99) | self-ANI 100.00; mutated ANI 99.13, inside the predicted [98.5, 99.5] window |
| MAG classification | GTDB-Tk (r207-matched env, 534 s) via `GtdbtkRunner.classify`, read with `taxonomy.read_gtdbtk` | real *E. coli* K-12 MG1655 genome | full lineage `d__Bacteria;…;g__Escherichia;s__Escherichia coli`; reader returns the bins×phyla table with Proteobacteria |
| CAZymes | dbCAN 2.x (diamond vs CAZy.dmnd, 22.9 s) via `DbcanRunner.annotate`, read with `enzyme.read_dbcan` | real *E. coli* K-12 MG1655 proteome | 190 genes → 86 CAZy families, 204 gene-family assignments; top families GT2 (24), GT4 (13), GH1 (11), GH23 (10), CBM50 (8) — the expected enterobacterial profile |

Lessons recorded from these runs: GTDB-Tk **2.4.0 is incompatible with the r207
database** (class-level split trees unresolved: `reference tree None`); the
r207-matched environment works, and its 2.1-era CLI rejects the newer
`--skip_ani_screen` flag — pass `skip_ani_screen=False` there. The dbCAN 2.x
run wrote only `overview.txt`, which `read_dbcan` did not previously accept;
overview support (per-gene verdicts, `+`-joined families, multi-tool union
counted once per gene) was added and is regression-tested with rows taken
from the real output.

The production-database positive control of record 2 is pinned as an opt-in
test (`pytest -m external_production`, requires `RUN_KRAKEN2_PRODUCTION=1`
and `KRAKEN2_PRODUCTION_DB`); it passed in 109.7 s on this host. CheckM v1
with the 2015-01-16 database remains an unattempted candidate (audit only).

### 6. Second real-tool sweep: mapping, MAG QC, dereplication, phylogeny,
### interop and gene calling (2026-10-28)

| Row | Tool / path | Input | Expected | Measured |
| --- | --- | --- | --- | --- |
| Read mapping (recipe) | bowtie2+samtools via `read_mapping` recipe (4 steps) | 100,000 × 150 bp reads constructed from the real E. coli genome (1% errors, seed 777) | ≥ 95% mapped (construct fact) | **100.00%**; second run fully skipped (resume) |
| Mapping + abundance | CoverM 0.7.0 via `CovermRunner` → `mag.read_coverm` | the same BAM | mean depth = 15,000,000 / 4,641,652 = 3.2316×; breadth ≈ Lander-Waterman 1−e^−d = 0.9605 | mean **3.2316×** (4-decimal match); breadth **0.9591** (−0.0014) |
| MAG dereplication | dRep via `DrepRunner` | real genome + 1.00%-mutated twin (99.13% ANI) | > 95% ANI threshold → exactly 1 genome retained | **1 genome** retained (500 s) |
| MAG chimerism | GUNC 1.1.1 via `GuncRunner` | real E. coli genome | real isolate passes | pass.GUNC **True**, CSS **0.0**, contamination portion **0.0** (528 s) |
| Phylogenetics | IQ-TREE 2.2.2.9 via `IqtreeRunner` → `phylogeny.load_tree` | 4-taxon 20 kb alignment built from the real genome at 0/0.5/1/3% divergence (seed 42) | branch lengths monotone in divergence; ref branch ≈ 0 | 0.00358 < 0.00779 < 0.02344; ref 2.5e-6; tree parses with 4 taxa |
| Gene prediction | prodigal via `ProdigalRunner` | real E. coli K-12 MG1655 | ~4.3k CDS for this genome (context) | **4319** CDS, GFF = FAA exact |
| Input interoperability | real QZA writer version 2024.10.1 writes `FeatureTable[Frequency]` → `io.read_qza` | 2×3 integer table | exact round-trip | all 6 cells **exact** |

Defect fixed from this sweep: `CovermRunner` passed `--reference` together with
`--bam-files`, which real CoverM rejects — the bam path now omits the FASTA
(contract test updated to the verified CLI; FASTA-only behaviour unchanged).
Audit skips recorded with evidence: prokka (env missing Perl XML::Simple),
CheckM v1 (base install exits 0 printing usage), QUAST (absent), CheckM2
(no real database on host), gtdb_2 (non-standard directory layout). GUNC
quirks: needs its output directory pre-created and, in this build, accepts
single files but reports directories as 'not found'; diamond 2.0.11 < 2.1.24
requires the documented version-check bypass (recorded in run env).

### 7. Kernel performance baseline (2026-10-28)

Cython `_accel` kernels vs their pure-Python twins, seeded data (seed 2026),
median of 5 repeats, numerical-agreement gate (atol 1e-9) enforced before
timing. Row-wise kernels (shannon, CLR): **1.3-2.4x** across 200x500 to
4000x5000. Pairwise Bray-Curtis: **3.9-4.5x** across 100x500 to 400x2000.
These are kernel-level measurements on one host, not whole-pipeline claims;
paths without a kernel remain at Python speed.

## Row-by-row anchors

| Category | Capability | Defining code | Primary API | Regression tests |
| --- | --- | --- | --- | --- |
| Data acquisition & preprocessing | SRA retrieval | `src/thetaverse/workflows/_recipes.py` | `workflows.build_workflow` | `tests/test_external_sra.py` |
| Data acquisition & preprocessing | Read QC & trimming | `src/thetaverse/external/_preprocess.py` | `external.FastpRunner` | `tests/test_external_fastp.py`, `tests/test_external.py`, `tests/test_reads_study.py` |
| Data acquisition & preprocessing | Host read removal | `src/thetaverse/workflows/_reads_study.py` | `workflows.build_reads_study` | `tests/test_host_removal.py`, `tests/test_external.py`, `tests/test_reads_study.py` |
| Data acquisition & preprocessing | Input interoperability | `src/thetaverse/io/_qza.py` | `io.read_qza` | `tests/test_io_qza.py`, `tests/test_compositional_biom_mtdata.py`, `tests/test_io_anndata.py` |
| Taxonomic profiling | Read-based classification | `src/thetaverse/workflows/_reads_study.py` | `workflows.build_reads_study` | `tests/test_external.py`, `tests/test_io_profiling.py`, `tests/test_io_kraken2.py` |
| Taxonomic profiling | MAG classification | `src/thetaverse/taxonomy/_gtdbtk.py` | `taxonomy.read_gtdbtk` | `tests/test_external_gtdbtk.py` |
| Taxonomic profiling | Database fetch and build | `src/thetaverse/external/_download.py` | `external.fetch_reference` | `tests/test_workflow_engine.py`, `tests/test_external.py` |
| Taxonomic profiling | Feature table operations | `src/thetaverse/core/_bridge.py` | `pp.filter_features` | `tests/test_integrate_aggregate.py`, `tests/test_integrate.py` |
| Assembly and MAGs | Genome assembly | `src/thetaverse/workflows/_reads_study.py` | `workflows.build_reads_study` | `tests/test_external_assembly_outputs.py`, `tests/test_reads_study.py` |
| Assembly and MAGs | Read mapping and abundance | `src/thetaverse/mag/_profiling.py` | `mag.read_coverm` | `tests/test_external_coverm.py`, `tests/test_external_expression.py` |
| Assembly and MAGs | Contig binning | `src/thetaverse/mag/_fasta_bins.py` | `mag.read_fasta_bins` | `tests/test_external_assembly_outputs.py`, `tests/test_mag_fasta_bins.py` |
| Assembly and MAGs | Assembly and MAG QC | `src/thetaverse/mag/_mags.py` | `mag.read_mag_quality` | `tests/test_external_mag_quality.py`, `tests/test_external_busco.py` |
| Assembly and MAGs | MAG chimerism and filtering | `src/thetaverse/mag/_mag.py` | `mag.filter_mags_by_quality` | `tests/test_external_gunc.py`, `tests/test_mag_quality.py` |
| Assembly and MAGs | MAG dereplication and relatedness | `src/thetaverse/mag/_mags.py` | `mag.read_ani_table` | `tests/test_external_drep.py`, `tests/test_external_skani.py`, `tests/test_pyeco.py` |
| Functional annotation | Read functional profiling | `src/thetaverse/enzyme/_humann.py` | `enzyme.read_humann` | `tests/test_external_humann.py` |
| Functional annotation | Gene and contig annotation | `src/thetaverse/enzyme/_emapper.py` | `enzyme.read_emapper` | `tests/test_external_annotators.py`, `tests/test_workflow_engine.py` |
| Functional annotation | KEGG KO profiling | `src/thetaverse/enzyme/_kofamscan.py` | `enzyme.read_kofamscan` | `tests/test_external_annotators.py`, `tests/test_io_mag_contracts.py` |
| Functional annotation | CAZymes | `src/thetaverse/enzyme/_dbcan.py` | `enzyme.read_dbcan` | `tests/test_external_annotators.py`, `tests/test_io_dbcan.py` |
| Functional annotation | Virulence factor annotation | `src/thetaverse/arg/_vfdb.py` | `arg.read_vfdb` | `tests/test_io_vfdb.py`, `tests/test_external.py` |
| Functional annotation | Gene prediction and profile annotation | `src/thetaverse/mag/_bakta.py` | `mag.read_bakta` | `tests/test_external_assembly.py`, `tests/test_pyeco.py` |
| Differential and statistics | Differential abundance | `src/thetaverse/core/_bridge.py` | `differential.differential_abundance` | `tests/test_differential.py` |
| Differential and statistics | Group association tests | `src/thetaverse/core/_bridge.py` | `diversity.permanova` | `tests/test_diversity_beta_group.py`, `tests/test_integrate_cross.py` |
| Differential and statistics | Longitudinal modelling | `src/thetaverse/core/_bridge.py` | `longitudinal.linear_mixed_effects` | `tests/test_longitudinal.py` |
| Differential and statistics | ML biomarkers | `src/thetaverse/core/_bridge.py` | `ml.classify` | `tests/test_ml.py` |
| Viromics AMR and strains | Virus identification | `src/thetaverse/plasmid/_genomad.py` | `plasmid.read_genomad` | `tests/test_io_profiling.py`, `tests/test_external_annotators.py` |
| Viromics AMR and strains | Plasmid detection | `src/thetaverse/plasmid/_plasmidfinder.py` | `plasmid.read_plasmidfinder` | `tests/test_io_plasmidfinder.py`, `tests/test_external.py` |
| Viromics AMR and strains | AMR genes | `src/thetaverse/arg/_argtools.py` | `arg.read_arg_reports` | `tests/test_io_argtools.py`, `tests/test_external_annotators.py` |
| Viromics AMR and strains | Strain-level analysis | `src/thetaverse/strain/_strain_io.py` | `strain.read_instrain` | `tests/test_strain.py`, `tests/test_external.py` |
| Downstream and visualization | Diversity profiling | `src/thetaverse/core/_bridge.py` | `diversity.core_metrics` | `tests/test_diversity.py` |
| Downstream and visualization | Ordination | `src/thetaverse/core/_bridge.py` | `ordination.pcoa` | `tests/test_ordination.py` |
| Downstream and visualization | Phylogenetics | `src/thetaverse/core/_bridge.py` | `phylogeny.unifrac` | `tests/test_external_expression.py`, `tests/test_phylogeny.py` |
| Downstream and visualization | Co-occurrence networks | `src/thetaverse/core/_bridge.py` | `network.cooccurrence_network_tdata` | `tests/test_network.py` |
| Downstream and visualization | Multi-cohort integration | `src/thetaverse/integrate/_integrate.py` | `integrate.merge_tdata` | `tests/test_integrate.py`, `tests/test_ml.py` |
| Downstream and visualization | Visualization | `src/thetaverse/pl/_spec.py` | `pl.PlotSpec` | `tests/test_plotting.py`, `tests/test_plotting.py` |
| Infrastructure | Data container | `src/thetaverse/core/thetadata.py` | `data.ThetaData` | `tests/test_core_thetadata.py`, `tests/test_io_anndata.py` |
| Infrastructure | Parallelism and resume | `src/thetaverse/workflows/_engine.py` | `workflows.Workflow` | `tests/test_workflow_engine.py`, `tests/test_external.py`, `tests/test_reads_study.py` |
| Infrastructure | Provenance | `src/thetaverse/core/provenance.py` | `core.ProvenanceRecord` | `tests/test_core_thetadata.py`, `tests/test_external.py` |
| Infrastructure | Deployment | `src/thetaverse/workflows/_recipes.py` | `workflows.build_workflow` | `tests/test_workflow_engine.py`, `tests/test_docs.py` |
| Infrastructure | Acceleration | `src/thetaverse/core/config.py` | `core.Settings` | `tests/test_accel.py`, `tests/test_gpu.py` |
| Agent readiness | Agent interface | `src/thetaverse/capabilities/__init__.py` | `capabilities.agent_catalog` | `tests/test_capabilities.py` |
