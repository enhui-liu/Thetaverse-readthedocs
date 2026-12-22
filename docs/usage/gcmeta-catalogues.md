# Genome catalogues and GCMeta

ThetaVerse connects downloaded genome resources to composable analyses. It does
not maintain GCMeta's global database, curate all environmental metadata, supply
its online search service, or cover every metagenomic method.

## Current implementation and evidence

| Component | Implemented scope | Validation boundary |
| --- | --- | --- |
| GCMeta input | Official metadata headers; optional FASTA/gzip/tar; explicit MD5 verification | Offline files; no undocumented API or scraper |
| Catalogue | Unique genomes, multiple catalogue memberships, local/global clusters, explicit annotation coverage | Genomes are not automatically independent biological samples |
| Cross-biome comparison | Shared/unique global species clusters, pairwise Jaccard | Observed cluster content, not community abundance or de novo ANI clustering |
| Gene content | Supplied gene-cluster memberships, core/prevalent genes, explicit reference novelty | No automatic sequence clustering; incomplete annotation is excluded |
| Functional comparison | Genomic carrier prevalence, optional Fisher/BH, taxonomy-linked distribution | Independent units must be justified; shared units cannot enter an unpaired Fisher test |
| BGC | antiSMASH results `records[].areas` and GECCO `clusters.tsv` | Native-layout reading; not proof that all versions or biological predictions are validated |
| Defense | DefenseFinder system tables and PADLOC gene/system CSV | Systems and component genes remain separate counting units |
| CAZyme | Legacy dbCAN overview evidence, CGC relations, substrate predictions | Family/subfamily/domain and separate prediction methods retained |
| MGE | Plasmid/geNomad readers, IntegronFinder element rows, canonical IS/ICE/transposon intervals | No native IS/ICE/transposon predictor or complete virome is implied |
| VF | Dedicated namespace reusing VFDB readers | Detection is not an experimentally verified virulence phenotype |

Aliases `tv.taxon` and `tv.function` retain the established `tv.taxonomy` and
`tv.enzyme` APIs. Existing imports remain supported. `tv.cazyme` is the focused
home for CAZyme evidence and CGC/substrate data.

## Official downloads and identifiers

Use the [official GCMeta download page](https://gcmeta.wdcm.org/download).
Its [Guidebook, page 27](https://gcmeta.wdcm.org/data/gcMetaGuidebook.pdf)
documents metadata and MD5 sidecars. GCMeta assets are separate downloads:
the package does not automatically fetch a multi-GB genome archive.

The documented normalization includes:

| Official column | Canonical field | Meaning |
| --- | --- | --- |
| MAG | genome_id | Genome identity |
| Catalogue_name | catalogue_name | Membership, not an independent sample |
| Catalogue_group | catalogue_group | Broader source category |
| Catalogue_OTU_id | catalogue_species_cluster | Cluster local to one catalogue |
| Total_OTU_id | global_species_cluster | Cluster shared across catalogues |
| Biosample | biosample | Source attribution; the field can contain several IDs |
| GTDB_taxonomy | gtdb_taxonomy | Supplied taxonomy, not recomputed classification |

Never compare equal local OTU labels across catalogues as if they were global
species. Keep source versions and checksums when combining snapshots. Unknown
release values are left unknown. No temperature, pH or salinity is inferred from
a category such as "Cold Habitat".

```python
import hashlib
from pathlib import Path

import pandas as pd
import thetaverse as tv
from thetaverse.core.exceptions import ValidationError

# Fixtures that ship with the repository, located from this page.
ROOT = next(
    folder
    for folder in (Path.cwd(), *Path.cwd().parents)
    if (folder / "docs" / "tutorials" / "data" / "counts.tsv").is_file()
)
DATA = ROOT / "docs" / "tutorials" / "data"
PROFILES = ROOT / "tutorials" / "data" / "metagenome-workflows"
NATIVE = ROOT / "tests" / "data" / "annotations"

# A small table with the official column names stands in for a downloaded
# metadata file. A real export is passed the same way, as a path or a frame.
metadata = pd.DataFrame(
    {
        "MAG": ["g1", "g2", "g3", "g4"],
        "Catalogue_group": ["Extreme Environments"] * 4,
        "Catalogue_name": ["cold", "cold", "hot", "hot"],
        "Catalogue_OTU_id": ["local1", "local2", "local1", "local2"],
        "Total_OTU_id": ["S1", "S2", "S2", "S3"],
        "GTDB_taxonomy": [
            "d__Bacteria;g__A;s__a",
            "d__Bacteria;g__B;s__b",
            "d__Bacteria;g__B;s__b",
            "d__Archaea;g__C;s__c",
        ],
        "Completeness": ["95", "91", "85", "80"],
        "Contamination": ["0", "1", "2", "3"],
    }
)
resource_release = "example-release"  # recorded as given, unknown otherwise
catalogue = tv.io.read_gcmeta_catalogue(metadata, release=resource_release)
print(len(catalogue.genomes), "genomes,", len(catalogue.memberships), "memberships")
comparison = tv.catalogue.compare_biomes(catalogue)
print("shared:", comparison.shared, "unique:", dict(comparison.unique))
comparison.summary
```

```python
comparison.pairwise
```

Individual FASTA files are mapped explicitly to genome IDs. Archive basenames
must match the exported MAG IDs, or use an explicit `archive_genomes` mapping.
Tar contents are streamed and never extracted. Contig IDs are scoped by genome.
Two small FASTA files and an MD5 manifest stand in for the published assets;
archives are passed the same way through `archives=`.

```python
work = Path("catalogue-inputs")
work.mkdir(exist_ok=True)
for genome in ("g1", "g2"):
    (work / f"{genome}.fna").write_text(
        f">{genome}_ctg_1\n{'ACGT' * 40}\n", encoding="utf-8"
    )
(work / "md5.txt").write_text(
    "".join(
        f"{hashlib.md5((work / f'{genome}.fna').read_bytes()).hexdigest()}  {genome}.fna\n"
        for genome in ("g1", "g2")
    ),
    encoding="utf-8",
)

catalogue = tv.catalogue.from_gcmeta(
    metadata,
    fasta={"g1": work / "g1.fna", "g2": work / "g2.fna"},
    md5=work / "md5.txt",
    require_checksums=True,
    release=resource_release,
)
print(catalogue.contigs)
```

MD5 refers to the downloaded compressed bytes. A checksum for an archive does
not verify a separate metadata file. Without the archive, a supplied archive
sidecar is only recorded; `require_checksums=True` refuses to claim verification.
Metadata and manifests also receive SHA256 content fingerprints. These are
integrity evidence, not independent authentication of the resource.

### Conflicting catalogue snapshots

The same MAG can have different global cluster or GTDB assignments in two
official catalogue exports. The default import rejects inconsistent shared
attributes. With `conflicts="preserve"`, all original rows remain in
`metadata_records` and disagreements are listed in `metadata_conflicts`.
Disputed shared fields are missing in `genomes`; the importer does not select a
preferred catalogue or silently merge incompatible assignments.

`compare_biomes(..., missing="exclude")` explicitly excludes unresolved/missing
global cluster assignments, reports excluded genome counts per group and
records excluded genome IDs in provenance. Its default is to raise. Resolve the
assignments against one consistent release before treating the full comparison
as final. The dated validation is in {doc}`gcmeta-validation`.

## Genome annotation is not sample abundance

Attach evidence using `genome_id`, `entity_id` and `feature_id`. An entity can be
a gene, BGC region, defense system or mobile element. Different tools can provide
several evidence rows for one entity; profiles count a distinct entity/feature
pair once. Preserve tool, database and prediction-method columns.

```python
# Native reports from the repository fixtures are labelled with a catalogue
# genome ID here. A real run passes one genome's own report and lists under
# complete_genomes only the genomes that run assessed.
genome_id = "g1"
assessed = ["g1", "g2", "g3", "g4"]

bgcs = tv.bgc.read_antismash(PROFILES / "antismash.json", genome_id=genome_id)
catalogue.add_annotations("bgc", bgcs, complete_genomes=assessed)

defense = tv.defense.read_defensefinder(NATIVE / "defensefinder.systems.tsv", genome_id=genome_id)
catalogue.add_annotations("defense", defense, complete_genomes=assessed)

evidence = tv.cazyme.read_dbcan_annotations(
    DATA / "mag" / "dbcan" / "MAG01.overview.tsv", genome_id=genome_id
)
catalogue.add_annotations("cazyme", evidence, complete_genomes=assessed)
print(catalogue.annotation_status())
print(catalogue.profile("bgc"))
```

`complete_genomes` is an explicit assertion that the caller's run assessed those
genomes for that layer, including negative results. It cannot be inferred from
the genomes appearing in a hits table. Positive-only evidence is stored as
partial. Unmeasured genomes stay unmeasured and do not become zero vectors.
The caller must retain run-completion, reference and version evidence supporting
the assertion. `catalogue.annotation_status()` reports the coverage.

`catalogue.profile(layer)` includes only complete genomes. Its observations have
`entity_type="MAG"`, with units of distinct annotation entities or presence.
No TPM or sample relative abundance is inferred. `to_mtdata()` persists these
assays together with genome metadata, memberships, evidence, contigs and
measurement coverage. `Catalogue.from_mtdata()` restores the contracts.

The v2 catalogue conversion registers MAG entities, leaves biological
`sample_metadata` empty and excludes MAG assay rows from `project.samples`.
Legacy annotation/project tables remain archival inputs, not automatically
certified locus relations. `project.loss_report` and
`project.uns['catalogue_annotation_import_reports']` describe unresolved
conversion context. dbCAN's native overview table is retained when provided.

Native eggNOG-mapper `*.emapper.annotations` files have a separate reader:

```python
ko = tv.function.read_emapper_annotations(
    NATIVE / "eggnog_native.annotations", layer="ko", genome_id=genome_id,
    database_version="fixture-v1",
)
catalogue.add_annotations("ko", ko, complete_genomes=assessed)
print(ko[["genome_id", "feature_id", "raw_annotation"]])
```

Use `genome_id=` instead of `gene_to_genome=` for a single MAG. Multi-KO calls
remain multiple labels of one gene. Module/pathway assignments are inherited
labels, not reconstructed completeness or activity. `read_emapper_genes()`
retains the native fields; the existing `read_emapper()` summary API is unchanged.

## Gene prevalence and functional comparisons

Provide a common gene clustering or reference assignment across all catalogues:
`genome_id`, `gene_id`, `gene_cluster`. One scoped gene has one assignment in
this version. Species clusters and gene clusters are different entities.

```python
gene_membership = pd.DataFrame(
    {
        "genome_id": ["g1", "g1", "g2", "g3", "g4"],
        "gene_id": ["a", "b", "a", "a", "a"],
        "gene_cluster": ["C1", "C2", "C1", "C1", "C3"],
    }
)
assessed_genomes = ["g1", "g2", "g3"]  # g4 was not assessed for this layer
reference_gene_clusters = ["C1"]
catalogue.add_gene_clusters(gene_membership, complete_genomes=assessed_genomes)
prevalence = tv.catalogue.core_genes(
    catalogue, core_threshold=1.0, prevalent_threshold=0.9,
    reference_clusters=reference_gene_clusters,
)
print(prevalence)
```

Denominators are completely assessed genomes, including assessed negatives.
Without an explicit reference set, novelty is unknown. "Unique to a biome" does
not mean a newly discovered gene, and genomic prevalence is not environmental
prevalence in an unsampled population.

```python
group_a, group_b = "cold", "hot"

# Descriptive by default: p/q remain missing.
comparison = tv.catalogue.functional_enrichment(catalogue, "bgc", group_a, group_b)
print(comparison)

# Only if the experimental design actually supports independent, disjoint units.
# Cluster S2 holds genomes of both catalogues here, so the test is refused.
try:
    tested = tv.catalogue.functional_enrichment(
        catalogue, "bgc", group_a, group_b,
        unit_col="global_species_cluster", test="fisher", independent_units=True,
    )
    print(tested)
except ValidationError as error:
    print(error)
```

The Fisher branch rejects units present in both groups. Choosing genome rows is
not a substitute for accounting for shared BioSamples, subjects, phylogeny or
sampling effort. `taxonomy_function_distribution()` is explicitly descriptive.

## Many-to-many functional projection

`tv.function.project_annotations()` computes observation-by-source abundance
times a source-by-function weight matrix. This supports the MAG-to-function
operation used in external reference workflow. Source IDs, nonnegative weights, duplicate pairs,
unmapped sources and units are checked explicitly. Sparse inputs stay sparse.

```python
# Two samples, two MAGs and a weight per MAG-function pair.
mag_abundance = tv.ThetaData(
    pd.DataFrame([[10.0, 0.0], [0.0, 10.0]], index=["s1", "s2"], columns=["MAG1", "MAG2"])
)
mag_function_weights = pd.DataFrame(
    {
        "source_id": ["MAG1", "MAG1", "MAG2"],
        "feature_id": ["F1", "F2", "F2"],
        "weight": [2.0, 1.0, 3.0],
    }
)
function_table = tv.function.project_annotations(
    mag_abundance, mag_function_weights,
    input_unit="MAG_TPM", output_unit="TPM_weighted_gene_copies",
    allocation="weighted", unmapped="error",
)
print(function_table)
```

The mapping columns default to `source_id`, `feature_id`, `weight`. A source may
map to several functions. Duplicate pairs must be resolved or aggregated by the
caller. `allocation="fractional"` instead normalizes weights per source; only
that policy guarantees per-source weight conservation. A weighted copy profile
is not automatically gene TPM or measured enzymatic activity.

The existing `enzyme.functional_profile` retains its one-category-per-feature
contract. `integrate.merge_tdata` now preserves deep copies of all parent event
histories, with their lengths recorded on the merge event. This is not a promise
of executable DAG replay or detection of unrecorded manual mutations.

## MGE and CGC relations

`mge.link_gene_elements()` requires explicitly common zero-based, half-open
coordinates, plus both genome and contig IDs. It returns overlap fractions and
labels the result `colocalized_interval`. An ARG inside a predicted element is
not, on that evidence alone, a demonstrated transfer event or a Hi-C host link.

DefenseFinder's `sys_beg`/`sys_end` are protein identifiers, not base coordinates.
GECCO, dbCAN CGC and IntegronFinder native coordinates are retained and labelled;
normalize them explicitly before interval joins. dbCAN protein-domain intervals
must never be used as contig base intervals. Substrate predictions from PUL
homology and subfamily voting remain separate evidence, including disagreements.

## Cross-extreme-environment example

`examples/gcmeta_extremes.py` accepts the official all-MAG metadata for Acid,
Cold, Hot, Pressure and Saline-alkaline Habitat. It reports genome counts,
catalogue-local and global species counts, shared/unique global species,
pairwise Jaccard and a persisted catalogue.

Its paper check is limited to catalogue-local species counts in Figure 4A of
[gcMeta 2025](https://doi.org/10.1093/nar/gkaf1115). Global cluster counts can be
lower after cross-catalogue clustering and must not be forced to equal local
counts. The example explicitly records all functional layers as `not_imported`
unless their real evidence is supplied through the APIs. It does not fabricate
ARG/BGC/defense results or claim reproduction of the paper's functional findings.

Run the example with `--metadata` followed by the downloaded metadata paths,
`--output` an empty result directory, and optionally `--md5` archive sidecars.
These sidecars are not marked verified when the sequence archives were not
provided. The example's `analysis_scope.json` records this distinction.

## Deliberately outside this milestone

Global hosting, publication/PIDs, public compute and GCMeta's curated assets are
not implemented by an analysis package. New keystone criteria, AI-ready dataset
builders, complete virome/host prediction, full strain/pangenome analysis,
long-read/hybrid/Hi-C assembly and eukaryotic MAGs need separate requirements and
real validation. Existing specialist interfaces do not establish those complete
workflows. New namespace availability is not evidence of biological superiority.
