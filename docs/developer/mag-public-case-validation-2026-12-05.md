# Public genome annotation case validation

Date 2026-12-05. This record describes the archived public genome annotation case
already in the repository. It is not a P1a real-tool pilot. The archive does not
provide enough evidence to model a validated MAG.

## Case identity

- Assembly `GCA_016722045.1`
- Organism *Candidatus Opimibacter skivensis*
- BioSample `SAMN16426457`
- BioProject `PRJNA629478`
- Study DOI `10.1038/s41467-021-22203-2`

The case is a column projection of a historical ThetaVerse annotation run. The
native genome, GFF, proteins, domain hits and database are not present in the
repository, so their recorded hashes cannot be re-verified locally.

## Bundled projection assets

| File | SHA256 |
| --- | --- |
| `contigs.tsv` | `df21d08d62234f0e5426446dbdd2311b1c383e346387e58807b891aec81dd0fb` |
| `annotated_loci.tsv` | `34bd158d0eac10bb0da599b1825b7689f2a1d93ea44932f37e1c346ef0fe5e0d` |
| `domain_hits.tsv` | `2a952ededd6fadb8b4b37edfe2e940264f1cc6dec9406c9be31f54a156707afc` |

The local projection contains 35 contigs, 140 CAZyme-associated gene loci and 458
passing domain hits. The source record lists Prodigal 2.6.3, HMMER 3.4 Aug 2023
and dbCAN `db_v5-2_9-13-2025`, together with historical native-file hashes and
parameters. The recorded total of 4856 genes is not locally verified because the
native GFF and protein files are absent.

## What the notebook verifies

`docs/tutorials/mag/05-public-mag-case.ipynb` checks

- local projection checksums separately from recorded-only native hashes;
- gene–contig–archived-assembly–function relation construction;
- archived hit identifiers, including multiple hits per gene-family pair;
- explicit Assembly `contains` Contig relations without creating a MAG entity or
  a `binned_into` relation;
- self-contained bundle export and reload;
- provenance topology and artifact integrity round-trip, with machine-local
  graph paths reduced to basenames in the portable bundle.

The notebook does not construct a Sample or MAG entity. It constructs one
Assembly with `strategy="archived"`, `membership_scope="whole_assembly_projection"`
and `bin_status="not_assessed"`. Whole-assembly scope is represented by the
Assembly itself, not by an inferred binning edge.

The run manifest separates `local_projection_counts` from
`recorded_archived_counts`. The latter remains `recorded_only`.

This is evidence for reader, relation and provenance behavior on an archived
public annotation projection.

## What it does not verify

- assembly, binning or read mapping;
- sample-level abundance;
- direct CLI versus wrapper fidelity;
- dbCAN database identity or annotation accuracy;
- enzyme activity;
- biological host or environmental effect.

Public accessibility is not a data license. The repository record does not
currently include an explicit data license, so redistribution of native or
projected data requires a separate terms check. The current work tree must not be
treated as publicly redistributable until that check is complete.

## Evidence status

The case remains an archived annotation software contract. It does not close E4,
E5, E9 or any biological validation claim. The real-data runbook links this case
as a separate evidence state so it is not confused with the synthetic tutorial or
the planned paired-read workflow.
