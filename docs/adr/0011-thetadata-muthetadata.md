# ADR 0011: `ThetaData` / `MuThetaData` as the AnnData / MuData analog

- Status: accepted
- Date: 2026-08-19

## Context

ADR 0005 introduced `MicroAssay` and `MicroProject`. The split was right
(one table vs many tables plus files) but the names were not a pair:

* two unrelated nouns (Assay vs Project);
* `Project` reads as a workspace or git repo, not a multi-table container;
* nothing in the names rhymes with AnnData / MuData, which is the product
  analogy we actually want (shared object + composable grammar, not a
  distribution).

external reference workflow, upstream reads-to-tables workflows and contig-database platforms already own pipelines and platforms.
ThetaVerse's contract is the object those pipelines can land on. The names
have to say that.

## Decision

Rename the public classes:

| Old | New | Analog | Informal |
| --- | --- | --- | --- |
| `MicroAssay` | `ThetaData` | AnnData | `tdata` |
| `MicroProject` | `MuThetaData` | MuData | `mtdata` |

Do not export the old class names. `from_dict` only accepts
`thetaverse_object` of `ThetaData` / `MuThetaData` (or a missing tag).

Add `MuThetaData.mod` as an alias of `.assays` (MuData-style).

Public verbs and on-disk suffixes follow the same pair: `save_tdata` /
`load_tdata` / `read_mtdata` / `save_mtdata` / `toy_mtdata`,
`add_tdata` / `get_tdata`, and `.tvtdata` / `.tvmtdata`. Keep
`assay_type` and `.assays` — those name the kind of table and the
named collection, not the type pair.

Public docs, examples and the package identity strings
(`__description__`, `__design_principles__`) lead with three rules:

1. **shared-objects** — `ThetaData` / `MuThetaData` are the contract
2. **composable-grammar** — `pp` / `tl` / `pl` on those objects
3. **not-a-distribution** — importable library; bridge out (AnnData, MuData,
   BIOM); do not require joining external artifact / workflow / contig platforms

## Consequences

**Good.** The type pair is greppable and paper-ready ("AnnData / MuData
analogs for metagenomic feature tables"). Extending ThetaVerse means speaking
`ThetaData`, not writing a platform plugin.

**Costs.** A one-time rename across the public API. Repr and
`thetaverse_object` tags say `ThetaData` / `MuThetaData`.

**Rejected.** Using AnnData / MuData as the class names (conflicts with the
bridge and with ADR 0005's DataFrame kernel). `FeatData` / `MuFeatData`
(portable but weaker brand). Renaming `.assays` to `.mod` only (kept both).
