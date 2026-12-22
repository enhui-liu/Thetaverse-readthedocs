# 0163 — Subtraction: a pure analysis library

Date: 2026-09-15
Status: Accepted
Supersedes (in part): 0013, 0014, 0015, 0016, 0017, 0018, 0019, 0020, 0021, 0022, 0024, 0025, 0040, 0046, 0049, 0093, 0095, 0096, 0097, 0101, 0103, 0104–0108, 0134, 0135, 0136, 0137

## Context

ThetaVerse had accumulated three coexisting products in one distribution:

1. the analysis library — `ThetaData` / `MuThetaData` plus `pp` / `tl` / `pl`;
2. a platform-engineering layer — a typed action registry, a DAG pipeline
   engine with trusted JSON plans and caching, plugin conformance manifests,
   scheduled deprecation audits, artifact type/view registries, a rendered
   gallery, and an Ed25519-signed plugin catalogue with an append-only
   transparency log;
3. a release-evidence layer — fixed-cohort biological benchmarks and
   independent numerical validation gates.

The platform layer alone was ≈17 000 lines of source backed by ≈9 300 lines of
tests, 25 documentation pages and 12 CLI subcommands. The CLI as a whole
exposed 24 subcommands. The scope obscured the product: the project's goal is
to be the analysis repository for the metagenomics ecosystem — the notebook
after the tables exist — not a plugin marketplace or a deployment platform.
The intended shape is a flat function API, results written to conventional
object slots, no CLI, no plugin/governance machinery, and experimental or
external features split into a separate distribution when needed.

## Decision

Remove the platform and evidence layers and the CLI entirely. ThetaVerse
becomes a pure Python analysis library.

Deleted from `src/thetaverse/`: `actions.py`, `pipeline.py`, `catalogue.py`,
`transparency.py`, `conformance.py`, `compatibility.py`, `artifacts.py`,
`semantics.py`, `result_types.py`, `scaffold.py`, `gallery.py`,
`validation.py`, `benchmarks.py`, `core/plugins.py` (trimmed to reader/runner
entry-point discovery), the `cli/` and `report/` packages, `__main__.py`,
the classifier serving/registry modules, `_data/` benchmark manifests and the
`scaffold` templates. The `[project.scripts]` entry point is removed; there is
no `thetaverse` command. The `catalogue` extra is removed.

Kept, because they are analysis functionality:

- the whole `io` / `pp` / `tl` / `pl` / `workflows` / `external` core,
  including the external artifact framework artifact readers (which now carry their own
  semantic-type → kind table), `PlotSpec` and the Plotly backend;
- `Artifact` as part of the `MuThetaData` data model, with content-integrity
  hashing inlined into `core/muthetadata.py`;
- analysis-grade ML — `classify`, cross-cohort/nested validation,
  `predefined_split_classify`, `prospective_cohort_classify`,
  `fit/predict_classifier`, permutation importance — while dropping the
  deployment machinery (calibration/prior-shift/drift creators, the local
  serving boundary). `predict_classifier` keeps replay validation for
  legacy artifacts that already carry such policies.

## Consequences

- **Gained.** ≈24 000 source lines and ≈14 000 test lines removed; one
  product with one contract: load tables, analyse, plot. The reference
  architecture is now flat and library-first, which is what new users and
  contributors already expect.
- **Cost.** Existing users of `thetaverse <subcommand>` commands, of the
  action/pipeline APIs, of the signed-catalogue governance or of the shipped
  benchmark gates must stay on an earlier release or reproduce those
  workflows themselves. The `report` HTML export and the `thetaverse db`
  helper are gone; persistence is `save_tdata` / `save_mtdata` and database
  resolution is `thetaverse.core.config.resolve_database`.
- **Deliberately left undone.** Ripping the optional policy-replay code out of
  `predict_classifier` (harmless for artifacts without policies, and surgery
  there risks silent prediction changes); consolidating the 23 `pl` submodules
  (a follow-up); any replacement for release-evidence gates — cohort-scale
  validation now belongs to the caller or a separate future package.
