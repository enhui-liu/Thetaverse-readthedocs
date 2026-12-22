# ThetaVerse yuan branch handoff note

Updated 2026-12-02. This branch is for internal review, tutorial preparation,
and ongoing development; it is not a public release branch. No tag has been
pushed, no package index published, no website deployed, and no DNS modified.

## What this project is

ThetaVerse is a relation-aware, provenance-preserving metagenomic analysis
framework. Its core contribution is not tool count, but unified objects
representing `Sample`, `MAG`, `Contig`, `GeneLocus`, `TaxonConcept`,
`FunctionConcept`, `ARGLocus`, `MGERegion`, and related entities together with
their relations, evidence, measurement units, database versions, and analytical
provenance.

Primary objects:

- `ThetaData`: sample-by-feature assay table.
- `SparseThetaData`: sparse matrix storage and backed access.
- `MuThetaData`: project-level container holding multiple assays, entities,
  relations, evidence, and provenance.
- ThetaSpec 1.0: frozen semantic contract, with known draft versions migrated
  through registered chains.

## Additions in this round

### Packaging and release engineering

- Fixed the Zarr 2/3 dependency conflict in the `full` extra.
- Added Windows, clean wheel, clean sdist, and outside-source-tree tests.
- Pinned PEP 517 build dependencies.
- Added the release verifier checking wheel/sdist, clean install, smoke tests,
  `pip check`, CycloneDX 1.6 SBOM, `pip-audit`, SHA256 digests, and source
  identity.
- Split the package-index workflow into read-only build and OIDC publish jobs.
- Excluded test directories missing support files from the sdist; evidence
  harnesses, templates, and E5 fixtures remain included.

### Documentation and tutorials

- Reorganized the home page, API reference, installation guide, ThetaSpec
  guide, evidence guide, and changelog.
- Task-oriented tutorial entry points live in `docs/tutorials/index.md` and
  `tutorials/README.md`.
- Standardized notebook cell IDs, causal wording, and cross-page links.
- Added Windows PowerShell installation examples.
- Local link checks now cover `{doc}` roles, toctrees, and standard Markdown
  links.

### Executable evidence tools

- E4: synthetic `fastp` three-way contract harness covering direct CLI,
  `FastpRunner`, and an independent baseline.
- E5: synthetic CAMI profile evaluator parity covering precision, recall, F1,
  L1, UniFrac, and malformed inputs.
- E9: external-user study pack and fail-closed preflight.
- Wastewater: metadata readiness checker and H1–H4 preregistration template.

These tools provide software contract or study-readiness evidence only, not
biological validation.

## Suggested tutorial order

For contributors authoring tutorials from this branch, follow a task-led order
rather than starting from the full API inventory:

1. `docs/get_started/introduction.md`: project positioning and first analysis.
2. `docs/tutorials/quickstart.ipynb`: installation, import, diversity, and basic
   plotting.
3. `docs/tutorials/objects.ipynb`: differences among `ThetaData`,
   `SparseThetaData`, and `MuThetaData`.
4. `docs/tutorials/io.ipynb`: importing external tables and tool outputs.
5. `docs/tutorials/diversity.ipynb`: alpha/beta diversity and group tests.
6. `docs/tutorials/integrate.ipynb`: cross-assay linking and relation queries.
7. `docs/tutorials/project.ipynb`: project-level relations, evidence, and
   provenance.
8. `docs/tutorials/end_to_end.ipynb`: chaining modules into a complete task.

Prefer the in-repo synthetic fixtures when writing tutorials. Real external
tools and databases are installed separately; do not present reader tests or
synthetic harnesses as real-tool validation.

## Local verification summary

- Full test suite: 3797 passed, 22 skipped.
- Documentation tests: 210 passed.
- Evidence harness: 93 passed.
- Release/constraint helpers: 24 passed.
- Wheel: 212 files; sdist: 245 files, 0 test files.
- `pip-audit`: 5 dependencies audited in the wheel environment, with ThetaVerse
  skipped because it is not on the package index; 69 release-tool packages had
  no known vulnerabilities.
- Unified website build, Ruff, actionlint, local links, and stable-constraint
  drift checks all passed.

## Explicitly incomplete items

- `pixi.lock` is still an older version and must be regenerated on Linux.
- Public source repository, documentation hosting, and package-index entry
  points have not yet been activated by the owner.
- E4 real-tool equivalence, E5 CAMI truth evaluation, and E9 external-user
  testing remain open.
- No qualifying real cohort is yet in hand for the wastewater main case.
- This branch does not represent a public release of `0.4.0`.

## Installing from the yuan branch

Readers first need repository access from the owner. Once granted:

```bash
git clone --branch yuan https://github.com/PKU-EMBL/ThetaVerse.git
cd ThetaVerse
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -c constraints/python312-stable.txt -e '.[plot]'
```

On Windows, place the checkout under a pure-ASCII path. Use `.[full]` for the
full scientific stack and `.[dev]` for the development environment.
