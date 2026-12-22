# Test gate record: 2026-11-24

A full-suite run as the recorded gate for the E1/E2/E3 axes (schema
competence, round-trip fidelity, numerical correctness). Everything below is
reproducible from a clean checkout with the commands given.

## Environment

| Item | Value |
| --- | --- |
| OS | Windows (win32 10.0.26200), native — not WSL |
| Python | 3.12.1, fresh venv |
| Install | `pip install -c constraints/python312-stable.txt -e '.[test,plot,graph,ml,longitudinal,scverse,ordination,composition,biom,qza]'`, `pip check` clean |
| Pinned stack | numpy 2.5.4, pandas 3.1.0, scipy 1.18.1, scikit-bio 0.7.4, statsmodels 0.14.6, anndata 0.13.4, zarr 3.4.1, matplotlib 3.11.2, networkx 3.7, scikit-learn 1.9.1 |
| Command | `pytest tests -q` with JUnit capture |

The heavy extras (tree/PyQt5, umap/numba, interactive, lazy, bundle, accel)
were not installed; the suite skips their tests by design (212 `importorskip`
guards, no module-level heavy imports), so 62 skips are expected and correct.

## Result

**3404 passed, 152 failed, 62 skipped** (3618 collected, 0 errors).

Every one of the 152 failures is in the external-adapter test family
(`test_external_*.py`, plus two `test_s4_reference_pipeline.py` fixture
executions that run stubbed tools). Two construction assumptions put them
there, both POSIX-only:

1. **Shebang stubs.** The tests write fake tools as `#!{sys.executable}` files
   with no extension (`tests/test_external_gtdbtk.py:18`). Linux honours the
   shebang; native Windows `exec` fails with `WinError 193`
   (`%1 is not a valid Win32 application`).
2. **Hardcoded POSIX separators.** Assertions compare rendered command lines
   against strings like `/data/my output/report` while Windows path
   resolution produces backslashes.

No failure outside that family. The CI matrix runs ubuntu and macOS only;
whether to make the suite green on native Windows (skip guards, `.bat` stub
generation, separator normalisation) is a maintainer decision recorded here
rather than taken. This inference is drawn from the CI configuration, not from
a documented statement of intent.

## What this run caught and fixed

The gate paid for itself immediately. Six genuine defects, all fixed and
re-verified:

1. **Public API documentation drift** — exported `thetaverse.io` names changed
   without the API page listing them (`test_docs.py` failed). Entries refreshed.
2. **`docs/usage/coverage.md` drift** — the Ingest card quoted 64 `io` names;
   the live count was 67 at the time. After the dedicated bridge removal it is
   62, and the coverage page has been refreshed again.
3. **scikit-bio 0.7.0 PERMDISP signature** — the reference call in
   `test_s3_numerical_reference.py` broke because skbio 0.7.0 added a
   `dimensions` parameter defaulting to 10, which no longer fits the
   six-sample fixture (skbio's own pcoa rejects 10 > 6). The test now asks
   for the full-dimensional space explicitly, under either the 0.7 or the
   pre-0.7 parameter name.
4. **Package identity wording** — `__description__` said "unified metagenomic
   analysis"; `test_datasets.py` requires the word "metagenomics". Reworded
   to "unified analysis of metagenomics".
5. **Store absence markers were not canonical** — in-memory store
   construction surfaced `NaN` while both serialization paths
   (`.tvtdata`, `.h5mu`) surfaced `None`, so a strict round-trip comparison
   could never match (`test_io_interop.py` failed). Absence is now
   canonicalised to a single marker in `core.spec.table`, the one helper all
   three stores build through.
6. **Deprecated pandas expansion via `.at`** — `workflow/_manifest.py` wrote
   new columns with `out.at[row, new_column]`, which pandas 3.1 deprecates
   (Pandas4Warning, escalated to an error by the repo's own warning policy;
   14 `test_s4_reference.py` failures). Columns are now created before the
   first write.

Fixes 5 and 6 are library-side; 1, 2, 3, 4 are doc/test-side.

## Standing after this record

E1/E2/E3 now have a dated, reproducible gate run on Windows with a pinned
stack: 3404 passing assertions covering the schema questions, round-trip
fidelity and numerical reference parity. The residual 152 are a known,
classified portability gap in the adapter test family, not failures of the
library under test. The `full,test` run on CI (ubuntu/macOS) remains the
reference for the adapter family until the Windows question above is answered.

A post-freeze rerun on 2026-11-26 produced **3426 passed / 152 failed /
62 skipped** — exactly the 22 newly added pins passing and a failure set
identical to this record's, item by item (see
`thetaspec-freeze-decision.md`).

## Addendum, 2026-11-28: the suite is now green on native Windows

The 152 residual failures were eliminated, with one correction to this
record's classification. Two of the 152 (the `test_s4_reference_pipeline`
fixture executions) were **not** POSIX-stub failures: they were missing the
`bundle` extra (`pyarrow`), which the `_import_a` workflow task needs to write
a project bundle. Installing `pyarrow` fixed both. The other 150 were the
POSIX construction assumptions described above; they were fixed as follows:

- **Shebang stubs** — every fake-tool helper in the adapter test family now
  generates, on Windows, a sibling `.py` script plus a `.bat` launcher that
  invokes the test interpreter on it; POSIX keeps the shebang file. The
  runner-visible contract (launchable path, argv, outputs) is unchanged.
- **Separator assertions** — build-command shape assertions now accept both
  the verbatim caller path and its OS-native rendering
  (`{supplied, str(Path(supplied))}`). The invariant under test — every path
  survives as one unsplit, unquoted argv element — is unchanged.
- **Library fix found by the campaign**: `thetaverse.external.which` accepted
  any readable file as an executable override on Windows, because
  `os.access(X_OK)` has no executability meaning there. A concrete file
  override is now accepted only when its suffix is launchable (PATHEXT); a
  bare command name in the override is still resolved through PATH.

Result, same tree, same pinned stack plus `pyarrow`:

```text
3586 passed, 0 failed, 60 skipped   (native Windows, 2026-11-28)
```

The Windows portability question from the original record is therefore
answered: the suite is green on all three platforms the classifiers claim,
and the claiming rule in `maturity-inventory.md` no longer needs the Windows
caveat.
