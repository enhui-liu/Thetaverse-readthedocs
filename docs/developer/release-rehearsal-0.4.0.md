# 0.4.0 release rehearsal

Everything between the 0.3.0 tree and a taggable 0.4.0 release, rehearsed
end to end on 2026-11-29. Nothing here is published; the workflow file in the
tree is inert until merged and a tag is pushed, per the gate rule.

## Version decision

`0.4.0` (minor). Accumulated since 0.3.0: ThetaSpec frozen at 1.0 with
registered migrations (old artifacts load unchanged — verified on a saved
draft.2 tutorial artifact), native-Windows platform support (the `which()`
executable-discovery fix plus test portability), the extras dependency-graph
repair that made `full`/`dev` and the CI stable profile resolvable, and the
release pipeline. No public API was removed or changed semantics, so the
bump is minor, not major. A package-level `1.0.0` is deliberately left for
the owners to align with the manuscript, whenever that decision is made.

Version references aligned in three places: `src/thetaverse/_version.py`,
`CITATION.cff`, and the changelog heading (now `0.4.0 (unreleased)` with the
bump reasoning recorded inline). The dynamic version means builds derive from
`_version.py` alone; the other two are metadata that must track it.

## Rehearsal battery

| Step | Result |
| --- | --- |
| Build sdist + wheel (`THETAVERSE_NO_ACCEL=1`) | `thetaverse-0.4.0.tar.gz` + `thetaverse-0.4.0-py3-none-any.whl` |
| `twine check` on both artifacts | PASSED, PASSED |
| Clean venv install of the wheel | `thetaverse.__version__` = 0.4.0, `THETASPEC_VERSION` = 1.0, accel backend = `python` fallback, smoke `ThetaData` → `pp.relative_abundance` OK, resolved from site-packages |
| `pip check` in the install venv | no broken requirements |
| `tests/test_accel.py` against the installed wheel | 6 passed, 2 skipped (Cython extension not built in the pure wheel — expected; the sdist carries the `.pyx` and the build requirement) |
| Release tag guard rehearsal | `built=0.4.0 tag=v0.4.0` — pass, using the exact guard script from `publish-pypi.yml` |
| Full suite at 0.4.0 | see below |

## Full-suite gate at 0.4.0

Run with the tree source asserted before collection (`thetaverse.__file__`
inside the local checkout, not an editable install pointing elsewhere —
a mismatched-source run was started by mistake, caught, and redone). Result:

```text
3586 passed, 0 failed, 60 skipped   (native Windows, 2026-11-29)
```

Identical to the 0.3.0-plus-changes baseline — the version bump touches no
behavior, and the suite proves it.

## Completion pass (same day, after self-review)

The first rehearsal pass covered the wheel path; a self-review found the
battery thinner than the 0.3.0 one and closed four gaps:

1. **Item-level outcome diff** between the 0.3.0-plus-changes gate and the
   0.4.0 gate — not just counts. The 60 skips are the identical set, zero
   failures in both, zero status drift. A new skip masking a would-be
   failure is ruled out, not assumed away.
2. **0.4.0 sdist manifest re-check** — LICENSE, CITATION.cff, pyproject,
   ``setup.py``, MANIFEST.in, README, `_metrics.pyx`, `_version.py` all in the
   385-file sdist; `_metrics.c` correctly absent (gitignored, sdist builds
   from the `.pyx`).
3. **sdist install path at 0.4.0** — fresh venv, `pip install` the tarball:
   version 0.4.0, spec 1.0, resolved from site-packages, `pip check` clean.
   All three artifact paths (wheel / sdist / compiled wheel at 0.3.0) are
   now covered across the two records.
4. **CITATION.cff validated** — parses as YAML, cff-version 1.2.0, version
   field aligned at 0.4.0. Plus `ruff check` on the three source files
   edited this round (`_version.py`, `_gtdbtk.py`, `_vfdb.py`) — all
   checks passed.

One limitation stated rather than hidden: the docs extra is not installed in
the gate venv, so the two new developer pages and the changelog heading were
not exercised by a strict Sphinx build this round. The edits are plain
markdown with toctree entries that resolve to existing files; the CI docs job
remains the authoritative check.

## Completion pass 2 (same day): the docs tier

The stated limitation — docs extra absent from the gate venv — was closed
rather than left to CI, and it found real defects the CI would have met
only after merge:

1. **14 documentation-example failures were environmental** — the pages'
   python blocks import matplotlib/sklearn/networkx; installing the analysis
   extras into the docs venv turned all 14 green. Not tree defects.
2. **The strict Sphinx build failed on four independent layers**, each fixed:
   - *mermaid lexer* — the design plan's architecture diagram fence names a
     lexer Pygments does not ship; `docs/conf.py` registers a TextLexer alias
     for `mermaid` (the source stays valid mermaid; a real renderer can
     replace the alias later).
   - *autosummary stub* — `docs/api/core.md` listed `thetaverse.core.settings`,
     a live instance autosummary cannot stub; the page now names the instance
     in prose and stubs only the class and helpers (both API-page tests pass).
   - *duplicate documents* — the ecosystem tutorials ship `.ipynb` plus
     same-stem `.md` companions; Sphinx sees both as one document name. The
     companions are now in `exclude_patterns` (enumerated, ``index.md`` kept) —
     notebooks stay canonical per the ecosystem index's own statement.
   - *unbalanced RST emphasis* — two `defense` reader docstrings opened
     emphasis with bare `*_...*` globs; now double-backtick literals. This
     fix lives in the source and reaches the docs build only through the
     installed package, so the verification reinstalls the tree first.
3. Attribution — none of the four layers came from this round's packaging
   edits; they were dormant because the docs tier had never run against this
   tree locally. Closing the stated limitation was what surfaced them.

Final state of the docs tier, after reinstalling the fixed tree into the
docs venv (autodoc reads the installed package, so source docstring fixes
reach the build only through reinstall):

```text
sphinx-build -W --keep-going: build succeeded, 0 warnings
```

The full `tests/test_docs.py` suite — examples, API coverage, notebook
hygiene, strict build — passes in the same venv. The limitation stated in
the first completion pass is closed; CI's docs job now re-verifies a tier
that is already green locally instead of discovering it.

## What remains between this tree and package index

Owner decisions, in order: review the uncommitted tree (203+ files),
merge it, register the trusted publisher on package index (one-time, instructions in
the workflow header), then push `v0.4.0`. The guard makes a mismatched tag
impossible to publish. The conda-forge feedstock and the DOI archive stay on
the ROADMAP as separate open items.
