# ADR 0012: Documentation information architecture and module filenames

- Status: accepted
- Date: 2026-08-19

## Context

After ADR 0011 the public types are `ThetaData` / `MuThetaData`, but docs
still read as a pile of folders (`getting_started/`, numbered notebooks,
`workflows/` mixed with user guide) and several source files still used the
old nouns (`assay.py`, `project.py`, `_compat.py`).

Topic-oriented reference sites are usable because:

* a **user guide** (how to think) is separate from **tutorials** (executable)
  and from **API** (every public name, grouped);
* filenames are **topic words**, not numbers or internal jargon;
* API pages group autosummary by concern (diversity, ordination, tests), not
  one undifferentiated dump.

## Decision

### Documentation tree

```
install.md
get_started/     introduction by example (task-oriented)
usage/           user guide (objects, grammar, io, recipes, …)
tutorials/       notebooks named by topic
api/             package reference (thetaverse.data, io, pp, tl, …)
cli/
developer/
changelog/
```

Sidebar captions follow the task structure: Install, Get Started, Tutorials, Advanced
Concepts, Package Reference, Cheatsheets.

The three product rules (shared objects, composable grammar, not a
distribution) are the user-guide index, not a side essay.

### Source filenames that must match the types

| Before | After |
| --- | --- |
| `core/assay.py` | `core/thetadata.py` |
| `core/project.py` | `core/muthetadata.py` |
| `core/_compat.py` | `core/_bridge.py` |
| `io/_project.py` | `io/_read_mtdata.py` |
| `tl/_project.py` | `tl/_muthetadata.py` |

Tool-named readers (`io/_card.py`) and `pp/_filter.py`-style verbs stay:
those names already describe the file.

## Consequences

**Good.** The sidebar matches how topic-oriented reference sites are read. Imports name
the type (`from thetaverse.core.thetadata import ThetaData`).

**Costs.** Bookmarks to `getting_started/` and `01_quickstart.html` break.
Tests that hard-coded those paths were updated.

**Rejected.** Numbering notebooks (`01_…`) — ordering belongs in the index
table, not the filename. Putting recipes under `workflows/` — that word
already means the CLI package.
