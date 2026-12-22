# ADR 0004: Reference databases stay external and are discovered at runtime

- Status: accepted
- Date: 2026-07-18

## Context

ThetaVerse depends on seven reference databases: Bakta, CARD, dbCAN, eggNOG,
GTDB-Tk, PlasmidFinder and VFDB. Their sizes span four orders of magnitude —
PlasmidFinder is about 77 MB, while GTDB-Tk reference data runs to tens of
gigabytes. Each carries its own licence, and several are versioned in ways that
matter scientifically: a result is not reproducible without knowing which
release produced it.

The repository already contains `database/plasmidfinder/`, committed in an
earlier change.

Before the migration, database locations were resolved ad hoc. Some modules
read an environment variable, some accepted a flag, some computed a
repository-relative path. Two different variables (`DBCAN_DB_DIR` and
`DBCAN_DB`) were consulted for the same database in different places. One
fallback computed a path that could never resolve. When a database was missing,
the resulting error came from the underlying tool and rarely said which
variable to set.

## Decision

**Databases are not shipped in the wheel.** A licence and size audit has not
been done, and until it has, bundling redistributable-looking data would be a
licensing decision made by accident. `pyproject.toml` includes only `py.typed`
as package data.

**`database/` is kept in the repository and left alone.** It is existing user
data; deleting or relocating it is not this migration's call to make.

**One declarative registry** in `thetaverse.core.config`. Each database is a
`DatabaseSpec` naming its canonical key, the environment variable that locates
it, a human description used in error messages, and *marker files* that
identify a real copy of it. A spec may explicitly allow a single-file database;
GUNC uses this for its DIAMOND `.dmnd` reference.

**One resolution order**, used by every caller, first hit wins:

1. an explicit path passed by the caller;
2. an override registered with `settings.set_database(name, path)`;
3. the database's own environment variable;
4. `$THETAVERSE_DB_DIR/<name>`;
5. a bundled `database/<name>` directory, when running from a checkout.

Step 3 deliberately reuses the variables the underlying tools already define —
`BAKTA_DB`, `GTDBTK_DATA_PATH`, `EGGNOG_DATA_DIR`, `DBCAN_DB_DIR`,
`PLASMIDFINDER_DB`, `VFDB_DIR`. An environment already configured for those
tools works with ThetaVerse unchanged, which matters on shared HPC systems
where the databases are installed centrally and the variables are set by a
module file.

Step 4 is the new convenience: point `$THETAVERSE_DB_DIR` at one directory of
per-database subdirectories and everything resolves.

**Marker files, not mere existence.** A `DatabaseSpec` lists files a valid copy
must contain — `bakta.db` for Bakta, `CAZy.dmnd` for dbCAN, `*.fsa` for
PlasmidFinder. An empty or half-downloaded directory is rejected at resolution
time rather than producing a confusing failure from the tool minutes later.
For a declared single-file database, the filename itself must match a marker
pattern; existence alone is still insufficient.

**`thetaverse db` makes it visible.** The command reports, per database, which
directory was accepted or that none was, and with `--verbose` every candidate
tried in order with whether it exists. It exits non-zero when anything is
missing, so it works as an environment check in a script.

## Consequences

**Good.** One rule instead of seven. Missing-database errors name the exact
variable to set and list what was searched. Existing HPC environments work
without configuration. `thetaverse db` turns "the pipeline failed somewhere"
into a one-line answer.

**Costs.** Users must obtain databases themselves; there is no
`thetaverse download`. That is the honest position while the licence audit is
outstanding, but it is friction, and a downloader for the databases whose terms
clearly allow it is worth revisiting.

**Open.** Database *version* is not yet captured in provenance. Knowing a
GTDB-Tk result used release 214 rather than 220 is essential for
reproducibility, and the marker-file mechanism is the natural place to read it
from. Deferred, not dismissed.
