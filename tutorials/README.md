# ThetaVerse advanced and repository-local tutorials

This directory is a **supplementary collection for advanced users and repository
maintainers**. It is not a second public tutorial homepage. The only public hub
is [docs/tutorials/index.md](../docs/tutorials/index.md); use the
[task router](../docs/tutorials/task-map.md) to choose a path by the decision you
need to make.

The public MAG learning path, environment check and real-data runbook live in
[docs/tutorials/mag/index.md](../docs/tutorials/mag/index.md). This collection
retains longer notebook-first workflows, specialist examples and planning material
with their own provenance and output directories.

## Choose a collection

| Topic | Start here | Role |
| --- | --- | --- |
| MAG quality, abundance, annotation relations and export | [Public MAG learning path](../docs/tutorials/mag/index.md) | Primary user path |
| Observation types, units, layers and provenance | [ThetaData](docs/ThetaData/index.md) | Advanced object and assay workflows |
| Explicit relations, evidence and exchange formats | [MuThetaData](docs/MuThetaData/index.md) | Advanced relational workflows |
| Shotgun workflow plans and sample profiles | [Metagenome workflows](docs/Metagenome-Workflows/index.md) | Plans and specialist material; not all routes are validated |
| ASV tables, public cohorts and community statistics | [Community statistics](docs/Community-Statistics/index.md) | Longer community workflows and case studies |
| Visualizing results stored in ThetaData | [Plotting](docs/Plotting/index.md) | Figure styling and presentation examples |
| Repeated measurements, co-occurrence and classification | [Analysis extensions](docs/Analysis-Extensions/index.md) | Optional extension workflows |

The [repository-local collection index](docs/index.md) lists examples by input
type. It links back to the public hub rather than maintaining a parallel homepage
or a site-to-repository crosswalk.

## Run locally

Use Python 3.12 and the same environment for the package and the notebook kernel.
From the `tutorials/` directory:

```powershell
python -m pip install -e "..[plot,bundle]" jupyterlab
python -m ipykernel install --user --name thetaverse-dev --display-name "ThetaVerse dev"
python -m jupyterlab
```

Select the `ThetaVerse dev` kernel in the notebook interface. The public MAG
notebooks declare that kernel name so they do not silently run against an unrelated global Python.
Install additional extras only for the optional workflow you choose.

The public synthetic MAG notebooks load `tv.datasets.mag_tutorial()` and do not
depend on a checkout-relative fixture path. The archived public case uses
`tutorials/data/public-mag-cazyme`; it does not re-run the historical annotation
tools, does not claim a validated MAG, and retains unresolved data-license terms.

## Evidence boundaries

Repository-local notebooks may exercise planning definitions, optional bridges or
archived data. A successful notebook run is not by itself real-tool equivalence,
an L4 reference workflow or biological validation. Check the
[evidence guide](../docs/usage/evidence.md) and
[capability matrix](../docs/usage/capability-matrix.md) before making a capability
claim.
