# Published cohorts and contract snippets

Notebooks that run the downstream path on attributed published cohort data,
followed by short notebooks that show the public API shape, input declarations
and evidence boundaries of native workflows.

```{toctree}
:maxdepth: 1

../zeller_crc
Example-cohort chain <../ecosystem/real-cohort>
Relational project round trip <../ecosystem/relational-project>
BGC output ingest <../ecosystem/bgc-ingest>
Catalogue and reference resources <../ecosystem/catalogue-resources>
```

## Contract snippets

Callers provide file paths, objects and study-specific parameters. The local
tests behind these notebooks use constructed inputs and do not require an
external analysis runtime. They establish software contracts, not real-cohort
numerical reproduction or biological validation. A future real-data claim must
ship the data hash, license, environment and run record.

The default documentation build renders the stored outputs without executing
the notebooks, and unverified capabilities do not receive walkthroughs.

## Evidence rule

Adapter availability alone does not establish real-tool fidelity. A
three-way comparison of direct command-line execution, the ThetaVerse adapter
and the reference workflow needs a tools-equipped machine. Until that run
exists, describe adapters as implemented and semantically tested, not as
validated equivalents.
