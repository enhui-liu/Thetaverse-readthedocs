# BGC output ingest

## Objective

Read region-prediction reports into evidence rows with genome identifiers and
explicit coordinates. This page demonstrates the real reader contract on local
synthetic inputs.

## Input contract

The example below creates minimal valid inputs inside a temporary directory and
calls the real ThetaVerse readers; it is a **local synthetic contract example**,
not a real genome prediction or biological result. Region reports use
`records[].areas` JSON or `clusters.tsv`, `genome_id` is required, and
`database_version` is optional.

## Minimal code

Input files are managed by `TemporaryDirectory` and deleted automatically after
execution; the code reads no local data paths.

```python
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from IPython.display import display

from thetaverse import bgc

pd.set_option("display.max_columns", None)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    antismash_path = root / "antismash.json"
    antismash_path.write_text(
        json.dumps(
            {
                "version": "8",
                "records": [
                    {
                        "id": "contig_1",
                        "areas": [
                            {"start": 900, "end": 100, "products": ["NRPS", "terpene"]}
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    gecco_path = root / "clusters.tsv"
    gecco_path.write_text(
        "sequence_id\tcluster_id\tstart\tend\ttype\taverage_p\n"
        "contig_1\tcluster_1\t10\t200\tNRP;Polyketide\t0.95\n",
        encoding="utf-8",
    )

    evidence = bgc.read_antismash(
        antismash_path, genome_id="GCA_000000", database_version="7.0"
    )
    gecco = bgc.read_gecco(gecco_path, genome_id="GCA_000000")
    columns = [
        "genome_id",
        "entity_id",
        "entity_type",
        "feature_id",
        "contig_id",
        "start",
        "end",
        "coordinate_system",
        "tool",
        "tool_version",
        "database_version",
    ]

    print("Local synthetic contract example: antiSMASH JSON reader")
    display(evidence[columns])
    print("Local synthetic contract example: GECCO TSV reader")
    display(gecco[columns + ["average_p"]])

    assert len(evidence) == 2
    assert evidence["entity_id"].nunique() == 1
    assert evidence["spans_origin"].all()
    assert evidence["coordinate_system"].eq("0-based-half-open").all()
    assert len(gecco) == 2
    assert gecco["entity_id"].nunique() == 1
    assert gecco["average_p"].eq(0.95).all()
    assert gecco["coordinate_system"].eq("GECCO-native").all()
```

## Expected output

Running the cell displays two evidence tables for antiSMASH and GECCO. Core
columns are `genome_id`, `entity_id`, `entity_type`, `feature_id`, `contig_id`,
`start`, and `end`, while preserving `tool`, `tool_version`, `database_version`,
and `coordinate_system`. The JSON reader uses `0-based-half-open` coordinates
and marks origin-spanning intervals with `spans_origin`; the TSV reader keeps
native coordinate conventions. Assertions confirm that a multi-product region
remains one region represented by multiple evidence rows.

## Scope and limitations

Ingestion only without tool execution; running external binaries is outside the
framework's scope. Protoclusters and candidate clusters are not extra entities.
Product labels do not imply biological activity.

## Evidence pointers

`tests/test_annotation_extensions.py` and `tests/test_native_annotation_formats.py`.
