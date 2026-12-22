# CAMI ADR reconciliation

The repository contains historical ADRs that describe CAMI accuracy APIs,
OPAL/AMBER parity work and benchmark assets. Those ADRs are retained for
traceability, but they do not describe the current source tree.

## Current source reality

The current public taxonomy and MAG namespaces expose CAMI profile reading and
related readers. They do not expose the historical
`taxonomic_profile_accuracy`, `genome_binning_accuracy` or
`read_cami_binning` APIs. No current benchmark directory or parity test supports
those ADR claims.

The valid current evidence is narrower:

- CAMI/Bioboxes profile parsing is implemented and tested.
- Reader tests establish format and validation contracts.
- `tools/evidence/e5.py` checks rank-specific synthetic profile metrics against
  hand-computed fixtures and an independent reference implementation.
- The synthetic parity harness is not a restoration of the historical accuracy
  APIs and is not OPAL/AMBER parity.
- None of these establishes truth-based taxonomic or binning accuracy.

## Interpretation rule

ADR 0027, 0028 and 0030 must be read as historical design records. They cannot be
cited as evidence that E5 is complete. Any future restoration of the accuracy
APIs must include the implementation, independent parity tests, immutable
benchmark assets and a recorded CAMI run.

The executable protocol is in {doc}`evidence-protocols`. The machine-readable
status is `developer/validation-evidence-register.json`.
