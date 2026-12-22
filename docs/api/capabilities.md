# Capabilities

See {doc}`../usage/execution` and {doc}`../usage/capability-matrix`.

## When to use this namespace

Use `capability_matrix()` to inspect the runtime catalog,
`framework_inventory()` for conservative maturity statements, and
`capability_contracts()` for the versioned input/output and failure contracts of
the MAG-first path. `check_capability_contract()` checks the subset with an
executable validation boundary. `agent_catalog()` combines public operations,
external runners, bridges and capability contracts for discovery. It does not
execute tools.

## Minimal example

```python
from thetaverse.capabilities import capability_contracts, get_capability_contract

contracts = capability_contracts()
print(len(contracts))
print(get_capability_contract("mag.bin")["required_tools"])
```

## Inputs, outputs and limits

Contracts declare required state, tools, databases, side effects, failure modes
and evidence boundaries. Twelve contracts are discoverable metadata; four also
have executable checkers. Real execution still requires the pilot harness to
verify file hashes, schemas, container-runtime execution, command results and
output equivalence. The harness is a preregistration and evidence collector, not
a MAG workflow executor.

### Enforced versus declared-only contracts

Each contract reports `enforcement_status`. Use
`check_capability_contract(contract_id, state)` to run the explicit checker. It
returns a list of error tokens; an empty list means the enforced checks passed.
A `declared_only` contract returns
`contract_not_enforced_declared_only` rather than pretending its postconditions
were checked.

| Enforcement status | Contracts | Boundary |
| --- | --- | --- |
| `enforced` | `mag.validate_inputs`, `mag.qc`, `mag.relations`, `mag.bundle` | The checker validates supplied state and supported postconditions when called. It does not install or run external tools. |
| `declared_only` | `mag.assemble`, `mag.map_depth`, `mag.bin`, `mag.dereplicate`, `mag.abundance`, `mag.taxonomy`, `mag.genes`, `mag.annotation` | Discoverable metadata only; the pilot must verify execution, outputs and identity separately. |

For `mag.qc`, `mimag_evidence_incomplete` is an explicit evidence-gap token when
marker completeness is not attested; it is not a claim that completeness or
contamination thresholds failed. For `mag.bundle`, the checker requires a
self-contained bundle and validates manifest paths, regular-file payloads,
recorded sizes and SHA256 hashes. A reloadable bundle is not executable replay.
P1a-G1 enforces the input contract; QC, relation and bundle postconditions are
assessed after their outputs exist, and P1a-G5 additionally verifies artifact
integrity after moving the bundle to a temporary directory.

A contract entry or a successful checker call does not promote maturity, close
E4/E5/E9 or establish biological validity. Reference B currently does not
implement the dRep or CoverM stages; the P1a profile declares them separately.

```{eval-rst}
.. autosummary::
   :toctree: reference/capabilities
   :nosignatures:

   thetaverse.capabilities.AUDIT_DATE
   thetaverse.capabilities.SOURCES
   thetaverse.capabilities.capability_matrix
   thetaverse.capabilities.capability_contracts
   thetaverse.capabilities.check_capability_contract
   thetaverse.capabilities.get_capability_contract
   thetaverse.capabilities.framework_inventory
   thetaverse.capabilities.MATURITY_LEVELS
   thetaverse.capabilities.agent_catalog
   thetaverse.capabilities.plan_tool
```
