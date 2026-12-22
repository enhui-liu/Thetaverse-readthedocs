# Evidence and claiming limits

```{note}
**What ThetaVerse can currently claim**

Implemented interfaces, validated components and complete scientific
workflows are different things. This page defines the boundary.
```

ThetaVerse separates an implemented interface from a validated scientific
claim. Use this page when writing a methods section, reviewing a tutorial or
deciding whether a result is ready to report.

## Maturity levels

| Level | Meaning | What may be stated |
| --- | --- | --- |
| L0 | Planned: only a design or issue exists | The feature is planned; no usable implementation is implied |
| L1 | Import: external results can be read and standardized | A reader or import path exists; validation beyond import is not implied |
| L2 | Adapter: an external tool can be invoked and passes a smoke test | The adapter is implemented and smoke-tested under recorded conditions |
| L3 | Validated: equivalence with direct CLI or a reference implementation has been checked | Results match a named reference under recorded conditions |
| L4 | Reference: public-data end-to-end validation, provenance, tutorials and cases are complete | A complete reference workflow and case are available |

These are the Framework-plan definitions. For non-adapter components, the
inventory uses L2 for executable contract/smoke validation. An external adapter
is not awarded L2 until a real executable has been invoked and smoke-tested;
simulated tools remain software evidence only. Repository fixtures and contract
tests do not by themselves establish L3 reference equivalence or L4 end-to-end
evidence. The main text and abstract may describe only L3–L4 capabilities as
formally supported. L1–L2 belongs in a capability inventory or supplement. The
current domain-by-domain standing is recorded in the
[maturity inventory](../developer/maturity-inventory.md).

## Semantic guards that travel with the data

- A MAG row is a genome observation, not a biological sample replicate.
- Rarefaction requires integer counts and an explicit sampling depth.
- An imported host prediction remains a prediction until independent evidence
  supports observed host assignment.
- Co-occurrence is not co-location, and association is not causality.
- Same-MAG membership is not confirmed hosting, and MGE association is not
  demonstrated mobility.
- Units, measurement types and database versions are part of the result; they
  are not optional metadata.

These rules are enforced by typed validation where the interface supports it.
Legacy undeclared objects remain readable for compatibility, but readability is
not strict ThetaSpec conformance.

## Open evidence gaps

The following claims are not currently supported:

1. Real-tool adapter equivalence against direct command-line execution.
2. CAMI truth-based evaluation across the required scenarios.
3. External-user validation of the tutorial path.
4. The planned wastewater and receiving-water main case.
5. Exact executable replay from the provenance graph.
6. New GPU or compiled-backend performance claims without a target-hardware run.

An implemented reader, a passing unit test or a rendered notebook does not close
these gaps by itself. The synthetic E4/E5 harnesses and the E9/wastewater
preparation tools make the required checks executable, but their outputs remain
contract evidence or study-preparation artifacts rather than scientific
validation.

## How to report a result

For every capability sentence, record:

- the maturity level and the evidence that supports it;
- the software version, schema version and relevant database versions;
- the sample unit, measurement type and unit;
- the number of tested features or comparisons and the correction method;
- the effect size and uncertainty where the method provides them;
- the limitations that would change the interpretation.

For tutorial outputs, state when the data are synthetic, when a cohort is a
subset of a published dataset and which published signature was used as a
sanity check. A reproduced pattern is not independent biological validation.

## Where the evidence lives

- {doc}`../developer/maturity-inventory` — current levels and gaps
- {doc}`../developer/evidence-framework-alignment` — what the executable harnesses do and do not establish
- {doc}`../developer/evidence-protocols` — executable E4/E5/E9/wastewater protocols
- [validation-evidence-register.json](../developer/validation-evidence-register.json) — machine-readable open-evidence status
- {doc}`../developer/framework-alignment-review` — historical pre-freeze audit
- {doc}`../developer/thetaspec-freeze-decision` — ThetaSpec 1.0 decision
- {doc}`../usage/thetaspec` — semantic contract and migration boundary
- {doc}`../usage/capability-matrix` — ThetaVerse interface inventory and validation boundaries
