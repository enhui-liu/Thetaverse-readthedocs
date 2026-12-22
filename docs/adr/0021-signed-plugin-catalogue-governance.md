# ADR 0021: Signed plugin catalogue and namespace governance

- Status: accepted
- Date: 2026-08-28

## Context

ThetaVerse already generated deterministic plugin manifests and required real
smoke execution. That evidence was necessary but not sufficient for a community
catalogue: a submitted JSON file could be modified, an unrelated distribution
could claim another package's action namespace, and a reviewer could have tested
different wheel bytes from those eventually published. Browsing uninstalled
plugins must also avoid importing arbitrary entry points.

## Decision

Add `thetaverse.catalogue` with versioned, canonical JSON records for:

- content-addressed plugin releases binding an inspected wheel, its internal
  distribution metadata/entry points, and a conformance-backed manifest;
- ordered namespace grants and transfers;
- independent review statements binding the release digest, ownership revision,
  reproduced wheel hash and reproduced manifest hash;
- public-key trust stores divided into registry, publisher and reviewer roles.

All signatures use Ed25519. A grant needs registry approval and owner
acceptance. A transfer additionally needs the current owner's release. The
catalogue requires independent approval and rejects publisher self-review,
failed/static-only conformance, incomplete smoke coverage, placeholder
citations, identity drift and any signature/hash mutation.
The external trust store fixes the minimum approval threshold and forbids key
reuse across roles, preventing a bundle from downgrading its own policy.
Release/review timestamps are checked against the signed namespace interval so
a former owner cannot publish new bytes under a historical revision.

`thetaverse catalogue` verifies the complete bundle before exposing discovery
metadata. It reads ZIP metadata and JSON but never imports plugin code. The
crypto implementation is a lazy `thetaverse[catalogue]` extra, so the numerical
core remains numpy/pandas/scipy-only.

## Consequences

**Good.** Catalogue entries now have a precise trust boundary, ownership
history and reviewable release identity. A network service can store and serve
the same deterministic bundle without inventing another plugin schema.

**Costs.** Key custody, revocation, reviewer identity and transparency-log
operations remain organisational responsibilities. Content signatures prove
who approved exact bytes; they do not prove that a scientific method is valid.
Citation relevance and method quality still require expert review.

**Rejected.** A SHA-256 checksum alone was rejected because integrity is not
authorship. HMAC was rejected because distributing the verification secret
would let every consumer forge approvals. Importing installed entry points
during catalogue browsing was rejected because discovery is not permission to
execute third-party code.

**Deliberately not done.** This decision does not deploy a public registry,
certificate authority, revocation log or package installer. Those operational
layers must be built on the verified format and must not weaken its evidence
requirements.
