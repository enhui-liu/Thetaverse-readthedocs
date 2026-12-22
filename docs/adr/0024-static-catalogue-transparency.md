# ADR 0024: Static catalogue transparency and revocable trust

## Context

ADR 0021 made a single catalogue bundle tamper-evident, but a publisher could
still serve an older valid bundle, remove a release, or continue trusting a
known-compromised key. A mutable “revoked keys” file would merely move that
rollback problem. A catalogue browser also cannot rely on importing plugin
code to establish trust.

Sigstore's Rekor documents the relevant model: an immutable, tamper-evident
log, signed checkpoints, monitoring, and independent witnesses. ThetaVerse
does not yet have the operational scale or service team that justifies
implementing a Rekor-compatible Merkle service.

## Decision

Add two versioned layers:

- registry-threshold-signed key revocations with prospective and all-history
  scopes, explicit issue/effective times, role binding and optional same-role
  replacement IDs;
- a statically publishable hash chain embedding complete catalogues and
  revocations, committed by one log-operator signature and a configurable
  independent witness threshold.

Clients may retain a checkpoint and require the next bundle to contain its
exact prefix. A linear suffix `ConsistencyProof` makes this comparison
portable. Audits reject payload mutation, deletion, reordering, truncation,
same-size forks, rewritten prefixes, invalid or reused role keys, insufficient
revocation approval, and missing witnesses. Every operation is data-only.

## Consequences

Small registries can publish on ordinary static storage and be verified
offline. Key compromise now affects the catalogue decision rather than living
only in policy prose. Role separation makes a witness signature meaningful.

The proof is linear in entries added since the retained checkpoint and is not
appropriate for a global high-volume service. Witnesses make equivocation
detectable when checkpoints are compared; they cannot prevent a fully
colluding operator/witness set. Deployment, key custody, independent monitor
operation and incident communication remain institutional work and must not be
claimed merely because the format exists.

Rejected alternatives were an unsigned revocation side file (rollbackable),
one operator signature without witnesses (easy equivocation), and an immediate
Rekor-compatible service (operational complexity without a measured workload).

Compatibility impact is additive: old v1 trust stores still parse and remain
valid for direct catalogue audits. Transparency audit requires the new optional
operator and witness groups.
