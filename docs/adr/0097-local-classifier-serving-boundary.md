# ADR 0097: Bounded local classifier serving boundary

## Context

`ClassifierRegistry` makes portable Logistic artifacts addressable and
integrity-checked, but a notebook or batch process still had to implement its
own request validation and access control before exposing predictions. An
unbounded or unauthenticated HTTP adapter would make the JSON artifact safe in
storage but unsafe in operation.

## Decision

Add `io.ClassifierService` as a deliberately small standard-library boundary
above the registry:

- requests use the versioned
  `thetaverse.classifier-request/v1` schema and strict UTF-8 JSON;
- every model/listing request requires a bearer token checked with constant-time
  comparison;
- request bytes, samples, features, row widths, IDs and finite numeric values
  are bounded and validated before pandas materialisation;
- registered models are loaded through the existing SHA-256 and path checks;
- `GET /health` is the only unauthenticated endpoint, while `GET /models` and
  `POST /predict` are authenticated;
- structured audit records retain request/model IDs, status and dimensions but
  never feature values or bearer tokens; an optional JSONL sink supplements a
  bounded in-memory audit buffer;
- the server binds to loopback by default, and non-loopback binding requires an
  explicit opt-in.

## Consequences

Local services and trusted gateways now share a reviewable request contract,
with predictable failure status codes and no executable model deserialisation.
The boundary remains intentionally modest: it does not provide TLS, rate
limiting, identity federation, tenant isolation, model rollout/rollback or a
public internet deployment. Those controls must be supplied by an operational
gateway before a non-loopback service is exposed.

## Rejected

Embedding a web framework, accepting arbitrary Python objects, logging request
matrices, or silently allowing anonymous predictions would increase deployment
surface without evidence that ThetaVerse can safely govern those behaviours.
