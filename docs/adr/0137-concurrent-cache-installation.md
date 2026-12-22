# ADR 0137: Cross-process-safe content-addressed cache installation

## Status

Accepted — 2026-09-01

## Context

ThetaVerse cache payloads are staged in a sibling directory and installed with
an atomic same-filesystem rename. That protects readers from a partial
payload, but two independent workers can still both observe a miss and race
through the backup/rename sequence. The second writer could replace a complete
entry or leave an incomplete backup after a process failure. A cache used by
parallel DAG jobs needs a narrow installation boundary without serialising the
scientific computation itself.

## Decision

Both linear and DAG cache writers now use a per-namespace installation lock.
Payload serialisation remains outside the lock; only the final existence check,
optional backup and rename are protected. POSIX hosts use an `flock` held by a
file descriptor, which is released by the operating system if a worker exits.
A bounded mkdir lock is retained for platforms without `fcntl`, including a
stale-lock timeout.

For a normal (`refresh=False`) run, a writer that loses the race discards its
staged payload and preserves the first complete entry. `refresh=True` keeps its
explicit replacement semantics. Lock files live beside the namespace rather
than inside it, so cache inspection sees only content-addressed entries.

## Consequences

Concurrent cache misses can still duplicate the expensive scientific call, but
they cannot interleave installation or overwrite the first non-refresh result.
Subsequent readers observe one complete, checksum-verified entry. The lock is a
cache-installation guard, not a database lock or distributed scheduler; shared
filesystems must still provide reliable advisory locking, and stale temporary
backups from a hard process kill remain an operational cleanup concern.

