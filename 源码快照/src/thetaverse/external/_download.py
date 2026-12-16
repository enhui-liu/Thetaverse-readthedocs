"""Explicit, checksum-verified reference downloads without implicit extraction."""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path


def fetch_reference(
    url: str,
    destination: str | Path,
    *,
    sha256: str,
    timeout: float = 60,
    overwrite: bool = False,
) -> Path:
    """Download a caller-selected reference file and verify its SHA256 digest.

    An existing matching file is reused. A failed transfer or checksum mismatch
    preserves any existing destination. Archives remain archives; database
    licensing, extraction and tool-specific indexing are explicit user steps.
    HTTPS and local-test HTTP endpoints are supported. No database is fetched
    as a side effect of importing or running analysis functions.
    """
    parsed = urllib.parse.urlsplit(url)
    if parsed.scheme != "https" and not (
        parsed.scheme == "http" and parsed.hostname in {"localhost", "127.0.0.1", "::1"}
    ):
        raise ValueError("reference URL must use HTTPS (HTTP only for localhost)")
    if not re.fullmatch(r"[0-9a-fA-F]{64}", sha256):
        raise ValueError("sha256 must be a 64-character hexadecimal digest")
    if timeout <= 0:
        raise ValueError("timeout must be positive")
    target = Path(destination).expanduser().absolute()
    if target.is_symlink():
        raise ValueError("destination must not be a symlink")
    expected = sha256.lower()
    if target.exists():
        with target.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() == expected:
                return target
        if not overwrite:
            raise FileExistsError(f"destination exists with different content: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(prefix=f".{target.name}.", dir=target.parent)
    temporary = Path(temporary_name)
    try:
        digest = hashlib.sha256()
        with (
            os.fdopen(descriptor, "wb") as sink,
            urllib.request.urlopen(url, timeout=timeout) as response,
        ):
            if urllib.parse.urlsplit(response.geturl()).scheme != parsed.scheme:
                raise ValueError("reference redirect changed the transport scheme")
            for chunk in iter(lambda: response.read(1024 * 1024), b""):
                digest.update(chunk)
                sink.write(chunk)
            sink.flush()
            os.fsync(sink.fileno())
        if digest.hexdigest() != expected:
            raise ValueError("reference download SHA256 mismatch")
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)
    return target
