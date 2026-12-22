"""Lazy compatibility name for the existing plotting layer."""

from .. import pl as _source

__all__ = _source.__all__


def __getattr__(name):
    return getattr(_source, name)


def __dir__():
    return sorted(__all__)
