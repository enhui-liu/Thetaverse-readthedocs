"""Task-oriented alias for taxonomy; existing imports remain supported."""

from .. import taxonomy as _source

__all__ = list(_source.__all__)


def __getattr__(name):
    if name in __all__:
        return getattr(_source, name)
    raise AttributeError(name)


def __dir__():
    return sorted(__all__)
