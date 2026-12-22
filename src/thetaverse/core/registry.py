"""Generic named registry used by readers and future plugins."""

from __future__ import annotations

from collections.abc import Iterator, MutableMapping

__all__ = ["Registry"]


class Registry[T](MutableMapping[str, T]):
    """Ordered name → object map with collision policy.

    Parameters
    ----------
    kind
        Human label used in error messages (e.g. ``"reader"``).
    """

    def __init__(self, kind: str = "item") -> None:
        self._kind = kind
        self._data: dict[str, T] = {}

    def register(
        self,
        name: str,
        value: T,
        *,
        overwrite: bool = False,
    ) -> T:
        """Register ``value`` under ``name``.

        Raises
        ------
        KeyError
            If ``name`` is taken and ``overwrite`` is false.
        """
        key = str(name)
        if key in self._data and not overwrite:
            raise KeyError(
                f"{self._kind} {key!r} is already registered. Pass overwrite=True to replace it."
            )
        self._data[key] = value
        return value

    def get(self, name: str, default: T | None = None) -> T | None:  # type: ignore[override]
        return self._data.get(str(name), default)

    def require(self, name: str) -> T:
        """Return the item or raise :class:`KeyError` with a known-names list."""
        key = str(name)
        if key not in self._data:
            raise KeyError(f"Unknown {self._kind} {key!r}. Known: {sorted(self._data)}")
        return self._data[key]

    def names(self) -> list[str]:
        return list(self._data)

    def clear(self) -> None:
        self._data.clear()

    # MutableMapping --------------------------------------------------------

    def __getitem__(self, key: str) -> T:
        return self.require(key)

    def __setitem__(self, key: str, value: T) -> None:
        self.register(key, value, overwrite=True)

    def __delitem__(self, key: str) -> None:
        del self._data[str(key)]

    def __iter__(self) -> Iterator[str]:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __contains__(self, key: object) -> bool:
        return str(key) in self._data

    def __repr__(self) -> str:
        return f"Registry[{self._kind}]({list(self._data)!r})"
