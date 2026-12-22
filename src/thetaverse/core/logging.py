"""Logging setup for ThetaVerse.

The library never configures the root logger on import. :func:`configure`
attaches a handler to the ``thetaverse`` logger only when requested;
library users keep full control of their own logging configuration.
"""

from __future__ import annotations

import logging
import sys

__all__ = ["get_logger", "configure", "apply_verbosity", "LOGGER_NAME", "VERBOSITY_LEVELS"]

LOGGER_NAME = "thetaverse"

#: Mapping from :attr:`thetaverse.settings.verbosity` to logging levels.
VERBOSITY_LEVELS: dict[int, int] = {
    0: logging.ERROR,
    1: logging.WARNING,
    2: logging.INFO,
    3: logging.DEBUG,
}


def get_logger(name: str | None = None) -> logging.Logger:
    """Return the ThetaVerse logger, or a child of it.

    Parameters
    ----------
    name
        Optional dotted suffix or fully qualified module name.
        ``get_logger("taxonomy")`` returns the ``thetaverse.taxonomy`` logger;
        ``get_logger(__name__)`` preserves a ThetaVerse module's name.
    """
    if not name:
        return logging.getLogger(LOGGER_NAME)
    if name == LOGGER_NAME or name.startswith(LOGGER_NAME + "."):
        return logging.getLogger(name)
    return logging.getLogger(f"{LOGGER_NAME}.{name}")


def apply_verbosity(verbosity: int) -> None:
    """Set the ThetaVerse logger level from a 0..3 verbosity code.

    Does not attach handlers; the user controls logging configuration.
    Safe to call from :attr:`Settings.verbosity`.
    """
    level = VERBOSITY_LEVELS.get(int(verbosity), logging.WARNING)
    logging.getLogger(LOGGER_NAME).setLevel(level)


def configure(
    level: int | str = logging.INFO, *, stream=None, force: bool = False
) -> logging.Logger:
    """Attach a stderr handler to the ThetaVerse logger.

    Parameters
    ----------
    level
        Logging level, as an ``int`` or a name such as ``"DEBUG"``.
    stream
        Destination stream. Defaults to ``sys.stderr`` so that logging never
        contaminates machine-readable output written to stdout.
    force
        Replace any handlers already installed on the ThetaVerse logger.

    Returns
    -------
    logging.Logger
        The configured ``thetaverse`` logger.
    """
    logger = logging.getLogger(LOGGER_NAME)
    if force:
        for handler in list(logger.handlers):
            logger.removeHandler(handler)
    if not logger.handlers:
        handler = logging.StreamHandler(stream if stream is not None else sys.stderr)
        handler.setFormatter(
            logging.Formatter(
                fmt="%(asctime)s %(levelname)-7s %(name)s: %(message)s",
                datefmt="%H:%M:%S",
            )
        )
        logger.addHandler(handler)
    logger.setLevel(level)
    # Messages are emitted by our handler; don't duplicate them via the root.
    logger.propagate = False
    return logger
