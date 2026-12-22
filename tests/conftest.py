"""Shared pytest fixtures.

ThetaVerse has two pieces of deliberately process-wide state: the ``thetaverse``
logger and :data:`thetaverse.core.config.settings`. Both are the right design
for a library — a user configures them once — but in a test session they leak
between tests, and the leak is silent.

The concrete failure this prevents: :func:`thetaverse.core.logging.configure`
sets ``propagate = False`` so that CLI output is not duplicated by a root
handler. Once any test invokes the CLI, records stop reaching pytest's
``caplog``, and every later ``caplog`` assertion passes vacuously or fails
depending only on test ordering. Resetting the state around each test makes
those assertions mean what they appear to mean.
"""

from __future__ import annotations

import logging

import pytest

from thetaverse.core.config import settings

# anndata >= 0.11 refuses by default to write pandas nullable string columns
# (the default under pandas 3), which breaks every h5ad/h5mu round-trip test
# on modern stacks. The setting does not exist on older anndata, where the
# previous write behaviour is already the default.
try:
    import anndata as _anndata

    _anndata_settings = getattr(_anndata, "settings", None)
    if hasattr(_anndata_settings, "allow_write_nullable_strings"):
        _anndata_settings.allow_write_nullable_strings = True
except ImportError:  # pragma: no cover - the scverse extra is optional
    pass
from thetaverse.core.logging import LOGGER_NAME


@pytest.fixture(autouse=True)
def reset_thetaverse_logging():
    """Give each test a clean, caplog-visible ThetaVerse logger.

    Handlers are removed and ``propagate`` is set to ``True`` for the duration
    of the test, so ``caplog`` captures ThetaVerse's log records. The previous
    state is restored afterwards.
    """
    logger = logging.getLogger(LOGGER_NAME)
    saved_handlers = list(logger.handlers)
    saved_level = logger.level
    saved_propagate = logger.propagate

    logger.handlers = []
    logger.propagate = True
    logger.setLevel(logging.DEBUG)
    try:
        yield logger
    finally:
        logger.handlers = saved_handlers
        logger.setLevel(saved_level)
        logger.propagate = saved_propagate


@pytest.fixture(autouse=True)
def reset_thetaverse_settings():
    """Restore process-wide settings after each test.

    A test that mutates ``settings`` would otherwise change the behaviour of
    every test that runs after it.
    """
    saved = (
        settings.track_provenance,
        settings._verbosity,
        settings.random_state,
        settings.figdir,
        settings.file_format_figs,
        settings.autoshow,
        settings._cache_dir,
        settings._accelerator,
        settings._gpu_device,
    )
    try:
        yield settings
    finally:
        (
            settings.track_provenance,
            settings._verbosity,
            settings.random_state,
            settings.figdir,
            settings.file_format_figs,
            settings.autoshow,
            settings._cache_dir,
            settings._accelerator,
            settings._gpu_device,
        ) = saved
