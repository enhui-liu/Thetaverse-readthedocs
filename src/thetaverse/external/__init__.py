"""Adapters for external tools: CLI runners **and** Python package bridges.

Two integration styles live here:

1. **CLI runners** (:class:`ToolRunner`) — argv lists, no shell, for binaries
   on ``PATH`` (Bakta, CheckM2, MetaPhlAn, …).
2. **Python ecosystem bridges** (:class:`PythonPackageBridge`) — in-process
   imports of Cython/Rust wheels such as **pyrodigal**, **pyhmmer**,
   **pyskani** (no separate system binary required).

Examples
--------
>>> from thetaverse.external import BaktaRunner, get_bridge, available_tools
>>> BaktaRunner().is_available()                # doctest: +SKIP
False
>>> get_bridge("pyrodigal", dry_run=True).describe()  # doctest: +SKIP
{'package': 'pyrodigal', ...}
"""

from __future__ import annotations

from ._arg import (
    ARG_RUNNERS,
    AbricateRunner,
    AmrFinderPlusRunner,
    ArgNormRunner,
    DeepArgRunner,
    FargeneRunner,
    HamronizeRunner,
)
from ._assembly import (
    ASSEMBLY_RUNNERS,
    Bowtie2Runner,
    CheckmRunner,
    MaxbinRunner,
    MegahitRunner,
    MetabatRunner,
    SamtoolsRunner,
    SpadesRunner,
)
from ._callers import (
    CALLER_RUNNERS,
    ProdigalRunner,
    ProkkaRunner,
    PyrodigalRunner,
)
from ._download import fetch_reference
from ._expression import (
    EXPRESSION_RUNNERS,
    IqtreeRunner,
    SalmonRunner,
)
from ._functional import (
    FUNCTIONAL_RUNNERS,
    GenomadRunner,
    HumannRunner,
    KofamScanRunner,
    MmseqsRunner,
)
from ._mags import (
    MAG_RUNNERS,
    BuscoRunner,
    Checkm2Runner,
    CovermRunner,
    DrepRunner,
    GuncRunner,
    QuastRunner,
    SkaniRunner,
)
from ._preprocess import (
    PREPROCESS_RUNNERS,
    FastpRunner,
    SortmernaRunner,
)
from ._pyeco import (
    PYECO_BRIDGES,
    BridgeResult,
    DicedBridge,
    GbioBridge,
    PyaragornBridge,
    PyfamsaBridge,
    PyfastaniBridge,
    PyhmmerBridge,
    PyinfernalBridge,
    PyorthoaniBridge,
    PyrodigalBridge,
    PyrodigalGvBridge,
    PyskaniBridge,
    PysylphBridge,
    PythonPackageBridge,
    PytrimalBridge,
    available_packages,
    get_bridge,
    list_bridges,
)
from ._runner import EXTERNAL_RUN_MANIFEST_SCHEMA, CommandResult, ToolRunner, which
from ._sra import SRA_RUNNERS, FasterqDumpRunner, SraPrefetchRunner
from ._strain import (
    STRAIN_RUNNERS,
    InStrainRunner,
    MetaPhlAnRunner,
    StrainScanRunner,
)
from ._tools import (
    RUNNERS as _ANNOTATION_RUNNERS,
)
from ._tools import (
    BaktaRunner,
    BlastpRunner,
    DbcanRunner,
    DiamondRunner,
    EmapperRunner,
    GtdbtkRunner,
    HmmsearchRunner,
    MakeBlastDbRunner,
    PlasmidFinderRunner,
    RgiRunner,
)
from ._verify import (
    SmokeSpec,
    VerificationResult,
    verification_matrix,
    verify_bridge,
    verify_runner,
)

#: Every adapter ThetaVerse ships, keyed by the name used in the registry and in
#: configuration. Families: annotation, assembly/binning, gene calling, ARG,
#: functional annotation, strain profiling, and MAG downstream analysis.
#: Third parties may call :func:`register_runner` to add entries at runtime.
RUNNERS: dict[str, type[ToolRunner]] = {
    **_ANNOTATION_RUNNERS,
    **ASSEMBLY_RUNNERS,
    **CALLER_RUNNERS,
    **ARG_RUNNERS,
    **FUNCTIONAL_RUNNERS,
    **STRAIN_RUNNERS,
    **MAG_RUNNERS,
    **EXPRESSION_RUNNERS,
    **PREPROCESS_RUNNERS,
    **SRA_RUNNERS,
}

_PLUGINS_LOADED = False


def _ensure_runner_plugins() -> None:
    global _PLUGINS_LOADED
    if _PLUGINS_LOADED:
        return
    _PLUGINS_LOADED = True
    try:
        from ..core.plugins import RUNNER_GROUP, load_entry_points

        load_entry_points(RUNNER_GROUP)
    except Exception:  # pragma: no cover
        pass


def register_runner(
    name: str,
    runner_class: type[ToolRunner],
    *,
    overwrite: bool = False,
) -> type[ToolRunner]:
    """Register a :class:`ToolRunner` subclass under ``name``.

    Parameters
    ----------
    name
        Key used by :func:`get_runner` and the capability catalog.
    runner_class
        Concrete :class:`ToolRunner` subclass.
    overwrite
        Replace an existing registration when true.
    """
    if name in RUNNERS and not overwrite:
        raise KeyError(f"runner {name!r} is already registered. Pass overwrite=True to replace.")
    RUNNERS[name] = runner_class
    return runner_class


__all__ = [
    "fetch_reference",
    # execution layer
    "ToolRunner",
    "CommandResult",
    "EXTERNAL_RUN_MANIFEST_SCHEMA",
    "which",
    # annotation adapters
    "BaktaRunner",
    "RgiRunner",
    "DbcanRunner",
    "EmapperRunner",
    "GtdbtkRunner",
    "PlasmidFinderRunner",
    "DiamondRunner",
    "BlastpRunner",
    "MakeBlastDbRunner",
    "HmmsearchRunner",
    # assembly, binning and MAG quality adapters
    "MegahitRunner",
    "SpadesRunner",
    "Bowtie2Runner",
    "SamtoolsRunner",
    "MetabatRunner",
    "MaxbinRunner",
    "CheckmRunner",
    # gene and ORF callers
    "PyrodigalRunner",
    "ProdigalRunner",
    "ProkkaRunner",
    # ARG detection and harmonization
    "AbricateRunner",
    "AmrFinderPlusRunner",
    "DeepArgRunner",
    "FargeneRunner",
    "HamronizeRunner",
    "ArgNormRunner",
    # functional profiling, KEGG, mobile elements and clustering
    "HumannRunner",
    "KofamScanRunner",
    "GenomadRunner",
    "MmseqsRunner",
    # strain-level profiling
    "InStrainRunner",
    "StrainScanRunner",
    "MetaPhlAnRunner",
    # MAG downstream (quality, derep, coverage, ANI)
    "Checkm2Runner",
    "DrepRunner",
    "CovermRunner",
    "QuastRunner",
    "BuscoRunner",
    "GuncRunner",
    "SkaniRunner",
    # expression / phylogeny
    "SalmonRunner",
    "IqtreeRunner",
    # read QC / rRNA
    "FastpRunner",
    "SortmernaRunner",
    "SraPrefetchRunner",
    "FasterqDumpRunner",
    # Python package ecosystem (Pyrodigal family; in-process)
    "PythonPackageBridge",
    "BridgeResult",
    "PyrodigalBridge",
    "PyrodigalGvBridge",
    "PyhmmerBridge",
    "PyinfernalBridge",
    "PyskaniBridge",
    "PyfastaniBridge",
    "PysylphBridge",
    "PyorthoaniBridge",
    "PyfamsaBridge",
    "PytrimalBridge",
    "PyaragornBridge",
    "DicedBridge",
    "GbioBridge",
    "PYECO_BRIDGES",
    "get_bridge",
    "available_packages",
    "list_bridges",
    # registries
    "ASSEMBLY_RUNNERS",
    "CALLER_RUNNERS",
    "ARG_RUNNERS",
    "FUNCTIONAL_RUNNERS",
    "STRAIN_RUNNERS",
    "MAG_RUNNERS",
    "EXPRESSION_RUNNERS",
    "PREPROCESS_RUNNERS",
    "SRA_RUNNERS",
    "RUNNERS",
    # helpers
    "register_runner",
    "get_runner",
    "available_tools",
    # real-environment verification
    "SmokeSpec",
    "VerificationResult",
    "verify_runner",
    "verify_bridge",
    "verification_matrix",
]


def get_runner(name: str, **kwargs) -> ToolRunner:
    """Instantiate the adapter registered under ``name``.

    Parameters
    ----------
    name
        Key from :data:`RUNNERS`, e.g. ``"bakta"``.
    **kwargs
        Passed to the runner's constructor (``executable``, ``dry_run``,
        ``resume``, ``log_dir``, ``env``).

    Raises
    ------
    KeyError
        If ``name`` is not a known tool.
    """
    _ensure_runner_plugins()
    if name not in RUNNERS:
        raise KeyError(f"Unknown tool {name!r}. Known tools: {sorted(RUNNERS)}")
    return RUNNERS[name](**kwargs)


def available_tools() -> dict[str, bool]:
    """Return which external tools are installed and on ``PATH``.

    Returns
    -------
    dict
        Tool name to availability. Nothing is executed; this only checks that
        an executable can be located.
    """
    _ensure_runner_plugins()
    return {name: runner_class().is_available() for name, runner_class in sorted(RUNNERS.items())}
