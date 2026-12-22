"""Runtime settings and reference-database discovery.

Reference databases are large and separately licensed, so they are never
bundled into the wheel. Instead each database is declared here with the
environment variable that locates it and an ordered list of fallback
directories, and resolved on demand by :func:`resolve_database`.

Resolution order for a database, first hit wins:

1. an explicit path passed by the caller;
2. an override registered via ``settings.set_database(name, path)``;
3. the database's environment variable (e.g. ``$GTDBTK_DATA_PATH``);
4. ``$THETAVERSE_DB_DIR/<name>``.

Analysis settings cover verbosity, RNG seed, figure directory, and whether
provenance is recorded.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

from .exceptions import DatabaseNotFoundError

__all__ = ["DatabaseSpec", "DATABASES", "Settings", "settings", "resolve_database"]

#: Environment variable holding a directory that contains per-database subdirectories.
DB_ROOT_ENV = "THETAVERSE_DB_DIR"

#: Environment variable holding the ThetaVerse cache/work directory.
CACHE_ENV = "THETAVERSE_CACHE_DIR"


@dataclass(frozen=True)
class DatabaseSpec:
    """Declares how one reference database is located and recognised.

    Attributes
    ----------
    name
        Canonical short name, also the subdirectory name under
        ``$THETAVERSE_DB_DIR``.
    env_var
        Environment variable consulted for an explicit location. These match
        the variables the underlying tools themselves use, so an environment
        already configured for Bakta or GTDB-Tk works unchanged.
    description
        Human-readable description used in error messages.
    marker_files
        Files or glob patterns expected inside a valid database directory. Used
        by :meth:`is_valid` to reject a path that exists but is not the
        database. An empty tuple means "any existing directory counts".
    allow_file
        Accept one file as the database location. Marker patterns are matched
        against its filename. This is needed for tools such as GUNC whose
        reference database is one DIAMOND ``.dmnd`` file.
    """

    name: str
    env_var: str
    description: str
    marker_files: tuple[str, ...] = ()
    allow_file: bool = False

    def is_valid(self, path: Path) -> bool:
        """Return whether ``path`` looks like a populated copy of this database."""
        if path.is_file():
            return self.allow_file and (
                not self.marker_files or any(path.match(pattern) for pattern in self.marker_files)
            )
        if not path.is_dir():
            return False
        if not self.marker_files:
            return True
        return any(any(path.glob(pattern)) for pattern in self.marker_files)


#: Every reference database ThetaVerse knows how to locate.
DATABASES: dict[str, DatabaseSpec] = {
    spec.name: spec
    for spec in (
        DatabaseSpec(
            name="bakta",
            env_var="BAKTA_DB",
            description="Bakta annotation database",
            marker_files=("version.json", "bakta.db"),
        ),
        DatabaseSpec(
            name="card",
            env_var="CARD_DB",
            description="CARD reference data for RGI",
            marker_files=("card.json", "*.json"),
        ),
        DatabaseSpec(
            name="dbcan",
            env_var="DBCAN_DB_DIR",
            description="dbCAN CAZyme database (CAZy.dmnd, dbCAN_sub.hmm, dbCAN.txt)",
            marker_files=("CAZy.dmnd", "dbCAN*.hmm", "dbCAN.txt"),
        ),
        DatabaseSpec(
            name="eggnog",
            env_var="EGGNOG_DATA_DIR",
            description="eggNOG-mapper data directory",
            marker_files=("eggnog.db", "eggnog_proteins.dmnd"),
        ),
        DatabaseSpec(
            name="gtdbtk",
            env_var="GTDBTK_DATA_PATH",
            description="GTDB-Tk reference data",
            marker_files=("taxonomy", "fastani", "markers", "*.tree"),
        ),
        DatabaseSpec(
            name="plasmidfinder",
            env_var="PLASMIDFINDER_DB",
            description="PlasmidFinder replicon database",
            marker_files=("*.fsa", "config"),
        ),
        DatabaseSpec(
            name="vfdb",
            env_var="VFDB_DIR",
            description="VFDB virulence factor FASTA directory",
            marker_files=("*.fas", "*.fasta", "*.faa"),
        ),
        DatabaseSpec(
            name="kofam",
            env_var="KOFAM_DB",
            description="KofamScan profiles and KO list (profiles/, ko_list)",
            marker_files=("ko_list", "profiles"),
        ),
        DatabaseSpec(
            name="amrfinderplus",
            env_var="AMRFINDERPLUS_DB",
            description="NCBI AMRFinderPlus database",
            marker_files=("AMR.LIB", "AMRProt*", "version.txt"),
        ),
        DatabaseSpec(
            name="deeparg",
            env_var="DEEPARG_DB",
            description="DeepARG model and reference data",
            marker_files=("database", "model", "*.pkl"),
        ),
        DatabaseSpec(
            name="genomad",
            env_var="GENOMAD_DB",
            description="geNomad mobile genetic element database",
            marker_files=("genomad_db*", "*.hmm", "names.dmp"),
        ),
        DatabaseSpec(
            name="abricate",
            env_var="ABRICATE_DB",
            description="ABRicate database directory (--datadir)",
            marker_files=("*/sequences", "ncbi", "card"),
        ),
        DatabaseSpec(
            name="checkm2",
            env_var="CHECKM2DB",
            description="CheckM2 DIAMOND database directory",
            marker_files=("uniref100.KO.1.dmnd", "*.dmnd"),
            allow_file=True,
        ),
        DatabaseSpec(
            name="busco",
            env_var="BUSCO_DB",
            description="BUSCO lineage dataset directory or name",
            marker_files=("hmms", "info", "links_to_ODB*"),
        ),
        DatabaseSpec(
            name="gunc",
            env_var="GUNC_DB",
            description="GUNC diamond database file or directory",
            marker_files=("*.dmnd", "gunc_db*.dmnd"),
            allow_file=True,
        ),
    )
}


@dataclass
class Settings:
    """Mutable, process-wide ThetaVerse settings.

    Access the shared instance as ``thetaverse.settings``.

    Examples
    --------
    >>> import thetaverse as tv
    >>> tv.settings.set_database("gtdbtk", "/data/gtdb/release220")   # doctest: +SKIP
    >>> tv.settings.n_jobs = 8                                        # doctest: +SKIP
    """

    #: Explicit per-database overrides, highest precedence after a call argument.
    database_overrides: dict[str, Path] = field(default_factory=dict)

    #: Default worker/thread count handed to external tools.
    n_jobs: int = 1

    #: When true, runners log the command they would run and do not execute it.
    dry_run: bool = False

    #: When true, runners skip a step whose expected outputs already exist.
    resume: bool = False

    #: Whether analysis functions record provenance entries on their results.
    track_provenance: bool = True

    #: Verbosity: 0=error, 1=warning, 2=info, 3=debug.
    _verbosity: int = 1

    #: Default RNG seed for stochastic analysis (None = non-deterministic).
    random_state: int | None = 0

    #: Default directory for saved figures (``pl`` helpers may honour this).
    figdir: Path = field(default_factory=lambda: Path())

    #: Default figure file extension without a leading dot (e.g. ``"png"``).
    file_format_figs: str = "png"

    #: When true, plotting helpers may call ``matplotlib.pyplot.show()``.
    autoshow: bool = False

    #: Array accelerator: ``"cpu"`` (default) or ``"gpu"`` after ``gpu_init``.
    _accelerator: str = "cpu"

    #: CUDA device index recorded by :meth:`gpu_init`.
    _gpu_device: int = 0

    _cache_dir: Path | None = None

    # -- analysis UX ---------------------------------------------------------

    @property
    def verbosity(self) -> int:
        """Logging verbosity: 0=error, 1=warning, 2=info, 3=debug."""
        return self._verbosity

    @verbosity.setter
    def verbosity(self, value: int) -> None:
        level = int(value)
        if level < 0 or level > 3:
            raise ValueError(f"verbosity must be 0..3, got {value!r}")
        self._verbosity = level
        from .logging import apply_verbosity

        apply_verbosity(level)

    @property
    def accelerator(self) -> str:
        """``\"cpu\"`` or ``\"gpu\"``. GPU mode is opt-in via :meth:`gpu_init`."""
        return self._accelerator

    @accelerator.setter
    def accelerator(self, value: str) -> None:
        name = str(value).strip().lower()
        if name == "cpu":
            self.cpu_init()
            return
        if name == "gpu":
            self.gpu_init()
            return
        raise ValueError("accelerator must be 'cpu' or 'gpu'")

    @property
    def gpu_device(self) -> int:
        """CUDA device index used after a successful :meth:`gpu_init`."""
        return self._gpu_device

    def gpu_init(
        self,
        *,
        devices: int = 0,
        managed_memory: bool = False,
        pool_allocator: bool = False,
    ) -> dict[str, object]:
        """Opt into optional CuPy kernels.

        Default analysis stays on NumPy/SciPy. This call fail-closes if CuPy
        (or a requested RMM pool) is missing or the CUDA device is unusable.
        ``thetaverse[full]`` does not install CUDA wheels.

        Parameters
        ----------
        devices
            CUDA device index.
        managed_memory, pool_allocator
            Forwarded to RMM when requested. RMM is optional and only required
            when either flag is true.
        """
        from .._accel._gpu import activate, info

        payload = activate(
            devices=devices,
            managed_memory=managed_memory,
            pool_allocator=pool_allocator,
        )
        self._accelerator = "gpu"
        self._gpu_device = int(payload["device"])
        return info()

    def cpu_init(self) -> str:
        """Return to the default NumPy / Cython CPU kernels."""
        self._accelerator = "cpu"
        return self._accelerator

    def gpu_info(self) -> dict[str, object]:
        """Report accelerator mode and optional CuPy / cuML availability."""
        from .._accel._gpu import info

        return info()

    def set_figure_params(
        self,
        *,
        dpi: int | None = None,
        figsize: tuple[float, float] | None = None,
        fontsize: float | None = None,
        figdir: str | os.PathLike[str] | None = None,
        format: str | None = None,
        autoshow: bool | None = None,
    ) -> None:
        """Set common figure defaults.

        Only paths and autoshow are stored on :class:`Settings`. DPI / size /
        font are applied to matplotlib rcParams when matplotlib is installed.
        """
        if figdir is not None:
            self.figdir = Path(figdir).expanduser()
        if format is not None:
            self.file_format_figs = format.lstrip(".")
        if autoshow is not None:
            self.autoshow = bool(autoshow)
        if dpi is None and figsize is None and fontsize is None:
            return
        try:
            import matplotlib as mpl
        except ImportError:  # pragma: no cover - optional
            return
        if dpi is not None:
            mpl.rcParams["figure.dpi"] = dpi
            mpl.rcParams["savefig.dpi"] = dpi
        if figsize is not None:
            mpl.rcParams["figure.figsize"] = list(figsize)
        if fontsize is not None:
            mpl.rcParams["font.size"] = fontsize

    # -- databases -----------------------------------------------------------

    def set_database(self, name: str, path: str | os.PathLike[str]) -> Path:
        """Register an explicit location for a reference database.

        Raises
        ------
        KeyError
            If ``name`` is not a known database.
        """
        if name not in DATABASES:
            raise KeyError(f"Unknown database {name!r}. Known: {sorted(DATABASES)}")
        resolved = Path(path).expanduser().resolve()
        self.database_overrides[name] = resolved
        return resolved

    def database_candidates(self, name: str) -> list[Path]:
        """Return every database path that would be tried for ``name``, in order."""
        spec = DATABASES[name]
        candidates: list[Path] = []

        override = self.database_overrides.get(name)
        if override is not None:
            candidates.append(override)

        from_env = os.environ.get(spec.env_var)
        if from_env:
            candidates.append(Path(from_env).expanduser())

        root = os.environ.get(DB_ROOT_ENV)
        if root:
            candidates.append(Path(root).expanduser() / name)

        # De-duplicate while preserving order.
        seen: set[Path] = set()
        unique: list[Path] = []
        for path in candidates:
            if path not in seen:
                seen.add(path)
                unique.append(path)
        return unique

    # -- cache ---------------------------------------------------------------

    @property
    def cache_dir(self) -> Path:
        """Directory for intermediate work products, created on first access."""
        if self._cache_dir is None:
            env = os.environ.get(CACHE_ENV)
            base = Path(env).expanduser() if env else Path.home() / ".cache" / "thetaverse"
            self._cache_dir = base
        self._cache_dir.mkdir(parents=True, exist_ok=True)
        return self._cache_dir

    @cache_dir.setter
    def cache_dir(self, value: str | os.PathLike[str]) -> None:
        self._cache_dir = Path(value).expanduser()


#: Shared settings instance. Prefer ``thetaverse.settings`` in user code.
settings = Settings()


def resolve_database(
    name: str,
    path: str | os.PathLike[str] | None = None,
    *,
    required: bool = True,
    validate: bool = True,
) -> Path | None:
    """Locate a reference database directory or supported single-file database.

    Parameters
    ----------
    name
        Database key, e.g. ``"gtdbtk"``. See :data:`DATABASES`.
    path
        Explicit location supplied by the caller. Takes precedence over every
        other source, and is returned even if it fails validation when
        ``validate`` is false.
    required
        When true (default) raise if nothing was found; when false return
        ``None`` instead.
    validate
        Require candidates to contain the database's marker files. Set to
        false to accept any existing directory.

    Returns
    -------
    Path or None
        The resolved database path.

    Raises
    ------
    KeyError
        If ``name`` is not a known database.
    DatabaseNotFoundError
        If nothing was found and ``required`` is true.
    """
    if name not in DATABASES:
        raise KeyError(f"Unknown database {name!r}. Known: {sorted(DATABASES)}")
    spec = DATABASES[name]

    if path is not None:
        explicit = Path(path).expanduser()
        if explicit.exists() and (not validate or spec.is_valid(explicit)):
            return explicit.resolve()
        if not required:
            return None
        raise DatabaseNotFoundError(
            spec.description, env_var=spec.env_var, searched=[str(explicit)]
        )

    candidates = settings.database_candidates(name)
    for candidate in candidates:
        if candidate.exists() and (not validate or spec.is_valid(candidate)):
            return candidate.resolve()

    if not required:
        return None
    raise DatabaseNotFoundError(
        spec.description, env_var=spec.env_var, searched=[str(c) for c in candidates]
    )
