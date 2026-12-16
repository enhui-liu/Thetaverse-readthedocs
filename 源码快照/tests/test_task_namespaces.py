"""Task namespaces: physical task homes plus curated cross-layer views."""

from __future__ import annotations

import importlib
import inspect
import subprocess
import sys

import pytest

import thetaverse

TASK_NAMESPACES = (
    "taxonomy",
    "arg",
    "plasmid",
    "strain",
    "enzyme",
    "mag",
    "phylogeny",
    "network",
    "longitudinal",
    "ml",
    "integrate",
    "diversity",
    "ordination",
    "differential",
)


@pytest.mark.parametrize("task", TASK_NAMESPACES)
def test_namespace_reachable_from_thetaverse(task: str) -> None:
    """Each task section is a lazy attribute of the top-level package."""
    module = getattr(thetaverse, task)
    assert module is importlib.import_module(f"thetaverse.{task}")
    assert module.__name__ == f"thetaverse.{task}"


@pytest.mark.parametrize("task", TASK_NAMESPACES)
def test_all_names_resolve(task: str) -> None:
    """Every exported name resolves and ``__all__`` stays sorted."""
    module = importlib.import_module(f"thetaverse.{task}")
    assert module.__all__ == sorted(module.__all__)
    for name in module.__all__:
        getattr(module, name)


@pytest.mark.parametrize("task", TASK_NAMESPACES)
def test_curated_names_reexport_source_objects(task: str) -> None:
    """Curated cross-layer names resolve to the identical source-layer object."""
    module = importlib.import_module(f"thetaverse.{task}")
    re_exports: dict[str, str] = getattr(module, "_RE_EXPORTS", {})
    assert set(re_exports) <= set(module.__all__)
    for name, source_layer in re_exports.items():
        source = importlib.import_module(f"thetaverse.{source_layer}")
        assert getattr(module, name) is getattr(source, name)


@pytest.mark.parametrize("task", TASK_NAMESPACES)
def test_task_functions_are_discoverable(task: str) -> None:
    """Imported task functions must appear in completion and star imports."""
    module = importlib.import_module(f"thetaverse.{task}")
    functions = {
        name
        for name, value in vars(module).items()
        if not name.startswith("_")
        and inspect.isfunction(value)
        and value.__module__.startswith(module.__name__ + ".")
    }
    assert functions <= set(module.__all__)
    assert functions <= set(dir(module))


def test_ml_persistence_and_score_exports() -> None:
    """The ML task exposes its feature scoring and portable artifact surface."""
    expected = {
        "FEATURE_SCORE_MISSING",
        "FEATURE_SCORE_NORMALIZATIONS",
        "score_features",
        "save_classifier",
        "load_classifier",
    }
    assert expected <= set(thetaverse.ml.__all__)
    assert expected <= set(dir(thetaverse.ml))


@pytest.mark.parametrize("task", TASK_NAMESPACES)
def test_task_local_names_live_in_the_task_package(task: str) -> None:
    """Non-curated names are physically defined inside the task package."""
    module = importlib.import_module(f"thetaverse.{task}")
    re_exports: dict[str, str] = getattr(module, "_RE_EXPORTS", {})
    submodules = [
        m
        for m in sys.modules.values()
        if getattr(m, "__name__", "").startswith(f"thetaverse.{task}.")
    ]
    assert submodules, f"thetaverse.{task} imports no submodules"
    for name in module.__all__:
        if name in re_exports:
            continue
        value = getattr(module, name)
        if inspect.ismodule(value):
            continue  # pl submodules are intentionally re-exported as modules
        owner = getattr(value, "__module__", None)
        if owner is not None:
            assert owner == f"thetaverse.{task}" or owner.startswith(f"thetaverse.{task}."), (
                f"{task}.{name} is defined in {owner}, not thetaverse.{task}"
            )
        else:
            # Data constants carry no __module__; require a home submodule.
            assert any(name in vars(m) for m in submodules), (
                f"{task}.{name} is not defined in any thetaverse.{task} submodule"
            )


def test_import_thetaverse_does_not_import_task_namespaces() -> None:
    """`import thetaverse` stays light: no task sections, no matplotlib."""
    code = (
        "import sys, thetaverse; "
        f"tasks = {TASK_NAMESPACES!r}; "
        "eager = [m for m in sys.modules "
        "if len(m.split('.')) > 1 and m.split('.')[1] in tasks]; "
        "assert not eager, eager; "
        "assert 'matplotlib' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_importing_tasks_keeps_optional_backends_lazy() -> None:
    """Discovering the task API must not require plotting or model extras."""
    code = (
        "import importlib, sys; "
        f"tasks = {TASK_NAMESPACES!r}; "
        "[importlib.import_module('thetaverse.' + task) for task in tasks]; "
        "optional = ('matplotlib', 'seaborn', 'plotly', 'sklearn', 'skbio', "
        "'statsmodels', 'ete3'); "
        "eager = [name for name in optional if name in sys.modules]; "
        "assert not eager, eager"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
