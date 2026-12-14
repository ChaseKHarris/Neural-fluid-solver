"""Check benchmark entry points and their direct public-library usage."""
import ast
from pathlib import Path
import runpy
import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"


@pytest.mark.parametrize("path", sorted(BENCHMARKS.rglob("run.py")))
def test_entry_point_imports_without_running(path: Path) -> None:
    """No benchmark runner depends on a benchmark orchestration package."""
    tree = ast.parse(path.read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            assert not (node.module or "").startswith("numericalResearch.benchmarks")
    runpy.run_path(str(path))


@pytest.mark.parametrize("mode", ["laminar", "sst"])
def test_primary_step_runner(mode: str, tmp_path: Path) -> None:
    """Exercise geometry, mesh, solver, field export and plots for one timestep."""
    namespace = runpy.run_path(str(BENCHMARKS / "003_stepped_annulus" / "run.py"))
    result = namespace["run"](2, 8, mode, .02, .02, tmp_path, console=False)
    assert result["history"][-1]["t"] == pytest.approx(.02)
    assert result["quality"]["minDet"] > 0
    assert result["maxRelativeLinearResidual"] <= 1e-9
    assert np.isfinite(result["history"][-1]["wallMean"])
    assert len(list(tmp_path.glob("*.npz"))) == 1
    assert len(list(tmp_path.glob("*.json"))) == 1
    assert len(list(tmp_path.glob("*.svg"))) == 6


@pytest.mark.parametrize("backend, dimension", [("graded", 2), ("graded", 3), ("periodic", 3)])
def test_additional_step_backends(backend: str, dimension: int, tmp_path: Path) -> None:
    """Use the same primary run file for all supported projected discretizations."""
    namespace = runpy.run_path(str(BENCHMARKS / "003_stepped_annulus" / "run.py"))
    result = namespace["run"](
        0, 12, "laminar", .02, .02, tmp_path,
        backend=backend, dimension=dimension, console=False,
    )
    assert result["cells"] > 0
    assert result["history"][-1]["t"] == pytest.approx(.02)
    assert np.isfinite(result["history"][-1]["wallMean"])
    assert len(list(tmp_path.glob("*.npz"))) == 1
