"""Patch test for the P1 triangle shape-function gradients used by every solver.

A linear field f(x, y) = a + b*x + c*y must have the exact gradient (b, c) on every
element, whatever its shape. Run with:  python -m pytest tests  (or: python tests/test_shape_functions.py)
"""
import importlib
import importlib.util
import pathlib
import sys
import types

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# compute_B_matrices does not need meshio; stub it so the electric solver can be imported without it
if importlib.util.find_spec("meshio") is None:
    sys.modules["meshio"] = types.ModuleType("meshio")

SOLVERS = [
    ("fem_crack_simulation_updated", "FEMCrackSimulationUpdated"),
    ("fem_crack_simulation_newton_raphson", "FEMCrackSimulationNewtonRaphson"),
    ("electric_mechanical", "FEMElectricCrackSimulation"),
]


def random_triangles(n=200, seed=0):
    rng = np.random.default_rng(seed)
    tris = rng.uniform(-1.0, 1.0, size=(n, 3, 2))
    area2 = ((tris[:, 1, 0] - tris[:, 0, 0]) * (tris[:, 2, 1] - tris[:, 0, 1])
             - (tris[:, 2, 0] - tris[:, 0, 0]) * (tris[:, 1, 1] - tris[:, 0, 1]))
    return tris[np.abs(area2) > 1e-2]  # drop near-degenerate triangles


def check_solver(module_name, class_name):
    try:
        module = importlib.import_module(module_name)
    except ImportError as exc:  # e.g. meshio not installed
        print(f"SKIP {module_name}: {exc}")
        return
    compute = getattr(module, class_name).compute_B_matrices
    a, b, c = 0.3, 1.7, -0.4
    for tri in random_triangles():
        f = a + b * tri[:, 0] + c * tri[:, 1]
        B_u, B_grad, det_J = compute(None, tri)  # method does not use self
        np.testing.assert_allclose(B_grad @ f, [b, c], atol=1e-10)
        # displacement u = (f, 0): strain (eps_xx, eps_yy, gamma_xy) = (b, 0, c)
        u = np.zeros(6)
        u[0::2] = f
        np.testing.assert_allclose(B_u @ u, [b, 0.0, c], atol=1e-10)
    print(f"PASS {module_name}")


def test_updated():
    check_solver(*SOLVERS[0])


def test_newton_raphson():
    check_solver(*SOLVERS[1])


def test_electric():
    check_solver(*SOLVERS[2])


if __name__ == "__main__":
    for solver in SOLVERS:
        check_solver(*solver)
