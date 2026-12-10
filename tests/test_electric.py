"""Tests for electric_conduction.py.  Run: python -m pytest tests  (or python tests/test_electric.py)"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import fe_core  # noqa: E402
import meshes  # noqa: E402
from electric_conduction import ElectricConduction, default_conduction  # noqa: E402


def test_uniform_current_strip():
    """Current j0 in through x = 0, grounded at x = L: V = j0 (L - x) / sigma0 exactly."""
    nodes, tris = meshes.tensor_grid(np.linspace(0, 2.0, 11), np.linspace(0, 1.0, 6))
    edges = fe_core.boundary_edges(tris)
    left = edges[np.all(nodes[edges, 0] < 1e-12, axis=1)]
    ground = np.flatnonzero(nodes[:, 0] > 2.0 - 1e-12)
    el = ElectricConduction(nodes, tris, sigma0=4.0, h_res=0.0, j0=3.0,
                            inflow_edges=left, outflow_edges=np.zeros((0, 2), np.int64),
                            ground_nodes=ground)
    out = el.solve(np.zeros(len(nodes)))
    np.testing.assert_allclose(out["V"], 3.0 * (2.0 - nodes[:, 0]) / 4.0, atol=1e-12)
    np.testing.assert_allclose(out["j"], np.tile([3.0, 0.0], (len(tris), 1)), atol=1e-12)
    # Joule power = I^2 R per unit thickness: I = j0*H = 3, R = L/(sigma*H) = 0.5
    np.testing.assert_allclose(out["joule_power"], 3.0 ** 2 * 0.5, rtol=1e-12)


def test_crack_blocks_current_and_charge_is_conserved():
    nodes, tris = meshes.sent_mesh(L=1e-3, crack_length=0.5e-3, h_fine=0.05e-3, band=0.1e-3,
                                   h_coarse=0.1e-3)
    el = default_conduction(nodes, tris)
    intact = el.solve(np.zeros(len(nodes)))
    # current in = current out, so the ground carries (almost) nothing
    assert abs(intact["ground_current"]) < 1e-9 * el.current_in
    # extend the crack with phi = 1 along y = L/2 up to x = 0.8 mm: the path gets longer
    phi = np.where((np.abs(nodes[:, 1] - 0.5e-3) < 1e-9) & (nodes[:, 0] < 0.8e-3), 1.0, 0.0)
    cracked = el.solve(phi)
    assert cracked["dV"] > 1.2 * intact["dV"]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
