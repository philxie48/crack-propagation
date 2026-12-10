"""Tests for fe_core.py and meshes.py.  Run: python -m pytest tests  (or python tests/test_fe_core.py)"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import fe_core  # noqa: E402
import meshes  # noqa: E402
from phase_field_staggered import Material  # noqa: E402


def distorted_mesh(n=8, seed=1):
    nodes, tris = meshes.tensor_grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
    rng = np.random.default_rng(seed)
    interior = np.all((nodes > 1e-12) & (nodes < 1 - 1e-12), axis=1)
    nodes = nodes.copy()
    nodes[interior] += rng.uniform(-0.3, 0.3, (interior.sum(), 2)) / n
    return nodes, tris


def test_gradients_reproduce_linear_field():
    nodes, tris = distorted_mesh()
    grads, area = fe_core.p1_gradients(nodes, tris)
    f = 0.3 + 1.7 * nodes[:, 0] - 0.4 * nodes[:, 1]
    g = np.einsum("eai,ea->ei", grads, f[tris])
    np.testing.assert_allclose(g, np.tile([1.7, -0.4], (len(tris), 1)), atol=1e-12)
    np.testing.assert_allclose(area.sum(), 1.0, rtol=1e-12)
    # partition of unity: gradients sum to zero on each element
    np.testing.assert_allclose(grads.sum(axis=1), 0.0, atol=1e-10)


def test_strain_matrix():
    nodes, tris = distorted_mesh()
    grads, _ = fe_core.p1_gradients(nodes, tris)
    B = fe_core.strain_displacement(grads)
    A = np.array([[0.2, -0.7], [0.5, 0.1]])                  # u = A x
    u = (nodes @ A.T).ravel()
    eps = np.einsum("eij,ej->ei", B, u[fe_core.vector_dofs(tris)])
    np.testing.assert_allclose(eps, np.tile([0.2, 0.1, -0.2], (len(tris), 1)), atol=1e-12)


def stiffness(nodes, tris, D):
    grads, area = fe_core.p1_gradients(nodes, tris)
    B = fe_core.strain_displacement(grads)
    Ke = area[:, None, None] * np.einsum("eki,kl,elj->eij", B, D, B)
    return fe_core.Assembler(fe_core.vector_dofs(tris), 2 * len(nodes)).matrix(Ke)


def test_rigid_body_modes_in_nullspace():
    nodes, tris = distorted_mesh()
    K = stiffness(nodes, tris, Material(E=1.0, nu=0.3).D())
    tx = np.tile([1.0, 0.0], len(nodes))
    ty = np.tile([0.0, 1.0], len(nodes))
    rot = np.column_stack([-nodes[:, 1], nodes[:, 0]]).ravel()
    for mode in (tx, ty, rot):
        assert np.abs(K @ mode).max() < 1e-12
    assert abs(K - K.T).max() < 1e-12


def test_displacement_patch_test():
    """Linear displacement imposed on the boundary is reproduced exactly inside."""
    nodes, tris = distorted_mesh()
    K = stiffness(nodes, tris, Material(E=1.0, nu=0.3).D())
    bnd = np.unique(fe_core.boundary_edges(tris))
    fixed = np.concatenate([2 * bnd, 2 * bnd + 1])
    A = np.array([[1e-3, 2e-3], [-5e-4, 3e-3]])
    exact = (nodes @ A.T).ravel()
    u, r = fe_core.solve_dirichlet(K, np.zeros(2 * len(nodes)), fixed, exact[fixed])
    np.testing.assert_allclose(u, exact, atol=1e-14)
    free = np.setdiff1d(np.arange(2 * len(nodes)), fixed)
    assert np.abs(r[free]).max() < 1e-12


def test_integral_of_square_and_mass():
    nodes, tris = distorted_mesh()
    _, area = fe_core.p1_gradients(nodes, tris)
    v = np.sin(3 * nodes[:, 0]) + nodes[:, 1]
    ve = v[tris]
    # edge-midpoint rule is exact for quadratics
    mid = 0.5 * (ve[:, [0, 1, 2]] + ve[:, [1, 2, 0]])
    np.testing.assert_allclose(fe_core.integral_of_square(ve, area),
                               area * (mid ** 2).mean(axis=1), rtol=1e-12)
    M = fe_core.Assembler(tris, len(nodes)).matrix((area / 12)[:, None, None] * fe_core.M_REF)
    np.testing.assert_allclose(np.ones(len(nodes)) @ M @ np.ones(len(nodes)), 1.0, rtol=1e-12)


def test_sent_mesh_has_open_slit():
    nodes, tris = meshes.sent_mesh(L=1.0, crack_length=0.5, h_fine=0.05, band=0.1, h_coarse=0.1)
    _, area = fe_core.p1_gradients(nodes, tris)
    np.testing.assert_allclose(area.sum(), 1.0, rtol=1e-12)
    edges = fe_core.boundary_edges(tris)
    mid = nodes[edges].mean(axis=1)
    on_slit = (np.abs(mid[:, 1] - 0.5) < 1e-12) & (mid[:, 0] < 0.5)
    # each slit segment appears twice (upper and lower face) in the boundary
    assert on_slit.sum() == 2 * round(0.5 / 0.05)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
