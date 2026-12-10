"""Tests for the staggered phase-field solver.  Run: python -m pytest tests  (or python tests/test_phase_field.py)"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import fe_core  # noqa: E402
import meshes  # noqa: E402
from phase_field_staggered import Material, StaggeredPhaseField, energy_split, square_bcs  # noqa: E402


def test_energy_split_sums_to_total():
    rng = np.random.default_rng(0)
    eps = rng.normal(size=(500, 3)) * 1e-3
    lam, mu = 2.0, 1.5
    full, zero = energy_split(eps, lam, mu, "none")
    assert np.all(zero == 0)
    for split in ("amor", "spectral"):
        plus, minus = energy_split(eps, lam, mu, split)
        np.testing.assert_allclose(plus + minus, full, rtol=1e-12)
        assert plus.min() >= 0 and minus.min() >= 0
    # in-plane biaxial compression eps = (-a, -a, 0), eps_zz = 0:
    # Amor keeps only the deviatoric part (dev = a*(-1/3, -1/3, 2/3) -> |dev|^2 = 2a^2/3),
    # spectral keeps nothing
    a = 1e-3
    comp = np.array([[-a, -a, 0.0]])
    np.testing.assert_allclose(energy_split(comp, lam, mu, "amor")[0][0], mu * 2 * a ** 2 / 3, rtol=1e-12)
    assert energy_split(comp, lam, mu, "spectral")[0][0] == 0.0


def bar_setup(nu=0.0, k=0.0):
    """Unit square, uniaxial tension: bottom u_y = 0, top u_y = delta, one node u_x = 0."""
    nodes, tris = meshes.tensor_grid(np.linspace(0, 1, 7), np.linspace(0, 1, 7))
    mat = Material(E=1.0, nu=nu, Gc=1.0, l0=0.1, k=k)
    s = StaggeredPhaseField(nodes, tris, mat, split="amor")
    bottom = np.flatnonzero(nodes[:, 1] < 1e-12)
    top = np.flatnonzero(nodes[:, 1] > 1 - 1e-12)
    fixed = np.concatenate([2 * bottom + 1, 2 * top + 1, [0]])
    unit = np.concatenate([np.zeros(bottom.size), np.ones(top.size), [0.0]])
    return s, fixed, unit, 2 * top + 1


def test_homogeneous_bar_peak_stress():
    """AT2 homogeneous solution: sigma_max = 9/16 sqrt(E Gc / (3 l0)) at eps = sqrt(Gc/(3 E l0))."""
    s, fixed, unit, load = bar_setup()
    eps_star = np.sqrt(1.0 / (3 * 0.1))
    sig_star = 9 / 16 * np.sqrt(1.0 / (3 * 0.1))
    stresses = []
    # stop shortly after the peak: beyond it the homogeneous state is unstable (softening)
    # and round-off lets damage localise, which is physically correct but not this test
    for eps in np.linspace(0.02, 1.2 * eps_star, 120):
        info = s.step(fixed, eps * unit, tol=1e-10)
        assert info["converged"]
        stresses.append(info["reaction"][load].sum())           # width 1 -> stress
        # homogeneous field: phi = E eps^2 / (Gc/l0 + E eps^2)
        np.testing.assert_allclose(s.phi, eps ** 2 / (10 + eps ** 2), atol=1e-8)
    assert abs(max(stresses) - sig_star) / sig_star < 1e-3


def test_irreversibility_on_unloading():
    s, fixed, unit, load = bar_setup(k=1e-6)
    for eps in np.linspace(0.1, 2.5, 25):
        s.step(fixed, eps * unit, tol=1e-10)
    phi_peak, H_peak = s.phi.copy(), s.H.copy()
    for eps in np.linspace(2.4, 0.0, 25):
        info = s.step(fixed, eps * unit, tol=1e-10)
        np.testing.assert_allclose(s.H, H_peak, rtol=0, atol=0)
        np.testing.assert_allclose(s.phi, phi_peak, rtol=1e-12, atol=1e-14)
    # unloaded to zero: no residual force
    assert abs(info["reaction"][load].sum()) < 1e-12


def test_reaction_equals_energy_derivative():
    """For fixed phi, the reaction force equals d(min_u elastic energy)/d(delta)."""
    nodes, tris = meshes.sent_mesh(L=1.0, crack_length=0.5, h_fine=0.05, band=0.15, h_coarse=0.1)
    s = StaggeredPhaseField(nodes, tris, Material(E=1.0, nu=0.3, Gc=1.0, l0=0.1), split="amor")
    phi = 0.8 * np.exp(-((nodes[:, 0] - 0.6) ** 2 + (nodes[:, 1] - 0.45) ** 2) / 0.02)
    K = s.stiffness(phi)
    for mode in ("shear", "tension"):
        fixed, unit, load = square_bcs(nodes, mode)

        def energy(delta):
            u, r = fe_core.solve_dirichlet(K, np.zeros(K.shape[0]), fixed, delta * unit)
            return 0.5 * u @ (K @ u), r[load].sum()

        d, h = 0.01, 1e-4
        _, F = energy(d)
        dE = (energy(d + h)[0] - energy(d - h)[0]) / (2 * h)
        np.testing.assert_allclose(F, dE, rtol=1e-8)


def test_staggered_step_satisfies_both_equations():
    nodes, tris = meshes.sent_mesh(L=1.0, crack_length=0.5, h_fine=0.05, band=0.15, h_coarse=0.1)
    s = StaggeredPhaseField(nodes, tris, Material(E=1.0, nu=0.3, Gc=1e-3, l0=0.1), split="spectral")
    fixed, unit, _ = square_bcs(nodes, "tension")
    info = s.step(fixed, 0.02 * unit, tol=1e-9)
    assert info["converged"]
    # u-equation with the final phi
    r = s.stiffness(s.phi) @ s.u
    free = np.setdiff1d(np.arange(r.size), fixed)
    assert np.linalg.norm(r[free]) < 1e-8 * np.linalg.norm(r[fixed])
    # phi-equation with the committed history field
    np.testing.assert_allclose(s.solve_phi(s.H), s.phi, atol=1e-12)
    assert s.phi.min() > -1e-10 and s.phi.max() < 1.0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
