"""Quasi-static phase-field fracture (AT2) with a staggered (alternate-minimisation) solver.

Model (plane strain, small strain), energy per unit thickness
    Pi(u, phi) = int g(phi) psi_e(eps(u)) dx + Gc/2 int (phi^2/l0 + l0 |grad phi|^2) dx,
    g(phi) = (1 - phi)^2 + k.

Formulation: "hybrid" (Ambati, Gerasimov & De Lorenzis 2015)
  - displacement problem: div( g(phi) C : eps(u) ) = 0                       (linear for fixed phi)
  - phase-field problem:  -Gc l0 lap(phi) + (Gc/l0 + 2H) phi = 2H            (linear for fixed H)
  - history field (irreversibility, Miehe, Hofacker & Welschinger 2010):
        H(x, t) = max_{s <= t} psi_plus(eps(u(x, s)))
    with psi_plus from a tension/compression split (Amor 2009 volumetric-deviatoric,
    Miehe 2010 spectral, or none).

Each load step alternates u-solve -> H update -> phi-solve until the displacement residual,
evaluated with the new phi, is below a tolerance (alternate minimisation, Bourdin 2000).

Usage:
    python phase_field_staggered.py                       # shear test on robust_crack.npz
    python phase_field_staggered.py --mode tension --umax 8e-6 --nsteps 160
"""
import argparse
import csv
import os
import time
from dataclasses import dataclass

import numpy as np

import fe_core


# ----------------------------------------------------------------------------
# Material and energy split
# ----------------------------------------------------------------------------
@dataclass
class Material:
    E: float = 210e9        # Pa
    nu: float = 0.3
    Gc: float = 4000.0      # N/m (J/m^2)
    l0: float = 1.25e-5     # m
    k: float = 1e-6         # residual stiffness in g(phi)

    @property
    def lam(self):
        return self.E * self.nu / ((1 + self.nu) * (1 - 2 * self.nu))

    @property
    def mu(self):
        return self.E / (2 * (1 + self.nu))

    def D(self):
        """Plane-strain elasticity matrix in Voigt notation (gamma_xy engineering shear)."""
        lam, mu = self.lam, self.mu
        return np.array([[lam + 2 * mu, lam, 0.0],
                         [lam, lam + 2 * mu, 0.0],
                         [0.0, 0.0, mu]])


def energy_split(eps, lam, mu, split="amor"):
    """Return (psi_plus, psi_minus) for Voigt strains eps (n, 3), plane strain (eps_zz = 0).

    psi_plus + psi_minus equals the full elastic energy 0.5 lam tr^2 + mu eps:eps.
    """
    exx, eyy, exy = eps[:, 0], eps[:, 1], 0.5 * eps[:, 2]
    tr = exx + eyy
    pos = lambda a: np.maximum(a, 0.0)   # noqa: E731
    neg = lambda a: np.minimum(a, 0.0)   # noqa: E731
    if split == "none":
        psi = 0.5 * lam * tr ** 2 + mu * (exx ** 2 + eyy ** 2 + 2 * exy ** 2)
        return psi, np.zeros_like(psi)
    if split == "amor":
        kappa = lam + 2.0 * mu / 3.0                      # 3D bulk modulus
        dxx, dyy, dzz = exx - tr / 3, eyy - tr / 3, -tr / 3
        dev2 = dxx ** 2 + dyy ** 2 + dzz ** 2 + 2 * exy ** 2
        return 0.5 * kappa * pos(tr) ** 2 + mu * dev2, 0.5 * kappa * neg(tr) ** 2
    if split == "spectral":
        rad = np.sqrt((0.5 * (exx - eyy)) ** 2 + exy ** 2)
        e1, e2 = 0.5 * tr + rad, 0.5 * tr - rad           # third principal strain is 0
        plus = 0.5 * lam * pos(tr) ** 2 + mu * (pos(e1) ** 2 + pos(e2) ** 2)
        minus = 0.5 * lam * neg(tr) ** 2 + mu * (neg(e1) ** 2 + neg(e2) ** 2)
        return plus, minus
    raise ValueError(f"unknown split '{split}'")


# ----------------------------------------------------------------------------
# Solver
# ----------------------------------------------------------------------------
class StaggeredPhaseField:
    def __init__(self, nodes, tris, material, split="amor"):
        self.nodes = np.asarray(nodes, dtype=float)
        self.tris = np.asarray(tris, dtype=np.int64)
        self.mat = material
        self.split = split
        nn, ne = len(self.nodes), len(self.tris)
        self.n_nodes = nn

        grads, self.area = fe_core.p1_gradients(self.nodes, self.tris)
        self.B = fe_core.strain_displacement(grads)
        self.udofs = fe_core.vector_dofs(self.tris)
        D = material.D()
        # undegraded element stiffness, one-point rule is exact for P1
        self.Ke0 = self.area[:, None, None] * np.einsum("eki,kl,elj->eij", self.B, D, self.B)
        # phase-field element operators
        self.Kgrad = (material.Gc * material.l0 * self.area)[:, None, None] * \
            np.einsum("eai,ebi->eab", grads, grads)
        self.Mloc = (self.area / 12.0)[:, None, None] * fe_core.M_REF
        self.asm_u = fe_core.Assembler(self.udofs, 2 * nn)
        self.asm_phi = fe_core.Assembler(self.tris, nn)

        self.u = np.zeros(2 * nn)
        self.phi = np.zeros(nn)
        self.H = np.zeros(ne)          # committed history field (per element)

    # -- helpers -------------------------------------------------------------
    def degradation(self, phi):
        """Element-averaged g(phi) = (1-phi)^2 + k, integrated exactly for P1 phi."""
        return fe_core.integral_of_square(1.0 - phi[self.tris], self.area) / self.area + self.mat.k

    def stiffness(self, phi):
        return self.asm_u.matrix(self.degradation(phi)[:, None, None] * self.Ke0)

    def strains(self, u):
        return np.einsum("eij,ej->ei", self.B, u[self.udofs])

    def solve_phi(self, H):
        m = self.mat
        Ke = self.Kgrad + (m.Gc / m.l0 + 2.0 * H)[:, None, None] * self.Mloc
        fe = (2.0 * H * self.area / 3.0)[:, None] * np.ones(3)
        K = self.asm_phi.matrix(Ke).tocsc()
        return fe_core.splu(K).solve(self.asm_phi.vector(fe))

    def total_energy(self, u=None, phi=None):
        """(elastic, fracture) energy per unit thickness for the current or given state."""
        u = self.u if u is None else u
        phi = self.phi if phi is None else phi
        psi, _ = energy_split(self.strains(u), self.mat.lam, self.mat.mu, "none")
        elastic = np.sum(self.degradation(phi) * psi * self.area)
        pe = phi[self.tris]
        grad_phi = np.einsum("eai,ea->ei", fe_core.p1_gradients(self.nodes, self.tris)[0], pe)
        fracture = 0.5 * self.mat.Gc * np.sum(
            fe_core.integral_of_square(pe, self.area) / self.mat.l0
            + self.mat.l0 * self.area * np.sum(grad_phi ** 2, axis=1))
        return elastic, fracture

    # -- one load step ---------------------------------------------------------
    def step(self, fixed, values, tol=1e-5, max_iter=2000):
        """Alternate minimisation for one load step with Dirichlet data u[fixed] = values.

        Convergence: ||R_u(u_k, phi_{k+1})||_free / max(||reaction||, small) < tol.
        Returns a dict with iterations, final residual, and the reaction vector.
        """
        H_n = self.H
        phi = self.phi
        f = np.zeros(2 * self.n_nodes)
        fixed = np.asarray(fixed, dtype=np.int64)
        free_mask = np.ones(2 * self.n_nodes, dtype=bool)
        free_mask[fixed] = False
        rel = np.inf
        for it in range(1, max_iter + 1):
            u, _ = fe_core.solve_dirichlet(self.stiffness(phi), f, fixed, values)
            psi_plus, _ = energy_split(self.strains(u), self.mat.lam, self.mat.mu, self.split)
            H = np.maximum(H_n, psi_plus)
            phi = self.solve_phi(H)
            r = self.stiffness(phi) @ u          # residual of the u-problem with the new phi
            scale = max(np.linalg.norm(r[fixed]), 1e-12 * self.mat.E * np.sqrt(self.area.sum()))
            rel = np.linalg.norm(r[free_mask]) / scale
            if rel < tol:
                break
        self.u, self.phi, self.H = u, phi, H
        return {"iterations": it, "residual": rel, "converged": rel < tol, "reaction": r}


# ----------------------------------------------------------------------------
# Boundary conditions for the square specimen (bottom fixed, top loaded)
# ----------------------------------------------------------------------------
def square_bcs(nodes, mode, tol=1e-9):
    """Bottom edge clamped; top edge: shear (u_x = delta, u_y = 0) or tension (u_x = 0, u_y = delta).

    Returns (fixed_dofs, unit_values, load_dofs): Dirichlet values are delta * unit_values,
    and the reaction force is the sum of the reactions on load_dofs.
    """
    y = nodes[:, 1]
    bottom = np.flatnonzero(y < y.min() + tol)
    top = np.flatnonzero(y > y.max() - tol)
    fixed = np.concatenate([2 * bottom, 2 * bottom + 1, 2 * top, 2 * top + 1])
    unit = np.zeros(fixed.size)
    nb, nt = bottom.size, top.size
    if mode == "shear":
        unit[2 * nb: 2 * nb + nt] = 1.0
        load = 2 * top
    elif mode == "tension":
        unit[2 * nb + nt:] = 1.0
        load = 2 * top + 1
    else:
        raise ValueError(mode)
    return fixed, unit, load


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------
def run(solver, fixed, unit, load_dofs, deltas, out_dir, tol=1e-5, max_iter=2000,
        snapshots=6, verbose=True, electric=None):
    """Run all load steps. If `electric` (an electric_conduction.ElectricConduction) is given,
    the current flow through the cracking body is also solved after every step (one-way)."""
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    snap_steps = set(np.linspace(0, len(deltas) - 1, snapshots).astype(int).tolist())
    saved = {}
    t0 = time.perf_counter()
    for n, delta in enumerate(deltas):
        ts = time.perf_counter()
        info = solver.step(fixed, delta * unit, tol=tol, max_iter=max_iter)
        Fr = info["reaction"][load_dofs].sum()
        el, fr = solver.total_energy()
        row = dict(step=n, delta=delta, reaction=Fr, iterations=info["iterations"],
                   residual=info["residual"], converged=info["converged"],
                   phi_max=solver.phi.max(), phi_min=solver.phi.min(),
                   elastic_energy=el, fracture_energy=fr)
        if electric is not None:
            e = electric.solve(solver.phi)
            row.update(voltage_drop=e["dV"], joule_power=e["joule_power"])
        row["seconds"] = time.perf_counter() - ts
        rows.append(row)
        if n in snap_steps:
            saved[f"phi_{n:04d}"] = solver.phi.copy()
            saved[f"u_{n:04d}"] = solver.u.copy()
            if electric is not None:
                saved[f"V_{n:04d}"] = e["V"]
        if verbose:
            flag = "" if info["converged"] else "  NOT CONVERGED"
            extra = f"  dV={row['voltage_drop']:.3e} V" if electric is not None else ""
            print(f"step {n:4d}  delta={delta:.4e}  F={Fr:.4e}  it={info['iterations']:4d}  "
                  f"res={info['residual']:.1e}  phi_max={solver.phi.max():.3f}{extra}  "
                  f"({row['seconds']:.2f} s){flag}", flush=True)
    total = time.perf_counter() - t0

    with open(os.path.join(out_dir, "load_displacement.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(os.path.join(out_dir, "fields.npz"), nodes=solver.nodes,
                        triangles=solver.tris, H=solver.H,
                        deltas=np.array([r["delta"] for r in rows]), **saved)
    plot_results(solver, rows, saved, out_dir)
    import visualize
    visualize.field_figures(out_dir, solver.mat, electric)
    if verbose:
        n_bad = sum(not r["converged"] for r in rows)
        print(f"done: {len(rows)} steps in {total:.1f} s, {n_bad} not converged; "
              f"results in {out_dir}")
    return rows


def plot_results(solver, rows, saved, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation

    d = np.array([r["delta"] for r in rows])
    F = np.array([r["reaction"] for r in rows])
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.plot(d * 1e6, F * 1e-3, "-", lw=1.5)
    ax.set_xlabel("applied displacement [µm]")
    ax.set_ylabel("reaction force [kN/m]  (per unit thickness)")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "load_displacement.png"), dpi=150)
    plt.close(fig)

    tri = Triangulation(solver.nodes[:, 0] * 1e3, solver.nodes[:, 1] * 1e3, solver.tris)
    keys = sorted(k for k in saved if k.startswith("phi_"))
    fig, axes = plt.subplots(1, len(keys), figsize=(3.2 * len(keys), 3.2), squeeze=False)
    for ax, k in zip(axes[0], keys):
        n = int(k.split("_")[1])
        tpc = ax.tripcolor(tri, saved[k], shading="gouraud", cmap="viridis", vmin=0, vmax=1)
        ax.set_title(f"δ = {rows[n]['delta'] * 1e6:.2f} µm", fontsize=9)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
    fig.colorbar(tpc, ax=axes[0].tolist(), shrink=0.8, label="φ")
    fig.savefig(os.path.join(out_dir, "phase_field.png"), dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mesh", default="robust_crack.npz")
    p.add_argument("--mode", choices=["shear", "tension"], default="shear")
    p.add_argument("--split", choices=["amor", "spectral", "none"], default="amor")
    p.add_argument("--umax", type=float, default=2.0e-5, help="final top displacement [m]")
    p.add_argument("--nsteps", type=int, default=200)
    p.add_argument("--tol", type=float, default=1e-5)
    p.add_argument("--max-iter", type=int, default=2000)
    p.add_argument("--out", default=None)
    p.add_argument("--current", action="store_true",
                   help="also solve the current flow (j0 = 1e8 A/m^2, left electrodes) every step")
    a = p.parse_args()

    mesh = np.load(a.mesh)
    nodes, tris = mesh["nodes"], mesh["triangles"].astype(np.int64)
    solver = StaggeredPhaseField(nodes, tris, Material(), split=a.split)
    fixed, unit, load = square_bcs(nodes, a.mode)
    deltas = np.linspace(0.0, a.umax, a.nsteps + 1)[1:]
    electric = None
    if a.current:
        import electric_conduction
        electric = electric_conduction.default_conduction(nodes, tris)
    tag = "_current" if a.current else ""
    out = a.out or os.path.join(
        "results", f"{os.path.splitext(os.path.basename(a.mesh))[0]}_{a.mode}_{a.split}{tag}")
    print(f"mesh: {len(nodes)} nodes, {len(tris)} elements; mode={a.mode}, split={a.split}, "
          f"current={'on' if a.current else 'off'}")
    run(solver, fixed, unit, load, deltas, out, tol=a.tol, max_iter=a.max_iter, electric=electric)


if __name__ == "__main__":
    main()
