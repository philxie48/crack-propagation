"""Field plots for phase_field_staggered.py results.

Reads <out_dir>/fields.npz and load_displacement.csv and writes
  fields_mechanical.png : |u|, phase field, degraded elastic energy density, deformed shape
  fields_electric.png   : potential, current density + streamlines, Joule heating, phase field
                          (only for runs with --current)
  electric_response.png : reaction force and electrode voltage drop vs applied displacement

Standalone:  python visualize.py results/robust_crack_shear_amor_current [--current]
"""
import csv
import os
import sys

import numpy as np

import fe_core


def _setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation, LinearTriInterpolator
    return plt, Triangulation, LinearTriInterpolator


def _snapshots(data):
    keys = sorted(k for k in data.files if k.startswith("phi_"))
    steps = [int(k.split("_")[1]) for k in keys]
    drop = len(steps) // 3                       # skip the early, nearly undamaged states
    return steps[drop:]


def _nodal_average(nodes, tris, area, elem_values):
    """Area-weighted nodal average of element values (for smooth plotting)."""
    num = np.zeros((len(nodes),) + elem_values.shape[1:])
    den = np.zeros(len(nodes))
    for a in range(3):
        np.add.at(num, tris[:, a], area[:, None] * elem_values if elem_values.ndim > 1
                  else area * elem_values)
        np.add.at(den, tris[:, a], area)
    return num / (den[:, None] if elem_values.ndim > 1 else den)


def _clean(ax, title, extent=None):
    ax.set_title(title, fontsize=9)
    if extent is not None:
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])


def field_figures(out_dir, material, electric=None):
    plt, Triangulation, LinearTriInterpolator = _setup()
    from phase_field_staggered import energy_split

    data = np.load(os.path.join(out_dir, "fields.npz"))
    nodes, tris, deltas = data["nodes"], data["triangles"].astype(np.int64), data["deltas"]
    grads, area = fe_core.p1_gradients(nodes, tris)
    B = fe_core.strain_displacement(grads)
    udofs = fe_core.vector_dofs(tris)
    L = nodes[:, 0].max() - nodes[:, 0].min()
    tri = Triangulation(nodes[:, 0] * 1e3, nodes[:, 1] * 1e3, tris)
    ext = (nodes[:, 0].min() * 1e3, nodes[:, 0].max() * 1e3,
           nodes[:, 1].min() * 1e3, nodes[:, 1].max() * 1e3)
    steps = _snapshots(data)

    # ---- mechanical fields ---------------------------------------------------
    dens_all = {}
    for n in steps:
        u, phi = data[f"u_{n:04d}"], data[f"phi_{n:04d}"]
        eps = np.einsum("eij,ej->ei", B, u[udofs])
        psi, _ = energy_split(eps, material.lam, material.mu, "none")
        g = fe_core.integral_of_square(1.0 - phi[tris], area) / area + material.k
        dens_all[n] = np.log10(np.maximum(g * psi, 1.0))
    d_hi = max(v.max() for v in dens_all.values())
    d_lo = d_hi - 4.0                                   # show four decades

    fig, axes = plt.subplots(len(steps), 4, figsize=(13, 3.1 * len(steps)), squeeze=False)
    for row, n in zip(axes, steps):
        u, phi = data[f"u_{n:04d}"], data[f"phi_{n:04d}"]
        d_um = deltas[n] * 1e6
        umag = np.hypot(u[0::2], u[1::2]) * 1e6
        c = row[0].tripcolor(tri, umag, shading="gouraud", cmap="plasma")
        fig.colorbar(c, ax=row[0], shrink=0.8, label="|u| [µm]")
        _clean(row[0], f"displacement, δ = {d_um:.1f} µm", ext)
        c = row[1].tripcolor(tri, phi, shading="gouraud", cmap="viridis", vmin=0, vmax=1)
        fig.colorbar(c, ax=row[1], shrink=0.8, label="φ")
        _clean(row[1], "phase field", ext)
        c = row[2].tripcolor(tri, facecolors=dens_all[n], cmap="inferno", vmin=d_lo, vmax=d_hi)
        fig.colorbar(c, ax=row[2], shrink=0.8, label="log₁₀ g(φ)ψ [J/m³]")
        _clean(row[2], "stored elastic energy density", ext)
        scale = 0.05 * L / max(np.abs(u).max(), 1e-30)
        deformed = Triangulation((nodes[:, 0] + scale * u[0::2]) * 1e3,
                                 (nodes[:, 1] + scale * u[1::2]) * 1e3, tris)
        c = row[3].tripcolor(deformed, phi, shading="gouraud", cmap="viridis", vmin=0, vmax=1)
        _clean(row[3], f"deformed shape (×{scale:.0f})")
    fig.suptitle("Without current: mechanical fields", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fields_mechanical.png"), dpi=130)
    plt.close(fig)

    if electric is None:
        return

    # ---- electric fields -----------------------------------------------------
    gx = np.linspace(0, L * 1e3, 160)
    GX, GY = np.meshgrid(gx, gx)
    fields = {}
    for n in steps:
        phi, V = data[f"phi_{n:04d}"], data[f"V_{n:04d}"]
        sig = electric.conductivity(phi)
        gradV = np.einsum("eai,ea->ei", grads, V[tris])
        j = -sig[:, None] * gradV
        fields[n] = (phi, V, j,
                     np.log10(np.maximum(np.hypot(j[:, 0], j[:, 1]), 1.0)),
                     np.log10(np.maximum(sig * np.sum(gradV ** 2, axis=1), 1.0)))
    fig, axes = plt.subplots(len(steps), 4, figsize=(13, 3.1 * len(steps)), squeeze=False)
    for row, n in zip(axes, steps):
        phi, V, j, jmag, q = fields[n]
        d_um = deltas[n] * 1e6
        # per-row colour limits: the fully separated state would otherwise dominate
        v_lim = np.abs(V).max() * 1e3
        j_hi, q_hi = jmag.max(), q.max()

        c = row[0].tripcolor(tri, V * 1e3, shading="gouraud", cmap="coolwarm",
                             vmin=-v_lim, vmax=v_lim)
        row[0].tricontour(tri, V * 1e3, levels=np.linspace(-v_lim, v_lim, 17), colors="k",
                          linewidths=0.4)
        fig.colorbar(c, ax=row[0], shrink=0.8, label="V [mV]")
        _clean(row[0], f"potential + equipotentials, δ = {d_um:.1f} µm", ext)

        c = row[1].tripcolor(tri, facecolors=jmag, cmap="magma", vmin=j_hi - 2.5, vmax=j_hi)
        jn = _nodal_average(nodes, tris, area, j)
        jx = LinearTriInterpolator(tri, jn[:, 0])(GX, GY)
        jy = LinearTriInterpolator(tri, jn[:, 1])(GX, GY)
        row[1].streamplot(gx, gx, jx.filled(0.0), jy.filled(0.0), color="w", linewidth=0.5,
                          density=1.1, arrowsize=0.6)
        fig.colorbar(c, ax=row[1], shrink=0.8, label="log₁₀ |j| [A/m²]")
        _clean(row[1], "current density + streamlines", ext)

        c = row[2].tripcolor(tri, facecolors=q, cmap="hot", vmin=q_hi - 5.0, vmax=q_hi)
        fig.colorbar(c, ax=row[2], shrink=0.8, label="log₁₀ σ|∇V|² [W/m³]")
        _clean(row[2], "Joule heating density", ext)

        c = row[3].tripcolor(tri, phi, shading="gouraud", cmap="viridis", vmin=0, vmax=1)
        row[3].streamplot(gx, gx, jx.filled(0.0), jy.filled(0.0), color="w", linewidth=0.4,
                          density=0.9, arrowsize=0.5)
        fig.colorbar(c, ax=row[3], shrink=0.8, label="φ")
        _clean(row[3], "phase field + current paths", ext)
    fig.suptitle("With current (j₀ = 10⁸ A/m², in: left edge above notch, out: below, right edge grounded)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fields_electric.png"), dpi=130)
    plt.close(fig)

    # ---- force and voltage vs displacement -------------------------------------
    with open(os.path.join(out_dir, "load_displacement.csv")) as fh:
        rows = list(csv.DictReader(fh))
    d = np.array([float(r["delta"]) for r in rows]) * 1e6
    F = np.array([float(r["reaction"]) for r in rows]) * 1e-3
    dV = np.array([float(r["voltage_drop"]) for r in rows]) * 1e3
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.plot(d, F, color="tab:blue", lw=1.5)
    ax.set_xlabel("applied displacement [µm]")
    ax.set_ylabel("reaction force [kN/m]", color="tab:blue")
    ax2 = ax.twinx()
    ax2.plot(d, dV, color="tab:red", lw=1.5)
    ax2.set_ylabel("electrode voltage drop [mV]", color="tab:red")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "electric_response.png"), dpi=150)
    plt.close(fig)


def overview_figure(out_dir, material, electric, path, delta_um=20.0):
    """One-row summary for the README: crack path and stored energy without current,
    current flow with current, and force + electrode voltage vs displacement."""
    plt, Triangulation, LinearTriInterpolator = _setup()
    from phase_field_staggered import energy_split

    data = np.load(os.path.join(out_dir, "fields.npz"))
    nodes, tris, deltas = data["nodes"], data["triangles"].astype(np.int64), data["deltas"]
    steps = [int(k.split("_")[1]) for k in data.files if k.startswith("phi_")]
    n = min(steps, key=lambda s: abs(deltas[s] * 1e6 - delta_um))
    u, phi, V = data[f"u_{n:04d}"], data[f"phi_{n:04d}"], data[f"V_{n:04d}"]
    grads, area = fe_core.p1_gradients(nodes, tris)
    B = fe_core.strain_displacement(grads)
    tri = Triangulation(nodes[:, 0] * 1e3, nodes[:, 1] * 1e3, tris)
    ext = (0, nodes[:, 0].max() * 1e3, 0, nodes[:, 1].max() * 1e3)
    d_um = deltas[n] * 1e6

    eps = np.einsum("eij,ej->ei", B, u[fe_core.vector_dofs(tris)])
    psi, _ = energy_split(eps, material.lam, material.mu, "none")
    g = fe_core.integral_of_square(1.0 - phi[tris], area) / area + material.k
    dens = np.log10(np.maximum(g * psi, 1.0))
    sig = electric.conductivity(phi)
    j = -sig[:, None] * np.einsum("eai,ea->ei", grads, V[tris])
    jmag = np.log10(np.maximum(np.hypot(j[:, 0], j[:, 1]), 1.0))
    gx = np.linspace(0, ext[1], 160)
    GX, GY = np.meshgrid(gx, gx)
    jn = _nodal_average(nodes, tris, area, j)
    jx = LinearTriInterpolator(tri, jn[:, 0])(GX, GY).filled(0.0)
    jy = LinearTriInterpolator(tri, jn[:, 1])(GX, GY).filled(0.0)

    fig, ax = plt.subplots(1, 4, figsize=(17, 4.0), gridspec_kw={"width_ratios": [1, 1, 1, 1.25]})
    c = ax[0].tripcolor(tri, phi, shading="gouraud", cmap="viridis", vmin=0, vmax=1)
    fig.colorbar(c, ax=ax[0], shrink=0.85, label="phase field φ (1 = cracked)")
    _clean(ax[0], f"(a) No current: crack path, δ = {d_um:.0f} µm", ext)
    c = ax[1].tripcolor(tri, facecolors=dens, cmap="inferno", vmin=dens.max() - 4, vmax=dens.max())
    fig.colorbar(c, ax=ax[1], shrink=0.85, label="log₁₀ stored energy [J/m³]")
    _clean(ax[1], "(b) No current: elastic energy", ext)
    c = ax[2].tripcolor(tri, facecolors=jmag, cmap="magma", vmin=jmag.max() - 2.5, vmax=jmag.max())
    ax[2].streamplot(gx, gx, jx, jy, color="w", linewidth=0.5, density=1.1, arrowsize=0.6)
    fig.colorbar(c, ax=ax[2], shrink=0.85, label="log₁₀ |j| [A/m²]")
    _clean(ax[2], "(c) With current: current flow", ext)

    with open(os.path.join(out_dir, "load_displacement.csv")) as fh:
        rows = list(csv.DictReader(fh))
    d = np.array([float(r["delta"]) for r in rows]) * 1e6
    F = np.array([float(r["reaction"]) for r in rows]) * 1e-3
    dV = np.array([float(r["voltage_drop"]) for r in rows]) * 1e3
    ax[3].plot(d, F, color="tab:blue", lw=1.6)
    ax[3].set_xlabel("applied shear displacement δ [µm]")
    ax[3].set_ylabel("reaction force [kN/m]", color="tab:blue")
    ax[3].axvline(d_um, color="0.5", ls=":", lw=1)
    a2 = ax[3].twinx()
    a2.plot(d, dV, color="tab:red", lw=1.6)
    a2.set_ylabel("electrode voltage [mV]", color="tab:red")
    a2.set_ylim(dV.min() * 0.95, np.percentile(dV, 90) * 1.15)   # hide the post-separation jump
    ax[3].set_title("(d) Force and voltage vs displacement", fontsize=9)
    ax[3].grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    from phase_field_staggered import Material
    out = sys.argv[1]
    el = None
    if "--current" in sys.argv:
        import electric_conduction
        m = np.load(os.path.join(out, "fields.npz"))
        el = electric_conduction.default_conduction(m["nodes"], m["triangles"].astype(np.int64))
    field_figures(out, Material(), el)
    print("figures written to", out)
