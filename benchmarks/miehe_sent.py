"""Single-edge-notched tension / shear benchmarks (Miehe, Hofacker & Welschinger 2010).

Specimen: 1 mm x 1 mm, horizontal slit from the left edge to the centre, bottom clamped,
top displaced (tension: u_y, shear: u_x). Plane strain, lambda = 121.15 GPa, mu = 80.77 GPa
(E = 210 GPa, nu = 0.3), Gc = 2.7 kN/m.

This is a *coarse* version: l0 = 15 um with h = l0/2 = 7.5 um in the crack region (Miehe et al.
also report l0 = 7.5 um with h ~ 1 um). Compare the load-displacement curves qualitatively with
Miehe et al. 2010 (Figs. for the tension and shear tests) and Ambati et al. 2015; peak loads
decrease and post-peak drops steepen as l0 decreases.

Usage (from the repository root):
    python benchmarks/miehe_sent.py tension
    python benchmarks/miehe_sent.py shear
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import meshes  # noqa: E402
from phase_field_staggered import Material, StaggeredPhaseField, run, square_bcs  # noqa: E402

L0 = 15e-6
H_FINE = L0 / 2
MAT = Material(E=210e9, nu=0.3, Gc=2700.0, l0=L0, k=1e-6)


def tension():
    nodes, tris = meshes.sent_mesh(h_fine=H_FINE, fine_y=(0.45e-3, 0.55e-3), h_coarse=40e-6)
    # Miehe et al.: 1e-5 mm increments, refined to 1e-6 mm near failure; coarsened here
    deltas = np.concatenate([np.arange(1, 51) * 1e-7,                    # up to 5.0 um
                             5e-6 + np.arange(1, 201) * 1e-8])           # up to 7.0 um
    return nodes, tris, "tension", deltas, "spectral"


def shear():
    # the shear crack curves down towards the bottom-right corner: refine the lower half
    nodes, tris = meshes.sent_mesh(h_fine=H_FINE, fine_y=(0.0, 0.55e-3), h_coarse=40e-6)
    deltas = np.concatenate([np.arange(1, 81) * 1e-7,                    # up to 8 um
                             8e-6 + np.arange(1, 221) * 5e-8])           # up to 19 um
    return nodes, tris, "shear", deltas, "spectral"


if __name__ == "__main__":
    case = sys.argv[1] if len(sys.argv) > 1 else "tension"
    nodes, tris, mode, deltas, split = {"tension": tension, "shear": shear}[case]()
    split = sys.argv[2] if len(sys.argv) > 2 else split
    print(f"{case}: {len(nodes)} nodes, {len(tris)} elements, h = {H_FINE * 1e6:.2f} um, "
          f"l0 = {L0 * 1e6:.1f} um, split = {split}, {len(deltas)} load steps")
    solver = StaggeredPhaseField(nodes, tris, MAT, split=split)
    fixed, unit, load = square_bcs(nodes, mode)
    out = os.path.join("results", f"miehe_{case}_{split}")
    run(solver, fixed, unit, load, deltas, out, tol=1e-4, max_iter=3000, snapshots=5)
