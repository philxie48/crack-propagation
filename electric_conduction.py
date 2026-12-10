"""Steady electric conduction through a cracking body (one-way coupling).

At every load step the potential V solves
    div( sigma(phi) grad V ) = 0,        sigma(phi) = sigma0 * ((1 - phi)^2 + h_res)
with current density j0 injected through one part of the boundary, extracted through
another, a grounded edge (V = 0) and all other boundaries (including the crack faces)
insulated. The crack (phi -> 1) blocks the current, which then crowds around the crack tip.

One-way coupling: the crack changes the current flow, but the current does not change
the mechanics. A two-way model needs a physical mechanism (e.g. Joule heating ->
thermal expansion, or electromigration); see the README.
"""
import numpy as np

import fe_core


class ElectricConduction:
    def __init__(self, nodes, tris, sigma0, h_res, j0, inflow_edges, outflow_edges, ground_nodes):
        self.nodes = np.asarray(nodes, float)
        self.tris = np.asarray(tris, np.int64)
        self.grads, self.area = fe_core.p1_gradients(self.nodes, self.tris)
        self.Kloc = self.area[:, None, None] * np.einsum("eai,ebi->eab", self.grads, self.grads)
        self.asm = fe_core.Assembler(self.tris, len(self.nodes))
        self.sigma0, self.h_res, self.j0 = sigma0, h_res, j0
        self.inflow_edges, self.outflow_edges = inflow_edges, outflow_edges
        self.ground = np.asarray(ground_nodes, np.int64)
        # consistent Neumann load: int_edge j0 N_i ds = j0 * length / 2 per edge node
        self.f = np.zeros(len(self.nodes))
        for edges, sign in ((inflow_edges, 1.0), (outflow_edges, -1.0)):
            length = np.linalg.norm(self.nodes[edges[:, 1]] - self.nodes[edges[:, 0]], axis=1)
            np.add.at(self.f, edges.ravel(), sign * j0 * np.repeat(length / 2, 2))
        self.current_in = j0 * np.linalg.norm(
            self.nodes[inflow_edges[:, 1]] - self.nodes[inflow_edges[:, 0]], axis=1).sum()

    def conductivity(self, phi):
        """Element conductivity, (1 - phi)^2 integrated exactly for P1 phi."""
        g = fe_core.integral_of_square(1.0 - phi[self.tris], self.area) / self.area
        return self.sigma0 * (g + self.h_res)

    def solve(self, phi):
        """Return dict with nodal V, element current density j (ne, 2), Joule heating q (ne,),
        voltage drop between the injection and extraction electrodes, and the current balance."""
        sig = self.conductivity(phi)
        K = self.asm.matrix(sig[:, None, None] * self.Kloc)
        V, r = fe_core.solve_dirichlet(K, self.f, self.ground, np.zeros(self.ground.size))
        gradV = np.einsum("eai,ea->ei", self.grads, V[self.tris])
        j = -sig[:, None] * gradV
        q = sig * np.sum(gradV ** 2, axis=1)                  # W/m^3
        v_in = V[np.unique(self.inflow_edges)].mean()
        v_out = V[np.unique(self.outflow_edges)].mean() if self.outflow_edges.size else 0.0
        return {"V": V, "j": j, "q": q, "dV": v_in - v_out,
                "ground_current": -r[self.ground].sum(),     # should be ~0 (in = out)
                "joule_power": np.sum(q * self.area)}        # W per unit thickness


def left_edge_electrodes(nodes, tris, crack_y, tol=1e-9):
    """Current in through the left edge above the crack, out through the left edge below it,
    right edge grounded (the setup of electric_mechanical.py)."""
    edges = fe_core.boundary_edges(tris)
    x = nodes[edges, 0]
    left = np.all(x < nodes[:, 0].min() + tol, axis=1)
    ymid = nodes[edges, 1].mean(axis=1)
    inflow = edges[left & (ymid > crack_y)]
    outflow = edges[left & (ymid < crack_y)]
    ground = np.flatnonzero(nodes[:, 0] > nodes[:, 0].max() - tol)
    return inflow, outflow, ground


def default_conduction(nodes, tris, crack_y=0.5e-3):
    """Parameters of electric_mechanical.py: sigma0 = 8.7e6 S/m, h_res = 1e-6, j0 = 1e8 A/m^2."""
    inflow, outflow, ground = left_edge_electrodes(nodes, tris, crack_y)
    return ElectricConduction(nodes, tris, sigma0=8.7e6, h_res=1e-6, j0=1e8,
                              inflow_edges=inflow, outflow_edges=outflow, ground_nodes=ground)
