"""Shared finite-element core for 2D linear (P1) triangles.

Everything here is vectorised over elements and covered by tests/test_fe_core.py.

Conventions
-----------
- Displacement DOFs are interleaved: node a -> (2a, 2a+1) = (u_x, u_y).
- Voigt strain order: (eps_xx, eps_yy, gamma_xy) with gamma_xy = 2 eps_xy.
- Isoparametric map x(xi) = sum_a N_a(xi) x_a, Jacobian J_ij = dx_i/dxi_j,
  physical gradients dN/dx = J^-T dN/dxi.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

# Reference gradients of the P1 shape functions: rows = nodes, cols = (d/dxi, d/deta)
DN_DXI = np.array([[-1.0, -1.0],
                   [1.0, 0.0],
                   [0.0, 1.0]])


# ----------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------
def p1_gradients(nodes, tris):
    """Shape-function gradients and areas of P1 triangles.

    Returns
    -------
    grads : (ne, 3, 2) array, grads[e, a, i] = dN_a/dx_i (constant on the element)
    area  : (ne,) array of element areas
    """
    x = nodes[tris]                                   # (ne, 3, 2)
    J = np.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]], axis=2)   # J[e, i, j] = dx_i/dxi_j
    det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
    if np.any(np.abs(det) < 1e-300):
        raise ValueError("degenerate triangle(s) in mesh")
    inv = np.empty_like(J)                            # inv[e, j, i] = dxi_j/dx_i
    inv[:, 0, 0] = J[:, 1, 1] / det
    inv[:, 0, 1] = -J[:, 0, 1] / det
    inv[:, 1, 0] = -J[:, 1, 0] / det
    inv[:, 1, 1] = J[:, 0, 0] / det
    # dN_a/dx_i = sum_j dN_a/dxi_j * dxi_j/dx_i   (i.e. dN/dx = J^-T dN/dxi)
    grads = np.einsum("aj,eji->eai", DN_DXI, inv)
    return grads, 0.5 * np.abs(det)


def strain_displacement(grads):
    """B matrices (ne, 3, 6) mapping element DOFs to Voigt strain."""
    ne = grads.shape[0]
    B = np.zeros((ne, 3, 6))
    B[:, 0, 0::2] = grads[:, :, 0]
    B[:, 1, 1::2] = grads[:, :, 1]
    B[:, 2, 0::2] = grads[:, :, 1]
    B[:, 2, 1::2] = grads[:, :, 0]
    return B


def vector_dofs(tris):
    """Element DOF table (ne, 6) for an interleaved 2-component field."""
    d = np.empty((tris.shape[0], 6), dtype=np.int64)
    d[:, 0::2] = 2 * tris
    d[:, 1::2] = 2 * tris + 1
    return d


# Consistent P1 mass matrix on the reference element, scaled by area: area/12 * M_REF
M_REF = np.array([[2.0, 1.0, 1.0],
                  [1.0, 2.0, 1.0],
                  [1.0, 1.0, 2.0]])


def integral_of_square(v_elem, area):
    """Exact integral of v^2 over each element for a P1 field with nodal values v_elem (ne, 3)."""
    s = (v_elem ** 2).sum(1) + v_elem[:, 0] * v_elem[:, 1] + v_elem[:, 0] * v_elem[:, 2] \
        + v_elem[:, 1] * v_elem[:, 2]
    return area * s / 6.0


def boundary_edges(tris):
    """Edges that belong to exactly one triangle, as (n_edges, 2) node pairs."""
    e = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(e, axis=0, return_counts=True)
    return uniq[counts == 1]


# ----------------------------------------------------------------------------
# Assembly
# ----------------------------------------------------------------------------
class Assembler:
    """COO assembler with a precomputed sparsity pattern for one element DOF table."""

    def __init__(self, elem_dofs, n_dofs):
        self.elem_dofs = np.asarray(elem_dofs, dtype=np.int64)
        self.n_dofs = int(n_dofs)
        nd = self.elem_dofs.shape[1]
        self.rows = np.repeat(self.elem_dofs, nd, axis=1).ravel()
        self.cols = np.tile(self.elem_dofs, (1, nd)).ravel()

    def matrix(self, Ke):
        """Assemble element matrices Ke (ne, nd, nd) into a CSR matrix."""
        return sp.csr_matrix((np.asarray(Ke).ravel(), (self.rows, self.cols)),
                             shape=(self.n_dofs, self.n_dofs))

    def vector(self, fe):
        """Assemble element vectors fe (ne, nd)."""
        return np.bincount(self.elem_dofs.ravel(), weights=np.asarray(fe).ravel(),
                           minlength=self.n_dofs)


# ----------------------------------------------------------------------------
# Dirichlet conditions by elimination (free/fixed partition)
# ----------------------------------------------------------------------------
def solve_dirichlet(K, f, fixed, values):
    """Solve K u = f with u[fixed] = values by eliminating the fixed DOFs.

    Returns the full solution u and the reaction vector r = K u - f
    (non-zero only on fixed DOFs, up to round-off).
    """
    n = K.shape[0]
    fixed = np.asarray(fixed, dtype=np.int64)
    is_free = np.ones(n, dtype=bool)
    is_free[fixed] = False
    free = np.flatnonzero(is_free)
    u = np.zeros(n)
    u[fixed] = values
    K = K.tocsr()
    rhs = f[free] - K[free][:, fixed] @ u[fixed]
    Kff = K[free][:, free].tocsc()
    u[free] = splu(Kff).solve(rhs)
    return u, K @ u - f
