"""Structured triangle meshes (no Gmsh needed) for tests and benchmarks."""
import numpy as np


def tensor_grid(xs, ys):
    """Triangulate the tensor-product grid xs x ys (alternating diagonals).

    Returns nodes (n, 2) and triangles (m, 3), counter-clockwise. Node (i, j) has id j*len(xs)+i.
    """
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    nx, ny = len(xs), len(ys)
    X, Y = np.meshgrid(xs, ys)
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    i, j = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1))
    i, j = i.ravel(), j.ravel()
    n00 = j * nx + i
    n10, n01, n11 = n00 + 1, n00 + nx, n00 + nx + 1
    flip = (i + j) % 2 == 1
    t1 = np.where(flip[:, None], np.column_stack([n00, n10, n01]), np.column_stack([n00, n10, n11]))
    t2 = np.where(flip[:, None], np.column_stack([n10, n11, n01]), np.column_stack([n00, n11, n01]))
    return nodes, np.vstack([t1, t2]).astype(np.int64)


def graded_coordinates(L, lo, hi, anchor, h_fine, h_coarse, ratio=1.15):
    """1D coordinates on [0, L]: uniform spacing h_fine on [lo, hi] (aligned so that `anchor`
    is a node), then geometric growth (factor `ratio`) up to h_coarse towards both ends."""
    def outward(start, end):
        pts, x, h = [], start, h_fine
        direction = np.sign(end - start)
        while abs(end - x) > 1e-12 * L:
            h = min(h * ratio, h_coarse)
            step = min(h, abs(end - x))
            if abs(end - x) - step < 0.3 * h:      # avoid a sliver at the end
                step = abs(end - x)
            x += direction * step
            pts.append(x)
        return pts
    k_lo = int(np.ceil((max(lo, 0.0) - anchor) / h_fine - 1e-9))
    k_hi = int(np.floor((min(hi, L) - anchor) / h_fine + 1e-9))
    core = anchor + h_fine * np.arange(k_lo, k_hi + 1)
    if core[0] - 0.0 < 0.5 * h_fine:
        core[0] = 0.0
    if L - core[-1] < 0.5 * h_fine:
        core[-1] = L
    up = outward(core[-1], L)
    down = outward(core[0], 0.0)
    return np.concatenate([down[::-1], core, up])


def sent_mesh(L=1e-3, crack_length=0.5e-3, h_fine=7.5e-6, band=0.1e-3, h_coarse=40e-6,
              fine_y=None):
    """Single-edge-notched square [0, L]^2 with a sharp slit from (0, L/2) to (crack_length, L/2).

    The slit is modelled by duplicating the nodes on y = L/2, x < crack_length, for the
    elements above it (the crack-tip node stays shared). The mesh is uniform (h_fine) in x,
    and graded in y: h_fine on fine_y = (y0, y1) (default: L/2 +- band), coarsening to
    h_coarse outside.
    """
    y0, y1 = fine_y if fine_y is not None else (L / 2 - band, L / 2 + band)
    xs = np.linspace(0.0, L, int(round(L / h_fine)) + 1)
    ys = graded_coordinates(L, y0, y1, L / 2, h_fine, h_coarse)
    nodes, tris = tensor_grid(xs, ys)
    on_slit = np.flatnonzero((np.abs(nodes[:, 1] - L / 2) < 1e-12 * L)
                             & (nodes[:, 0] < crack_length - 1e-12 * L))
    new_ids = np.arange(len(nodes), len(nodes) + len(on_slit))
    remap = np.arange(len(nodes))
    remap[on_slit] = new_ids
    centroid_y = nodes[tris, 1].mean(axis=1)
    upper = centroid_y > L / 2
    tris = tris.copy()
    tris[upper] = remap[tris[upper]]
    nodes = np.vstack([nodes, nodes[on_slit]])
    return nodes, tris
