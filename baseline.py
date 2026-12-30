"""Independent SciPy comparator for the Volume Cartographer inpainting objective.

Source and defaults pinned to ScrollPrize/villa revision
521da2e0150349d3cbff46c549b5cec9ed479a37
https://raw.githubusercontent.com/ScrollPrize/villa/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/core/src/InpaintSurface.cpp
https://raw.githubusercontent.com/ScrollPrize/villa/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/core/include/vc/core/util/InpaintSurface.hpp

Restricted to a single interior masked component in a finite grid. The mask
is supplied explicitly. A direct sparse harmonic solve replaces diffusion
and SOR. L-BFGS-B replaces Ceres. Float64 coordinates are retained here so
the calling benchmark can round all predictions identically. This comparator
does not measure the accuracy or speed of the upstream executable.
"""
import numpy as np
from scipy import ndimage, sparse
from scipy.optimize import minimize
from scipy.sparse.linalg import spsolve


def _edges(shape):
    """Indices of directed edges and of consecutive edge pairs along grid lines."""
    grid = np.arange(np.prod(shape)).reshape(shape)
    head, tail, before, after = [], [], [], []
    offset = 0
    for nodes in (grid, grid.T):
        edges = np.arange(offset, offset + nodes[:, 1:].size).reshape(nodes[:, 1:].shape)
        tail.append(nodes[:, :-1].ravel())
        head.append(nodes[:, 1:].ravel())
        before.append(edges[:, :-1].ravel())
        after.append(edges[:, 1:].ravel())
        offset += edges.size
    return tuple(np.concatenate(parts) for parts in (tail, head, before, after))


def _dot(a, b):
    return np.einsum("ij,ij->i", a, b)


class _Objective:
    """In unit-normalized coordinates, edges = A @ missing_xyz + fixed."""

    def __init__(self, roi, mask):
        start, end, self.left, self.right = _edges(mask.shape)
        flat = mask.ravel()
        anchors = roi[~mask]
        self.origin = anchors.mean(0)
        p = np.where(mask[..., None], 0., roi - self.origin).reshape(-1, 3)
        delta = p[end] - p[start]
        known = delta[~(flat[start] | flat[end])]
        sizes = np.sqrt(_dot(known, known))
        mid = sizes.size // 2
        unit = float(np.partition(sizes, mid)[mid]) if sizes.size else 1.
        self.unit = unit if unit > 0 else 1.
        self.fixed = delta / self.unit
        k = start.size
        matrix = sparse.csr_matrix((np.tile([-1., 1.], k),
                                    np.column_stack((start, end)).ravel(),
                                    np.arange(0, 2*k+1, 2)), shape=(k, mask.size))
        self.a = matrix[:, flat].tocsr()
        self.at = self.a.T.tocsr()

    def seed(self):
        # Minimizing the sum of squared edge lengths solves the 4-neighbor
        # Dirichlet problem on the unknown nodes, with known points fixed.
        return spsolve((self.at @ self.a).tocsc(), -(self.at @ self.fixed)).ravel()

    def __call__(self, z):
        edge = self.a @ z.reshape(-1, 3) + self.fixed
        sq = _dot(edge, edge)
        length = np.sqrt(sq)
        inv = np.divide(1., length, out=np.zeros_like(length), where=length > 0.)
        t = edge * inv[:, None]

        # DistLoss. At zero distance upstream uses a residual of -1 with
        # zero derivative. The zero reciprocal and tangent reproduce this.
        short = sq < 1.
        dist = np.where(short, inv, length) - 1.
        radial = dist * np.where(short, -inv*inv, 1.)

        # StraightLoss. Differentiate the dot product of unit tangents,
        # then project the derivative onto each tangent's normal plane.
        i, j = self.left, self.right
        u, v = t[i], t[j]
        bend = 1. - _dot(u, v)
        tiny = sq <= 1.e-24 / self.unit**2
        bend[tiny[i] | tiny[j]] = 0.
        g = np.zeros_like(t)
        # Each index is unique in i and in j, though the sets overlap.
        g[i] = -bend[:, None] * v
        g[j] -= bend[:, None] * u
        g = (g - t * _dot(g, t)[:, None]) * inv[:, None] + radial[:, None] * t

        value = .5 * (dist @ dist + bend @ bend)
        return float(value), (self.at @ g).ravel()


def vc_objective_fill(grid, hole):
    """Fill one interior hole, returning an unmodified rim and solver diagnostics."""
    grid = np.asarray(grid, dtype=np.float64)
    hole = np.asarray(hole)
    if hole.ndim != 2 or hole.dtype != bool or grid.shape != hole.shape + (3,):
        raise ValueError("Expected a boolean mask matching a Y x X x 3 grid")
    labels, n = ndimage.label(hole, structure=np.ones((3, 3), bool))
    if n != 1 or not np.isfinite(grid[~hole]).all():
        raise ValueError("Expected one 8-connected hole and finite surrounding points")
    bounds = ndimage.find_objects(labels)[0]
    if any(b.start < 2 or b.stop + 2 > size for b, size in zip(bounds, hole.shape)):
        raise ValueError("The hole needs two complete surrounding rows and columns")
    region = tuple(slice(b.start - 2, b.stop + 2) for b in bounds)
    cost = _Objective(grid[region], hole[region])
    seed = cost.seed()
    initial, _ = cost(seed)
    result = minimize(cost, seed, jac=True, method="L-BFGS-B",
                      options=dict(maxiter=2000, ftol=1.e-14, gtol=1.e-8, maxls=40))
    out = grid.copy()
    out[hole] = cost.origin + cost.unit * result.x.reshape(-1, 3)
    stats = dict(converged=bool(result.success), iterations=int(result.nit),
                 message=str(result.message), unit=cost.unit, harmonic_cost=initial,
                 final_cost=float(result.fun), gradient_inf=float(np.max(np.abs(result.jac))))
    return out, stats
