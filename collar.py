"""Small-hole interpolation with leave-the-collar-out order selection."""
from functools import lru_cache
from itertools import combinations
import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import splu


def valid(grid):
    return np.isfinite(grid).all(-1) & (grid >= 0).all(-1)


def stencil(order):
    kernel = np.array([[0., -1., 0.], [-1., 4., -1.], [0., -1., 0.]])
    coefs = np.ones((1, 1))
    for _ in range(order):
        coefs = ndi.convolve(np.pad(coefs, 1), kernel, mode="constant")
    r, c = np.nonzero(coefs)
    return r-order, c-order, coefs[r, c]


@lru_cache(36)
def system(shape, key, order):
    hole = np.frombuffer(key, bool).reshape(shape)
    i, j = np.nonzero(hole)
    di, dj, coefs = stencil(order)
    neighbors = np.ravel_multi_index((i[:, None]+di, j[:, None]+dj), shape)
    row = np.repeat(np.arange(i.size), len(di))
    op = sparse.csr_matrix((np.tile(coefs, i.size), (row, neighbors.ravel())),
                           shape=(i.size, hole.size))
    return splu(op[:, hole.ravel()].tocsc()), op


def interpolate(grid, hole, order):
    """Solve rows of L^order only at missing nodes. Returns filled nodes in C order."""
    lu, op = system(hole.shape, hole.tobytes(), order)
    center = grid[ndi.binary_dilation(hole) & ~hole].mean(axis=0)
    fixed = np.where(hole[..., None], 0., grid-center)
    return center + lu.solve(-(op @ fixed.reshape(-1, 3)))


def simplex(pred, truth):
    """Convex mixture minimizing collar XYZ squared error, including edge minima."""
    a = (pred-truth).reshape(len(pred), -1).T
    basis = np.eye(len(pred))
    trials = list(basis)
    for i, j in combinations(range(len(pred)), 2):
        d = a[:, i]-a[:, j]
        t = np.clip(-a[:, j] @ d / max(1e-24, d @ d), 0., 1.)
        trials.append(t*basis[i]+(1.-t)*basis[j])
    sol = np.linalg.lstsq(a[:, :-1]-a[:, -1:], -a[:, -1], rcond=None)[0]
    full = np.r_[sol, 1.-sol.sum()]
    if full.min() >= 0.:
        trials.append(full)
    return min(trials, key=lambda w: np.sum((a @ w)**2))


def estimate(grid, hole):
    """Use only visible data. Requires a complete 5-node rim surrounding the gap."""
    grid = np.asarray(grid, dtype=np.float64)
    if hole.dtype != bool or grid.shape != hole.shape+(3,) or not hole.any():
        raise ValueError("Expected a nonempty boolean hole matching the XYZ grid")
    if not valid(grid[~hole]).all() or ndi.binary_dilation(hole, iterations=4)[[0,-1]].any() or (
            ndi.binary_dilation(hole, iterations=4)[:, [0,-1]].any()):
        raise ValueError("Use one isolated gap with a complete 5-node rim")
    wide = ndi.binary_dilation(hole, iterations=2)
    known = wide & ~hole
    orders = (1, 2, 3)
    pred = np.array([interpolate(grid, wide, n)[known[wide]] for n in orders])
    weights = simplex(pred, grid[known])
    candidates = np.array([interpolate(grid, hole, n) for n in orders])
    proposal = np.einsum("i,ijk->jk", weights, candidates)
    return proposal, weights, candidates


def safety(filled, hole):
    """Reject implausible stretch and local reversals. This cannot detect sheet jumps."""
    if not valid(filled).all():
        return False, "invalid coordinates"
    faces, edges, ref = [], [], []
    for ax in [0, 1]:
        delta = np.diff(filled, axis=ax)
        length = np.linalg.norm(delta, axis=-1)
        near = np.take(hole, range(hole.shape[ax]-1), axis=ax) | np.take(
            hole, range(1, hole.shape[ax]), axis=ax)
        edges.append(length[near])
        ref.append(np.median(length[~near]))
        faces.append(delta)
    for length, scale in zip(edges, ref):
        if scale <= 0 or length.min() < .5*scale or length.max() > 1.6*scale:
            return False, "edge length"
    dy, dx = faces
    tri1 = np.cross(dx[:-1], dy[:, :-1])
    tri2 = np.cross(dx[1:], dy[:, 1:])
    changed = hole[1:,1:] | hole[:-1,1:] | hole[1:,:-1] | hole[:-1,:-1]
    for tri in (tri1, tri2):
        if np.min(np.linalg.norm(tri[changed], axis=-1)) < .25*np.prod(ref):
            return False, "collapsed face"
    if np.any((tri1[changed]*tri2[changed]).sum(-1) <= 0):
        return False, "flipped triangle"
    normal = tri1 + tri2
    for axis in (0, 1):
        a = np.swapaxes(normal, axis, 0)
        m = np.swapaxes(changed, axis, 0)
        if np.any(((a[1:]*a[:-1]).sum(-1) <= 0) & (m[1:] | m[:-1])):
            return False, "fold"
    return True, "passed"
