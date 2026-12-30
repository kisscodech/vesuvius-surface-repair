"""Check real-gap rims against other public segments in the same CT frame.

Only observed rim vertices enter matching. Self matches are positive controls.
Distances are exact for retained triangular faces through 10 voxels. Beyond
that radius the output is censored. No reference scan data are downloaded.
"""
from collections import Counter
import csv
from pathlib import Path
import math

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

import more
import repair
from villa_cli import native_fill

GROUPS = ("PHerc0009B", "PHerc0814")
LIMIT = 10.
OUT = Path(__file__).resolve().parent / "results/overlap.csv"


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def norm(a):
    return np.sqrt(dot(a, a))


def segment_d2(q, x, edge):
    p = q - x
    u = np.clip(dot(p, edge)/dot(edge, edge), 0., 1.)
    d = p - u[:, None]*edge
    return dot(d, d)


def triangle_distance(q, a, b, c):
    """Orthogonal projection to a face if inside, else nearest clamped edge."""
    ab, ac = b-a, c-a
    cross = np.cross(ab, ac)
    normal = cross/norm(cross)[:, None]
    aq = q-a
    u = dot(np.cross(aq, ac), normal)
    v = dot(np.cross(ab, aq), normal)
    interior = (u >= 0) & (v >= 0) & (u+v <= norm(cross))
    border = np.minimum.reduce([segment_d2(q, a, ab), segment_d2(q, a, ac),
                                segment_d2(q, b, c-b)])
    return np.where(interior, abs(dot(aq, normal)), np.sqrt(border)), normal


class Surface:
    def __init__(self, row):
        self.row = row
        self.grid = repair.load(more.DATA / row["local"]).astype(float)
        self.valid = repair.valid(self.grid)
        self.rc = np.argwhere(self.valid)
        self.tree = cKDTree(self.grid[self.valid])
        if not np.allclose(row["scale"], [.05, .05]):
            raise ValueError("Expected 20-voxel grid intervals for this comparison")
        self.step = 20.

    def rim(self, label, component):
        y0, x0, y1, x1 = component["bounds_rc"]
        patch = np.s_[y0-2:y1+2, x0-2:x1+2]
        hole = label[patch] == component["component"]
        ring = ndi.binary_dilation(hole) & ~hole
        p = self.grid[patch].copy()
        if hole.sum() != component["size"] or not self.valid[patch][ring].all():
            raise ValueError("Rim or mask mismatch")
        p[~self.valid[patch]] = np.nan
        y, x = np.where(ring)
        center = p[ring]

        def tangent(lo, hi):
            lo = np.where(np.isnan(lo), center, lo)
            hi = np.where(np.isnan(hi), center, hi)
            return hi-lo

        a = tangent(p[y-1, x], p[y+1, x])
        b = tangent(p[y, x-1], p[y, x+1])
        cross = np.cross(a, b)
        unit = np.divide(cross, norm(cross)[:, None], out=np.zeros_like(cross),
                         where=norm(cross)[:, None] > 1.e-9)
        return center, unit, np.column_stack((y+y0-2, x+x0-2))

    def match(self, q):
        # Every face has one grid corner with two axis-aligned neighbors.
        # The length limit on each leg bounds the distance from that corner
        # to any point inside the triangle, even when the mesh is curved.
        span = 1.6*self.step
        hits = self.tree.query_ball_point(q, LIMIT+span)
        counts = np.array([len(s) for s in hits])
        dist = np.full(len(q), np.inf)
        normals = np.zeros_like(q)
        where = np.full((len(q), 2), np.nan)
        if not counts.sum():
            return dist, normals, where
        at = np.repeat(np.arange(len(q)), counts)
        r, c = self.rc[np.concatenate(hits).astype(int)].T
        for sign in (1, -1):
            keep = ((r+sign >= 0) & (r+sign < self.grid.shape[0])
                    & (c+sign >= 0) & (c+sign < self.grid.shape[1]))
            i, j, idx = r[keep], c[keep], at[keep]
            a = self.grid[i, j]
            b = self.grid[i+sign, j]
            d = self.grid[i, j+sign]
            leg1, leg2 = norm(b-a), norm(d-a)
            ok = (self.valid[i+sign, j] & self.valid[i, j+sign]
                  & (leg1 >= self.step*.5) & (leg2 >= self.step*.5)
                  & (leg1 <= span) & (leg2 <= span)
                  & (norm(np.cross(b-a, d-a)) > .25 * self.step**2))
            idx = idx[ok]
            if not idx.size:
                continue
            delta, n = triangle_distance(q[idx], a[ok], b[ok], d[ok])
            order = np.lexsort((delta, idx))
            first = order[np.r_[True, np.diff(idx[order]) != 0]]
            take = first[(delta[first] < dist[idx[first]]) & (delta[first] <= LIMIT)]
            dist[idx[take]] = delta[take]
            normals[idx[take]] = n[take]
            where[idx[take]] = np.column_stack((i[ok][take], j[ok][take])) + sign/3
        return dist, normals, where


def compare(source, component, target, rim):
    q, n, _ = rim
    d, m, _ = target.match(q)
    cos = dot(n, m)

    def agree(distance, degrees):
        close = d < distance
        threshold = math.cos(math.radians(degrees))
        return int(max((close & (cos >= threshold)).sum(), (close & (cos <= -threshold)).sum()))

    both = agree(2., 20)
    relaxed = agree(4., 30)
    return dict(group=source.row["group"], frame=source.row["frame"],
                source=source.row["id"], component=component["component"],
                target=target.row["id"], nodes=component["size"], rim=len(q),
                rim_normals=int((norm(n) > .9).sum()), within_2=int((d < 2.).sum()),
                within_4=int((d < 4.).sum()), within_10=int((d <= 10.).sum()),
                same_normal_2=both, same_normal_4=relaxed,
                median_vox=round(float(np.median(d)), 5) if np.median(d) <= LIMIT else "",
                primary=bool(both >= .8*len(d)), relaxed=bool(relaxed >= .8*len(d)))


def coherent_patch(match, target, rim):
    """Accept only a compact, continuous UV correspondence on the observed rim."""
    q, n, rc = rim
    d, m, tc = target.match(q)
    threshold, degrees = (2., 20.) if match["primary"] else (4., 30.)
    sign = max((1, -1), key=lambda s: ((d < threshold) & (
        s*dot(n,m) >= math.cos(math.radians(degrees)))).sum())
    keep = (d < threshold) & (sign*dot(n,m) >= math.cos(math.radians(degrees)))
    src = np.column_stack((rc[keep], np.ones(keep.sum())))
    dst = tc[keep]
    affine = np.linalg.lstsq(src, dst, rcond=None)[0]
    residual = float(norm(src @ affine - dst).max())
    match["max_uv_residual"] = round(residual, 5)
    if residual > 1.:
        match["coverage"] = "inconsistent UV correspondence"
        return None
    low = np.floor(dst.min(axis=0)).astype(int)-2
    high = np.ceil(dst.max(axis=0)).astype(int)+3
    a, b = low
    u, v = high
    match["target_box_rc"] = f"{a} {b} {u} {v}"
    if (low < 0).any() or (high > target.valid.shape).any() or not target.valid[a:u,b:v].all():
        match["coverage"] = "missing target nodes"
        return None
    area = target.grid[a:u,b:v]
    if not continuous(area) or not continuous(area[:,::-1]):
        match["coverage"] = "target geometry warning"
        return None
    match["coverage"] = "continuous"
    return area


def continuous(patch):
    """Screen every target face before measuring the unknown region."""
    dy, dx = np.diff(patch, axis=0), np.diff(patch, axis=1)
    for side in (dy, dx):
        length = np.linalg.norm(side, axis=-1)
        if length.min() < 10. or length.max() > 32.:
            return False
    a = np.cross(dy[:,:-1], dx[:-1])
    b = np.cross(dy[:,1:], dx[1:])
    if min(np.linalg.norm(n, axis=-1).min() for n in (a,b)) <= 100.:
        return False
    adjacent = [(a,b), (a[:,1:],b[:,:-1]), (a[1:],b[:-1])]
    return all(np.all((u*v).sum(-1) > 0) for u,v in adjacent)


def distance_to_patch(points, patch):
    """Every triangle in the fixed target patch, without distance truncation."""
    p, u, v, w = [a.reshape(-1,3) for a in (patch[:-1,:-1], patch[1:,:-1],
                                           patch[:-1,1:], patch[1:,1:])]
    a, b, c = np.vstack((p, w)), np.vstack((u, v)), np.vstack((v, u))
    border = np.concatenate([patch[0], patch[1:,-1], patch[-1,-2::-1], patch[-2:0:-1,0]])
    edges = np.roll(border, -1, axis=0) - border
    distances = []
    for q in points:
        distance = triangle_distance(q[None], a, b, c)[0].min()
        if np.min(segment_d2(q[None], border, edges)) <= (distance+1.e-7)**2:
            raise ValueError("Closest point lies on the crop boundary")
        distances.append(distance)
    return np.asarray(distances)


def score_interior(source, labels, component, patch, row):
    """Run the locked repair and actual CLI only after fixing the target patch."""
    y, x, u, v = component["bounds_rc"]
    area = np.s_[y-5:u+5, x-5:v+5]
    masked = source.grid[area].copy()
    hole = labels[area] == component["component"]
    masked[hole] = np.nan
    collar, _, linear = repair.estimate(masked, hole)
    cli, _ = native_fill(masked, hole)
    predictions = dict(collar=collar, cli=cli[hole], harmonic=linear[0],
                       biharmonic=linear[1], triharmonic=linear[2])
    scores = {}
    for name, xyz in predictions.items():
        p = xyz.astype("f4").astype(float)
        scores[name] = distance_to_patch(p, patch)
        row[name+"_mean_vox"] = float(scores[name].mean())
        row[name+"_median_vox"] = float(np.median(scores[name]))
        row[name+"_p95_vox"] = float(np.percentile(scores[name],95))
        row[name+"_mean_um"] = row[name+"_mean_vox"]*source.row["voxel_um"]
        row[name+"_flipped_mean_vox"] = float(distance_to_patch(p, patch[:,::-1]).mean())
    row["collar_closer"] = int(np.sum(scores["collar"] < scores["cli"]))
    print(row["source"], row["component"], "against", row["target"],
          "collar", row["collar_mean_um"], "CLI", row["cli_mean_um"])
    nodes = []
    for k, (r, c) in enumerate(np.argwhere(hole)):
        rec = {key: row[key] for key in ("group", "frame", "source", "component", "target", "primary")}
        rec.update(row=r+y-5, col=c+x-5)
        rec.update({name+"_vox": distances[k] for name, distances in scores.items()})
        nodes.append(rec)
    return nodes


def run():
    # Sanity check for face interiors, edges, and exterior vertex projection.
    points = np.array([[.25, .25, 1.], [.8, .8, 0.], [-1., -2., 0.]])
    zero = np.zeros_like(points)
    np.testing.assert_allclose(triangle_distance(points, zero, zero+[1,0,0], zero+[0,1,0])[0],
                               [1., .6/math.sqrt(2), math.sqrt(5)])
    rows = more.verify()
    pairs, controls, nodes = [], [], []
    for group in GROUPS:
        meshes = [Surface(row) for row in rows if row["group"] == group]
        if len({m.row["frame"] for m in meshes}) != 1:
            raise ValueError("Mesh frames differ")
        for source in meshes:
            labels, _ = ndi.label(~source.valid, np.ones((3,3)))
            for gap in source.row["passed"]:
                rim = source.rim(labels, gap)
                for target in meshes:
                    test = compare(source, gap, target, rim)
                    (controls if source is target else pairs).append(test)
                    if source is not target and test["relaxed"]:
                        patch = coherent_patch(test, target, rim)
                        if patch is not None:
                            nodes.extend(score_interior(source, labels, gap, patch, test))
    if len(pairs) != 395 or len(controls) != 79:
        raise ValueError("Expected 79 gaps and five candidate reference meshes per gap")
    if not all(r["primary"] for r in controls):
        raise ValueError("A self-match failed")
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in pairs for k in r)))
        writer.writeheader()
        writer.writerows(pairs + controls)
    if nodes:
        with OUT.with_name("overlap-nodes.csv").open("w", newline="", encoding="utf8") as f:
            writer = csv.DictWriter(f, fieldnames=list(nodes[0]))
            writer.writeheader()
            writer.writerows(nodes)
    for name, group in [("other", pairs), ("self", controls)]:
        print(name, Counter((s["group"], s["primary"], s["relaxed"]) for s in group))
    return pairs


if __name__ == "__main__":
    run()
