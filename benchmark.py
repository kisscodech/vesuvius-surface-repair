"""Deterministic masked recovery on entire scroll inventories held out of development."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

import atlas
from collar import valid, estimate, safety

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
DEV = {"PHerc0306", "PHerc0800"}
METHODS = ["harmonic", "biharmonic", "triharmonic", "collar", "villa"]


def rank(name):
    return hashlib.sha256(name.encode()).hexdigest()


def locate(grid, r):
    margin = r+5
    # Distance from any missing node including the exterior.
    good = ndi.minimum_filter(valid(grid).astype(np.uint8), size=2*margin+1,
                              mode="constant", cval=0)
    y, x = np.where(good)
    if not len(y):
        return None
    k = np.argmin((2*y-grid.shape[0]+1)**2 + (2*x-grid.shape[1]+1)**2)
    return int(y[k]), int(x[k])


def cases(dev, limit=36):
    # Keep only the highest-ranked eligible patches in memory.
    by_group = defaultdict(dict)
    for shard in atlas.SHARDS:
        if dev and shard == 12:
            continue
        for meta, grid in atlas.rows(shard):
            group = meta['scroll'][:9]
            if (group in DEV) != dev:
                continue
            items = by_group[group]
            key = rank(meta['id'])
            if key in items or (len(items) >= limit and key >= max(items)):
                continue
            items[key] = meta, grid
            if len(items) > limit:
                del items[max(items)]
    for group, items in sorted(by_group.items()):
        n = 0
        for key, (meta, grid) in sorted(items.items()):
            r = (3, 6, 10)[n % 3]
            loc = locate(grid, r)
            if loc is None:
                # Do not silently resample another patch if a rank fails.
                raise RuntimeError(f"No eligible square in {meta['id']}, enlarge rank pool")
            yield group, meta, grid, *loc, r
            n += 1


def crop(grid, y, x, r):
    k = r+5
    ref = grid[y-k:y+k+1, x-k:x+k+1].astype(np.float64)
    yy, xx = np.ogrid[-k:k+1, -k:k+1]
    hole = (yy**2 + xx**2 <= r*r)
    return ref, hole


def predict(masked, hole, compare=True):
    fit, weights, base = estimate(masked, hole)
    result = dict(zip(METHODS, [*base, fit]))
    stats = {}
    if compare:
        from baseline import vc_objective_fill
        out, stats = vc_objective_fill(masked.copy(), hole.copy())
        if not np.array_equal(out[~hole], masked[~hole]):
            raise ValueError("Comparator moved fixed coordinates")
        result['villa'] = out[hole]
    result = {m: a.astype('f4').astype('f8') for m, a in result.items()}
    return result, weights, stats


def evaluate(ref, hole, vox, compare=True):
    masked = ref.copy()
    masked[hole] = np.nan
    pred, weights, stats = predict(masked, hole, compare)
    row = {'nodes': int(hole.sum()), 'um_per_voxel': float(vox)}
    row.update({f'w{n+1}': w for n, w in enumerate(weights)})
    row.update({f'vc_{k}': v for k, v in stats.items() if k in ('converged','iterations')})
    normal = np.cross(*np.gradient(ref, axis=(0,1)))[hole]
    norm = np.linalg.norm(normal, axis=1)
    if norm.min() < 1.e-8:
        raise ValueError('Degenerate reference surface')
    normal /= norm[:, None]
    for method, points in pred.items():
        if not np.isfinite(points).all():
            raise ValueError(f'{method} produced non-finite nodes')
        delta = (points-ref[hole])*vox
        full = masked.copy()
        full[hole] = points
        row[method+'_safe'] = safety(full, hole)[1]
        row[method+'_normal'] = np.mean(abs((delta*normal).sum(axis=1)))
        row[method+'_xyz'] = np.linalg.norm(delta, axis=1).mean()
        row[method+'_max'] = np.linalg.norm(delta, axis=1).max()
    return row


def report(rows, target="collar"):
    def col(name):
        return np.array([float(r[name]) for r in rows])
    for m in METHODS:
        if m+'_normal' not in rows[0]:
            continue
        normal, xyz = col(m+'_normal'), col(m+'_xyz')
        wins = np.count_nonzero(col(target+'_normal') < normal)
        print(f'{m:12} normal {np.median(normal):.4f}  p95 {np.percentile(normal,95):.4f}  '
              f'xyz {np.median(xyz):.4f}  {target} wins {wins}/{len(rows)}  '
              f'reject {sum(r[m+"_safe"]!="passed" for r in rows)}', flush=True)


def run(name, samples, compare=True):
    RESULTS.mkdir(exist_ok=True)
    rows = []
    tmp = RESULTS / (name+'.partial')
    with tmp.open('w', newline='', encoding='utf8') as fp:
        for group, meta, grid, y, x, r in samples:
            ref, hole = crop(grid, y, x, r)
            row = dict(group=group, id=meta['id'], row=y, col=x, radius=r)
            row.update(evaluate(ref, hole, float(meta['voxel_um']), compare))
            if not rows:
                writer = csv.DictWriter(fp, fieldnames=list(row))
                writer.writeheader()
            rows.append(row)
            writer.writerow(row)
            if len(rows)%12 == 0:
                print(name, group, len(rows), flush=True)
                fp.flush()
    if not rows:
        raise RuntimeError("Empty split")
    tmp.replace(RESULTS / (name+'.csv'))
    report(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('split', choices=['dev', 'test'])
    parser.add_argument('--screen', action='store_true', help='Development only, omit Villa objective')
    args = parser.parse_args()
    if args.screen and args.split != 'dev':
        parser.error('Screening is only allowed on development data')
    run(args.split+('-screen' if args.screen else ''), cases(args.split == 'dev'), not args.screen)
