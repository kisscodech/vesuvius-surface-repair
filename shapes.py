"""Transfer observed PHerc1447 mask silhouettes to complete native mesh regions.

Post hoc secondary test, distinct from native.py. No fitting to actual missing
coordinates, no rotations or resizing. All input files are already local.
"""
import csv
import numpy as np
from scipy import ndimage as ndi

import benchmark
import native
from collar import safety, valid
from villa_cli import native_fill

SOURCE = "PHerc1447"
SEED = 30
PAD = 5


def templates():
    """Find isolated 8-connected invalid components with a full 5-node rim."""
    labels, _ = ndi.label(~valid(native.read(SOURCE)), structure=np.ones((3, 3), bool))
    out = []
    for number, (y, x) in enumerate(ndi.find_objects(labels), start=1):
        if min(y.start, x.start, labels.shape[0]-y.stop, labels.shape[1]-x.stop) < PAD:
            continue
        box = labels[y.start-PAD:y.stop+PAD, x.start-PAD:x.stop+PAD]
        if np.any((box != number) & (box != 0)):
            continue
        mask = box == number
        bits = "/".join("".join(str(int(a)) for a in row) for row in mask[PAD:-PAD, PAD:-PAD])
        metadata = dict(source=SOURCE, component=number, source_row=y.start,
                        source_col=x.start, height=y.stop-y.start, width=x.stop-x.start,
                        pad=PAD, mask=bits)
        out.append((metadata, mask))
    if len(out) != 10:
        raise ValueError(f"Expected 10 isolated masks, found {len(out)}")
    return sorted(out, key=lambda pair: (-pair[1].size, pair[0]["component"]))


def excluded():
    """Block the entirety of every crop in the native transfer protocol."""
    used = {}
    for name, _, grid, y, x, r in native.samples():
        if name not in used:
            used[name] = np.zeros(grid.shape[:2], dtype=bool)
        d = r+5
        used[name][y-d:y+d+1, x-d:x+d+1] = True
    return used


def possible(ok, h, w):
    """Return top-left corners of all complete h by w boxes, in row-major order."""
    counts = np.pad((~ok).astype(np.int64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    blocked = counts[h:, w:]-counts[h:, :-w]-counts[:-h, w:]+counts[:-h, :-w]
    return np.argwhere(blocked == 0)


def samples():
    native.check()
    masks = templates()
    blocked = excluded()
    for name, (prefix, vox) in native.PREFIXES.items():
        if name == SOURCE:
            continue
        rng = np.random.default_rng(SEED)
        grid = native.read(name)
        ok = valid(grid) & ~blocked[name]
        for meta, mask in masks:
            h, w = mask.shape
            windows = possible(ok, h, w)
            if not len(windows):
                raise ValueError(f"No valid location for {name} component {meta['component']}")
            index = int(rng.integers(len(windows)))
            y, x = windows[index]
            crop = np.s_[y:y+h, x:x+w]
            if not ok[crop].all() or blocked[name][crop].any():
                raise ValueError("Invalid or overlapping crop")
            ok[crop] = False
            row = dict(group=name, id=prefix.split("-")[0], row=int(y+PAD), col=int(x+PAD),
                       seed=SEED, candidates=len(windows), draw=index, **meta)
            yield row, grid[crop].astype(np.float64), mask, vox


def cli_scores(ref, hole, vox):
    """Mirror benchmark.evaluate after running the installed converter."""
    hidden = ref.copy()
    hidden[hole] = np.nan
    out, diagnostics = native_fill(hidden, hole)
    if not np.array_equal(out[~hole], ref[~hole]) or not np.isfinite(out).all():
        raise ValueError("CLI changed a known point or returned nonfinite coordinates")
    normal = np.cross(*np.gradient(ref, axis=(0, 1)))[hole]
    normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    delta = (out[hole]-ref[hole])*vox
    mag = np.linalg.norm(delta, axis=-1)
    return dict(cli_safe=safety(out, hole)[1], cli_normal=np.mean(abs((delta*normal).sum(1))),
                cli_xyz=mag.mean(), cli_max=mag.max(), cli_filled=diagnostics["filled"],
                cli_known_f32_max=diagnostics["known_f32_max"])


def summarize(rows):
    print(f"{len(rows)} hides. Lower error is better. All distances in micrometers.")
    benchmark.report(rows)
    measured = {m: np.array([row[m+"_normal"] for row in rows])
                for m in benchmark.METHODS+["cli"]}
    for group in ["all", *sorted(set(row["group"] for row in rows))]:
        idx = np.array([group == "all" or row["group"] == group for row in rows])
        c, b = measured["collar"][idx], measured["cli"][idx]
        print(group, f"collar {np.median(c):.4f}, CLI {np.median(b):.4f}, "
                     f"wins/ties/losses {(c<b).sum()}/{(c==b).sum()}/{(c>b).sum()}, "
                     f"median paired gain {np.median(b-c):.4f}")
    print(f'CLI p95 {np.percentile(measured["cli"], 95):.4f}, '
          f'XYZ {np.median([r["cli_xyz"] for r in rows]):.4f}, '
          f'rejected {sum(r["cli_safe"]!="passed" for r in rows)}')


def run():
    rows = []
    for row, ref, hole, vox in samples():
        row.update(benchmark.evaluate(ref, hole, vox, compare=True))
        row.update(cli_scores(ref, hole, vox))
        row["reference_safe"] = safety(ref, hole)[1]
        rows.append(row)
        if len(rows) % 10 == 0:
            print(row["group"], len(rows), flush=True)
    if len(rows) != 50:
        raise ValueError("Incomplete mask transfer")
    benchmark.RESULTS.mkdir(exist_ok=True)
    target = benchmark.RESULTS / "shapes.csv"
    partial = target.with_suffix(".partial")
    with partial.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(target)
    summarize(rows)


if __name__ == "__main__":
    run()
