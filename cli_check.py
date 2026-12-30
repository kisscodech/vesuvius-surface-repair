"""Repeat the exact held-out masks with the official Villa executable.

Restore each mask independently from the pinned source. Write only completed
rows, in completion order. Use the common key to join rows, never CSV order.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
import csv
import hashlib
from time import perf_counter

import numpy as np

import benchmark
import native
from villa_cli import native_fill, SHA256

KEY = ["group", "id", "row", "col", "radius"]
FIELDS = KEY + ["nodes", "um_per_voxel", "case_in_cell", "mask_sha256",
                "cli_normal", "cli_xyz", "cli_max", "cli_safe", "filled", "seconds",
                "known_input_max", "known_obj_max", "known_f32_max", "exe_sha256"]


def key(row):
    return tuple(str(row[k]) for k in KEY)


def jobs(split, source):
    folder = benchmark.RESULTS
    with (folder / f"{split}.csv").open(newline="", encoding="utf-8") as f:
        records = list(csv.DictReader(f))
        expected = {key(row): row for row in records}
    if not records or len(expected) != len(records):
        raise ValueError(f"Empty or repeated {split} cases")
    tracker = Counter()
    for group, meta, grid, row, col, radius in source:
        ref, mask = benchmark.crop(grid, row, col, radius)
        item = dict(group=group, id=meta["id"], row=row, col=col, radius=radius,
                    nodes=int(mask.sum()), um_per_voxel=float(meta["voxel_um"]))
        baseline = expected.pop(key(item))
        if (not benchmark.valid(ref).all() or
                (item["nodes"], item["um_per_voxel"]) !=
                (int(baseline["nodes"]), float(baseline["um_per_voxel"]))):
            raise ValueError(f"Mask mismatch for {item}")
        tracker[(group, radius)] += 1
        item["case_in_cell"] = tracker[(group, radius)]
        item["mask_sha256"] = hashlib.sha256(mask.tobytes()).hexdigest()
        yield split, item, ref, mask
    if expected:
        raise ValueError(f"{split} did not reproduce all baseline cases")


def score(job):
    split, item, ref, mask = job
    hidden = ref.copy()
    hidden[mask] = np.nan
    result, stats = native_fill(hidden, mask)
    if not np.array_equal(result[~mask], ref[~mask]) or not np.isfinite(result).all():
        raise ValueError(f"Changed anchors or invalid points for {item}")
    normal = np.cross(*np.gradient(ref, axis=(0, 1)))[mask]
    lengths = np.linalg.norm(normal, axis=1)
    if lengths.min() < 1.e-8:
        raise ValueError("Degenerate reference surface")
    normal /= lengths[:, None]
    delta = (result[mask] - ref[mask]) * item["um_per_voxel"]
    distance = np.linalg.norm(delta, axis=1)
    return split, dict(item, **stats, cli_normal=np.mean(abs((delta * normal).sum(axis=1))),
                       cli_xyz=distance.mean(), cli_max=distance.max(),
                       cli_safe=benchmark.safety(result, mask)[1], exe_sha256=SHA256)


def pending(split, source):
    planned = list(jobs(split, source))
    plan = {key(item): item for _, item, _, _ in planned}
    out = benchmark.RESULTS / f"cli-{split}.csv"
    completed = set()
    if out.exists() and out.stat().st_size:
        with out.open("r", newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            if reader.fieldnames != FIELDS:
                raise ValueError("Existing CSV columns do not match")
            for row in reader:
                k = key(row)
                if (k in completed or row["exe_sha256"] != SHA256 or
                        any(str(v) != row[field] for field, v in plan[k].items())):
                    raise ValueError("Existing results do not match this run")
                completed.add(k)
    print(split, "planned", len(planned), "already scored", len(completed), flush=True)
    return [job for job in planned if key(job[1]) not in completed]


def run(workers, limit):
    start = perf_counter()
    queue = pending("test", benchmark.cases(False)) + pending("native", native.samples())
    if limit:
        queue = [job for job in queue if job[1]["case_in_cell"] <= limit]
    queue.sort(key=lambda job: (job[1]["case_in_cell"], job[1]["radius"], job[1]["group"], job[0]))
    errors = 0
    with ExitStack() as stack:
        files, writers = {}, {}
        for split in ("native", "test"):
            path = benchmark.RESULTS / f"cli-{split}.csv"
            files[split] = stack.enter_context(path.open("a", newline="", encoding="utf-8"))
            writers[split] = csv.DictWriter(files[split], fieldnames=FIELDS)
            if not files[split].tell():
                writers[split].writeheader()
                files[split].flush()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(score, job): job[:2] for job in queue}
            for i, future in enumerate(as_completed(futures), 1):
                try:
                    split, record = future.result()
                except Exception as exc:
                    errors += 1
                    print("FAILED", futures[future], repr(exc), flush=True)
                    continue
                writers[split].writerow(record)
                files[split].flush()
                if i % 12 == 0 or i == len(queue):
                    print(f"{i}/{len(queue)} in {perf_counter()-start:.1f}s", flush=True)
    if errors:
        raise RuntimeError(f"{errors} missing evaluations. Rerun to retry.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--per-cell", type=int, default=0, help="0 for all cases")
    args = parser.parse_args()
    run(args.workers, args.per_cell)
