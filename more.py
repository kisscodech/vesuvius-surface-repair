"""Find additional true gaps in a bounded sample of public tifxyz meshes.

No CT or render downloads. The 30 December 2026 catalog pairs the transformed
coordinates with their target-volume records for a separate raw scan check.
https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/metadata.min.json

The pinned data/extra/manifest.json alone suffices to re-fetch and verify the
original meshes. Rebuilding the manifest also needs the local catalog snapshot.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
from threading import Lock
from urllib.request import urlopen

import numpy as np
import native
import repair

HERE = Path(__file__).resolve().parent
CAT = HERE.parent / "joins/private/vc3d-metadata.min.json.gz"
CAT_HASH = "4296fa0b2d5a50808dd8ec4b371de4781d1c45eae20fe46db33f48e7d3c7e264"
SOURCE_HASH = "38d4129bc8dd0836097ffcb0ddc7302bac426f9ca0d0f8288e66c57b7982e8ed"
DATA = HERE / "data/extra"
MANIFEST = DATA / "manifest.json"
MAX_BYTES = 100_000_000
FRAMES = {
    "PHerc0009B": "20250521125136",
    "PHerc0800": "20250521135224",
    "PHerc0841": "20250821151531",
    "PHerc0814": "20250804134230",
    "PHerc1667": "20251217075048",
    "PHerc0139": "20250728140407",
}


def origin(record, prefix, suffix):
    match, = [o for o in record["origins"] if {"url": "s3://vesuvius-challenge-open-data"}
              in o["access_roots"]]
    path = match["path"]
    if not (path.startswith(prefix) and path.endswith(suffix)) or ".." in path:
        raise ValueError(path)
    return native.BASE + path


def inventory():
    if repair.digest(CAT) != CAT_HASH:
        raise ValueError("This survey requires the pinned catalog")
    samples = json.loads(gzip.decompress(CAT.read_bytes()))["samples"]
    for group, frame in FRAMES.items():
        sample = samples[group]
        volume = sample["volumes"][frame]
        ct, = [d for d in volume["data"] if d["type"] == "ome-zarr"]
        url = origin(ct, f"{group}/volumes/{frame}-", ".zarr/")
        count = 0
        for sid, segment in sorted(sample["segments"].items()):
            items = [s for s in segment["data"] if s["type"] == "tifxyz-transformed"
                     and s["parameters"]["target_volume"] == frame
                     and "superseded_by" not in s.get("properties", {})]
            if not items:
                continue
            mesh, = items
            base = origin(mesh, f"{group}/segments/{segment['long_id']}/mesh/{sid}-on-{frame}-",
                          ".tifxyz/")
            if group in native.PREFIXES and base.endswith(native.PREFIXES[group][0]+".tifxyz/"):
                continue
            yield dict(group=group, id=sid, frame=frame, scan=volume["scan_id"],
                       voxel_um=volume["properties"]["pixel_size_um"], ct=url, mesh=base,
                       local=f"{group}-{sid}.tifxyz", license=volume["properties"].get("license"))
            count += 1
            if count == 6:
                break


class Budget:
    def __init__(self):
        self.used = sum(p.stat().st_size for p in DATA.glob("*.tifxyz/*"))
        self.lock = Lock()

    def receive(self, item, name):
        target = DATA / item["local"] / name
        if target.exists():
            return repair.digest(target)
        with urlopen(item["mesh"] + name, timeout=35) as response:
            length = int(response.headers["Content-Length"])
            with self.lock:
                if self.used + length > MAX_BYTES:
                    raise OverflowError("Reached mesh transfer limit")
                self.used += length
            buf = response.read(length)
            if len(buf) != length:
                raise ValueError("Short read")
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_bytes(buf)
        return hashlib.sha256(buf).hexdigest()


def analyze(row):
    folder = DATA / row["local"]
    for file in native.FILES:
        if repair.digest(folder / file) != row["sha256"][file]:
            raise ValueError(f"Digest mismatch for {folder} {file}")
    meta = json.loads((folder / "meta.json").read_text())
    if meta["format"] != "tifxyz" or not np.all(np.array(meta["scale"]) > 0):
        raise ValueError(f"Bad metadata for {folder}")
    grid = repair.load(folder)
    proposed, edits, details = repair.proposals(grid)
    passed = [d.copy() for d in details if d["status"] == "passed"]
    for d in passed:
        y, x, yy, xx = d["bounds_rc"]
        area = np.s_[y:yy, x:xx]
        pts = proposed[area][edits[area] == 1]
        if len(pts) != d["size"]:
            raise ValueError("Component size mismatch")
        d["center_xyz"] = pts.mean(axis=0, dtype=np.float64).tolist()
    return dict(shape=list(grid.shape[:2]), scale=meta["scale"], bytes=sum(
        (folder / k).stat().st_size for k in native.FILES),
        statuses=dict(Counter(d["status"] for d in details)), passed=passed)


def checked_records():
    saved = json.loads(MANIFEST.read_text(encoding="utf8"))
    if saved["catalog_sha256"] != CAT_HASH:
        raise ValueError("Catalog snapshot mismatch")
    records = saved["records"]
    keys = ("group", "id", "frame", "scan", "voxel_um", "ct", "mesh", "local", "license", "sha256")
    sources = [{key: row[key] for key in keys} for row in records]
    digest = hashlib.sha256(json.dumps(sources, sort_keys=True).encode("utf8")).hexdigest()
    if digest != SOURCE_HASH:
        raise ValueError("The 32 source frames or mesh hashes changed")
    return records


def verify():
    records = checked_records()
    for row in records:
        check = analyze(row)
        for field in ["shape", "scale", "bytes", "statuses"]:
            if check[field] != row[field]:
                raise ValueError(f"Discrepancy in {field}")
        def labels(items):
            return [(d["component"], d["size"], d["bounds_rc"]) for d in items]
        if labels(check["passed"]) != labels(row["passed"]):
            raise ValueError("Different accepted components")
        for new, old in zip(check["passed"], row["passed"], strict=True):
            if not np.allclose(new["center_xyz"], old["center_xyz"], atol=.01, rtol=0):
                raise ValueError("Different proposal center")
    return records


def survey():
    records = []
    budget = Budget()
    planned = checked_records() if MANIFEST.exists() else list(inventory())
    with ThreadPoolExecutor(4) as pool:
        for item in planned:
            hashes = dict(zip(native.FILES, pool.map(lambda f: budget.receive(item, f), native.FILES)))
            if "sha256" in item and hashes != item["sha256"]:
                raise ValueError(f"Source mismatch for {item['local']}")
            item["sha256"] = hashes
            item.update(analyze(item))
            records.append(item)
            print(item["local"], budget.used, item["shape"], len(item["passed"]),
                  [(a["component"], a["size"]) for a in item["passed"][:10]], flush=True)
    if not MANIFEST.exists():
        report = dict(catalog_sha256=CAT_HASH, records=records)
        draft = MANIFEST.with_suffix(".partial")
        draft.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
        draft.replace(MANIFEST)
    return verify()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    records = survey() if args.fetch else verify()
    print(len(records), "meshes", sum(r["bytes"] for r in records), "bytes")
    print(Counter({g: sum(len(r["passed"]) for r in records if r["group"] == g) for g in FRAMES}))
