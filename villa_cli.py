"""Run the official Villa geometry inpaint on a masked, disposable tifxyz patch.

The 583a11a vc_tifxyz2obj exporter calls inpaintSurfaceHoles directly. Its
normalized texture coordinates encode (column, row) without a vertical flip.
Input and output stay in the original scan coordinates. The exporter prints
six decimal places, which can recover float32 exactly at typical scan offsets.
"""
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from time import perf_counter

import numpy as np
import tifffile


HERE = Path(__file__).resolve().parent
EXE = HERE.parent / "tools/VC3D/583a11a/VC3D-583a11a-2026-12-29-win64/bin/vc_tifxyz2obj.exe"
if os.environ.get("VILLA_TIFXYZ2OBJ"):
    EXE = Path(os.environ["VILLA_TIFXYZ2OBJ"]).resolve()
SHA256 = "520f64fe7d363de6e428ee25272e357941937f59787b0f3d5fa37d66126c8fd3"


@lru_cache(maxsize=1)
def _checked_exe(size, mtime_ns):
    with EXE.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256:
            raise ValueError("Unrecognized vc_tifxyz2obj build")
    return str(EXE)


def _write_patch(root, points, hole):
    root.mkdir()
    known = points[~hole]
    meta = {"format": "tifxyz", "type": "seg", "uuid": "patch", "scale": [1., 1.],
            "bbox": [known.min(0).tolist(), known.max(0).tolist()]}
    (root / "meta.json").write_text(json.dumps(meta, allow_nan=False), encoding="ascii")
    for axis, name in enumerate("xyz"):
        tifffile.imwrite(root / f"{name}.tif", np.ascontiguousarray(points[..., axis]),
                         photometric="minisblack", metadata=None)


def _decode(path, shape):
    # Faces, normal vectors and vertices are interspersed. v and vt ordinals
    # match, but vertex order need not be row-major. Require a complete grid.
    with path.open("r", encoding="ascii") as f:
        rows = [s for s in f if s.startswith(("v ", "vt "))]
    height, width = shape
    xyz = np.fromstring(" ".join(s[2:] for s in rows if s.startswith("v ")), sep=" ")
    uv = np.fromstring(" ".join(s[3:] for s in rows if s.startswith("vt ")), sep=" ")
    if (xyz.size != 3*height*width or uv.size != 2*height*width or
            not np.isfinite(xyz).all() or not np.isfinite(uv).all()):
        raise ValueError("Missing, nonfinite or extra OBJ coordinates")
    pixels = uv.reshape(-1, 2) * (width - 1, height - 1)
    nearest = np.rint(pixels).astype(np.intp)
    if np.max(abs(pixels - nearest)) > 1.e-3:
        raise ValueError("Unexpected UV discretization")
    col, row = nearest.T
    linear = np.ravel_multi_index((row, col), shape)
    if np.unique(linear).size != height*width:
        raise ValueError("Duplicate OBJ grid locations")
    out = np.empty((height, width, 3), dtype=np.float64)
    out[row, col] = xyz.reshape(-1, 3)
    return out


def native_fill(grid, hole):
    """Return (filled float64 XYZ, diagnostics). Require a fully masked interior."""
    start = perf_counter()
    grid = np.asarray(grid, dtype=np.float64)
    hole = np.asarray(hole)
    if (hole.dtype != bool or hole.ndim != 2 or grid.shape != (*hole.shape, 3)
            or not hole.any() or hole[[0, -1]].any() or hole[:, [0, -1]].any()):
        raise ValueError("Expected a nonempty interior boolean hole in a 2D XYZ grid")
    if (not np.isnan(grid[hole]).all() or not np.isfinite(grid[~hole]).all()
            or (grid[~hole] < 0).any()):
        raise ValueError("Only NaNs may occupy the mask. Other XYZ must be valid scan coordinates.")
    info = EXE.stat()
    exe = _checked_exe(info.st_size, info.st_mtime_ns)
    points = grid.astype(np.float32)
    points[hole] = -1
    with tempfile.TemporaryDirectory(prefix="vc-inpaint-", dir=HERE) as directory:
        root = Path(directory)
        _write_patch(root / "patch.tifxyz", points, hole)
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", OMP_WAIT_POLICY="passive")
        proc = subprocess.run([exe, "patch.tifxyz", "out.obj", "--inpaint", "--normalize-uv"],
                              cwd=root, stdin=subprocess.DEVNULL, capture_output=True, timeout=120, env=env,
                              text=True, encoding="utf-8", errors="replace",
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        match = re.search(r"inpainted (\d+) invalid surface cell", proc.stderr)
        if proc.returncode or not match or int(match[1]) != hole.sum():
            raise RuntimeError(f"Native fill failed ({proc.returncode}): {proc.stdout} {proc.stderr}")
        decoded = _decode(root / "out.obj", hole.shape)
    obj_error = float(abs(decoded[~hole] - points[~hole]).max())
    if obj_error > 5.01e-7 or (decoded[hole, 0] == -1).any():
        raise ValueError(f"Unexpected decoded geometry or OBJ rounding ({obj_error})")
    rounded = decoded.astype(np.float32)
    result = grid.copy()
    result[hole] = rounded[hole]
    stats = dict(filled=int(hole.sum()), seconds=perf_counter() - start,
                 known_input_max=float(abs(grid[~hole] - points[~hole]).max()),
                 known_obj_max=obj_error,
                 known_f32_max=float(abs(rounded[~hole] - points[~hole]).max()))
    return result, stats


if __name__ == "__main__":
    from itertools import islice
    import benchmark
    for group, meta, grid, y, x, r in islice(benchmark.cases(True), 6):
        ref, mask = benchmark.crop(grid, y, x, r)
        hidden = ref.copy()
        hidden[mask] = np.nan
        output, diagnostics = native_fill(hidden, mask)
        if not np.array_equal(output[~mask], hidden[~mask]) or not np.isfinite(output).all():
            raise ValueError("Invalid native output")
        print(group, meta["id"], r, json.dumps(diagnostics), flush=True)
