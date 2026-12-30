"""Produce a separate, provisional tifxyz mesh for inspection. Source is never edited."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import numpy as np
from scipy import ndimage as ndi
import tifffile
from collar import estimate, safety, valid


def proposals(grid, selected=None):
    """8-connected components. All fits use the unmodified input, never a previous repair."""
    missing = ~valid(grid)
    labels, n = ndi.label(missing, np.ones((3,3)))
    if selected is not None:
        if selected.shape != missing.shape or np.any(selected & ~missing):
            raise ValueError("Selection must match dimensions and mark only absent nodes")
    updated = grid.copy()
    edits = np.zeros(missing.shape, np.uint8)
    report = []
    for i, region in enumerate(ndi.find_objects(labels), 1):
        y, x = region
        local = labels[region] == i
        count = int(local.sum())
        info = dict(component=i, bounds_rc=[y.start,x.start,y.stop,x.stop], size=count)
        report.append(info)
        if selected is not None and not selected[region][local].all():
            info['status'] = 'not wholly selected'
            continue
        if min(y.start, x.start, len(grid)-y.stop, grid.shape[1]-x.stop) < 5:
            info['status'] = 'edge or incomplete rim'
            continue
        if count > 320 or max(y.stop-y.start, x.stop-x.start) > 21:
            info['status'] = 'outside size limits'
            continue
        box = np.s_[y.start-5:y.stop+5, x.start-5:x.stop+5]
        hole = labels[box] == i
        if (missing[box] & ~hole).any():
            info['status'] = 'neighboring gaps'
            continue
        patch = grid[box].copy()
        patch[hole] = np.nan
        coords, weights, candidates = estimate(patch, hole)
        patch[hole] = coords
        ok, detail = safety(patch, hole)
        info.update(weights=weights.tolist(), status=detail,
                    max_deviation_from_harmonic_vox=float(np.linalg.norm(patch[hole]-candidates[0], axis=1).max()))
        if ok:
            updated[box][hole] = patch[hole]
            edits[box][hole] = 1
    assert len(report) == n
    assert np.array_equal(updated[edits==0], grid[edits==0], equal_nan=True)
    return updated, edits, report


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    channels = []
    for c in 'xyz':
        file = path / (c+'.tif')
        try:
            a = tifffile.imread(file)
        except ValueError as exc:
            if 'LZW' not in str(exc):
                raise
            from PIL import Image
            with Image.open(file) as im:
                if im.mode != 'F' or im.n_frames != 1:
                    raise ValueError("Expected a single float32 image")
                a = np.asarray(im).copy()
        channels.append(a)
    if not all(a.ndim == 2 and a.dtype == np.float32 for a in channels):
        raise ValueError("Expected single-plane float32 tifxyz channels")
    return np.stack(channels, -1)


def export(source, destination, selection=None, *, ct=None, tiles=False):
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if destination.exists() or source in destination.parents or destination in source.parents:
        raise ValueError("Choose a new output directory separate from the input")
    files = ['x.tif', 'y.tif', 'z.tif', 'meta.json']
    if any(f.is_file() and f.name.lower() not in files for f in source.iterdir()):
        raise ValueError("Only four-file tifxyz inputs are supported. Extra masks or sidecars need review.")
    hashes = {f: digest(source/f) for f in files}
    meta = json.loads((source/'meta.json').read_text(encoding='utf8'))
    scale = np.asarray(meta.get('scale'), dtype=float)
    if meta.get('format') != 'tifxyz' or scale.shape != (2,) or not np.all(np.isfinite(scale) & (scale>0)):
        raise ValueError("Expected tifxyz metadata and two positive scale values")
    grid = load(source)
    if not valid(grid).any():
        raise ValueError("No valid input nodes")
    selected = None if selection is None else tifffile.imread(selection) != 0
    out, edits, report = proposals(grid, selected)
    if ct is not None:
        if not np.allclose(scale, .05):
            raise ValueError("CT guidance is calibrated for 20-voxel grid spacing only")
        from guided import apply_to_components
        apply_to_components(grid, out, edits, report, ct, tiles)
    if not np.array_equal(out[edits==0], grid[edits==0], equal_nan=True):
        raise RuntimeError("An unselected point moved")
    kept = out[valid(out)]
    name = destination.name+'.tifxyz'
    newmeta = dict(format='tifxyz', type='seg', scale=scale.tolist(), uuid=destination.name,
                   bbox=[kept.min(axis=0).tolist(), kept.max(axis=0).tolist()])
    log = dict(provisional=True, ct_guided=ct is not None, input_hashes=hashes,
               selection_sha256=None if selection is None else digest(Path(selection)),
               changed_nodes=int(edits.sum()), components=report)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        root = Path(temp)/'export'
        patch = root/name
        patch.mkdir(parents=True)
        for k, c in enumerate('xyz'):
            tifffile.imwrite(patch/(c+'.tif'), out[:,:,k], metadata=None)
        tifffile.imwrite(root/'proposed.tif', edits, metadata=None)
        for p, data in [(patch/'meta.json', newmeta), (root/'provenance.json', log)]:
            p.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n', encoding='utf8')
        if not np.array_equal(load(patch), out, equal_nan=True):
            raise RuntimeError("tifxyz round-trip failed")
        if any(digest(source/f) != hashes[f] for f in hashes):
            raise RuntimeError("An input changed during processing")
        root.rename(destination)
    return log


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('destination', type=Path, help='New directory, outside the source')
    p.add_argument('--selection', type=Path, help='Optional binary TIFF marking complete missing components')
    p.add_argument('--ct', type=Path, help='Matching level-zero Zarr directory for 20-voxel meshes')
    p.add_argument('--tiles',action='store_true',help='Use flat z_y_x.bin blocks under --ct')
    args = p.parse_args()
    if args.tiles and args.ct is None:
        p.error('--tiles requires --ct')
    log = export(args.source, args.destination, args.selection,ct=args.ct,tiles=args.tiles)
    print(f"{log['changed_nodes']} proposed nodes. Check against CT before relying on any repair.")
