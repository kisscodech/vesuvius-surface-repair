"""Test XY direction and local scan coverage at every proposed tifxyz node."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

# Individual Gaussian truncation radii are 5 and 20. np.gradient needs one more.
RADIUS = 26
_KERNEL = np.exp(-0.5 * (np.arange(-20, 21) / 5.) ** 2)
_KERNEL /= _KERNEL.sum()


def _reader(root, tiles):
    root = Path(root)
    if not root.is_dir():
        raise ValueError("Expected the matching local CT directory")
    shape = None
    if not tiles:
        spec = json.loads((root / '.zarray').read_text(encoding='utf8'))
        if not (spec.get('zarr_format') == 2 and spec.get('chunks') == [128]*3 and
                spec.get('dtype') == '|u1' and spec.get('order') == 'C' and
                spec.get('compressor', False) is None and not spec.get('filters') and
                spec.get('dimension_separator') == '/' and isinstance(spec.get('shape'), list)
                and len(spec['shape']) == 3 and all(isinstance(x,int) and x>0 for x in spec['shape'])):
            raise ValueError("Expected uncompressed uint8 Zarr v2 with 128³ Z/Y/X chunks and slash paths")
        shape = spec['shape']

    @lru_cache(maxsize=16)
    def block(z, y, x):
        path = root / f'{z}_{y}_{x}.bin' if tiles else root / str(z) / str(y) / str(x)
        if not path.is_file():
            return None
        if path.stat().st_size != 128**3:
            raise ValueError(f"Incorrect CT chunk size in {path.name}")
        return np.memmap(path, dtype=np.uint8, mode='r', shape=(128,128,128))

    def window(x,y,z):
        left, right = x-RADIUS, x+RADIUS+1
        top, bottom = y-RADIUS, y+RADIUS+1
        if min(z, left, top) < 0:
            return None
        if shape and (z >= shape[0] or bottom > shape[1] or right > shape[2]):
            return None
        region = np.empty((2*RADIUS+1,)*2, dtype=np.uint8)
        for iy in range(top//128, (bottom-1)//128+1):
            for ix in range(left//128, (right-1)//128+1):
                arr = block(z//128, iy, ix)
                if arr is None:
                    return None
                y0, x0 = iy*128, ix*128
                a, b = max(y0,top), min(y0+128,bottom)
                c, d = max(x0,left), min(x0+128,right)
                region[a-top:b-top,c-left:d-left] = arr[z%128,a-y0:b-y0,c-x0:d-x0]
        return region
    return window


def _angle(image, normal):
    if np.linalg.norm(normal) < 1.e-10 or np.linalg.norm(normal[:2]) < .2*np.linalg.norm(normal):
        return 'projection', None
    gy, gx = np.gradient(ndi.gaussian_filter(image.astype(float), 1.2))
    gx, gy = gx[6:-6,6:-6], gy[6:-6,6:-6]
    xx,yy,xy = (_KERNEL @ a @ _KERNEL for a in [gx*gx,gy*gy,gx*gy])
    if xx+yy <= 1. or np.hypot(xx-yy,2*xy) < .35*(xx+yy):
        return 'weak', None
    ct_normal = .5*np.arctan2(2*xy,xx-yy)
    # Comparing normals or tangents gives the same undirected angle in XY.
    mesh_normal = np.arctan2(normal[1],normal[0])
    angle = float(np.degrees(np.arccos(np.clip(abs(np.cos(mesh_normal-ct_normal)), 0., 1.))))
    return 'measured', angle


def node_check(mesh, hole, root, tiles=False, *, details=False):
    """Check one filled component on its original grid. root must match the mesh frame."""
    hole = np.asarray(hole)
    mesh = np.asarray(mesh)
    if (hole.ndim != 2 or hole.dtype != bool or mesh.shape != hole.shape + (3,)
            or not hole.any() or hole[[0,-1],:].any() or hole[:,[0,-1]].any()):
        raise ValueError("Expected a nonempty interior Boolean mask on an XYZ surface")
    if ndi.label(hole, np.ones((3,3), dtype=bool))[1] != 1:
        raise ValueError("Evaluate one 8-connected gap per call")
    read = _reader(root, tiles)
    i,j = np.nonzero(hole)
    coordinates = mesh[ndi.binary_dilation(hole)]
    if not np.isfinite(coordinates).all() or (coordinates < 0).any():
        raise ValueError("Expected valid filled nodes and axial neighbors")
    points = mesh[i,j].astype(float)
    dy = mesh[i+1,j].astype(float)-mesh[i-1,j].astype(float)
    dx = mesh[i,j+1].astype(float)-mesh[i,j-1].astype(float)
    normals = np.cross(dx,dy)
    count = dict(missing=0, weak=0, projection=0, measured=0)
    rows, errors = [], []
    for r,c,q,n in zip(i,j,np.rint(points).astype(int),normals):
        image = read(*map(int,q))
        label,error = ('missing',None) if image is None else _angle(image,n)
        count[label]+=1
        if error is not None:
            errors.append(error)
        if details:
            rows.append(dict(row=int(r),col=int(c),xyz=q.tolist(),result=label,error_deg=error))
    total=len(i)
    reliable=count['measured']
    clipped=count['missing']
    degrees=float(np.median(errors)) if reliable else None
    conflict=int(np.count_nonzero(np.array(errors)>30))
    pct=100.*conflict/reliable if reliable else None
    if clipped or reliable*5 < total*4:
        status='hold, low coverage'
    elif degrees>12. or pct>10.:
        status='hold, direction conflict'
    else:
        status='inspect'
    output=dict(status=status,n=total,covered=total-clipped,clipped=clipped,reliable=reliable,
                weak=count['weak'],projection=count['projection'],degrees=degrees,conflicts=conflict,
                conflict_pct=pct,xyz_min=points.min(0).tolist(),xyz_max=points.max(0).tolist())
    if details:
        output['nodes']=rows
    return output
