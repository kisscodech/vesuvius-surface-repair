"""Matched surface and XY sections. Never infer ink. --fetch reads local CT neighborhoods."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from urllib.request import urlopen
from urllib.error import HTTPError
import numpy as np
from scipy import ndimage as ndi
from native import BASE, read, samples, PREFIXES
from collar import estimate, valid
from benchmark import HERE, crop, RESULTS
from villa_cli import native_fill

VOLUMES = {
    'PHerc0343':'20250521140437-8.640um-1.2m-116keV',
    'PHerc0211':'20250821151803-9.362um-1.2m-113keV',
    'PHerc0841':'20250821151531-9.366um-1.2m-113keV',
    'PHerc1447':'20250521151220-8.640um-1.2m-116keV',
}
DATA = HERE/'data/ct'
IMAGES = HERE/'private/sections'


def example(group, component=7):
    if group == 'PHerc1447':
        grid = read(group)
        labels, _ = ndi.label(~valid(grid),np.ones((3,3)))
        # The largest gap (#25) has no public CT chunk at its center.
        # Use the largest of the isolated gaps with a retrievable central chunk.
        y, x = ndi.find_objects(labels)[component-1]
        sl = np.s_[y.start-5:y.stop+5, x.start-5:x.stop+5]
        ref, hole = grid[sl].astype(float), labels[sl] == component
        ref[hole] = np.nan
        tag = f'actual gap {component}'
    else:
        _, meta, grid, y, x, r = next(s for s in samples() if s[0]==group)
        ref, hole = crop(grid,y,x,r)
        tag = 'masked '+meta['id']
    inp = ref.copy()
    inp[hole] = np.nan
    restored = inp.copy()
    restored[hole] = estimate(inp, hole)[0].astype('f4')
    baseline, _ = native_fill(inp, hole)
    return ref, hole, baseline, restored, tag


def points(mesh):
    h,w = mesh.shape[:2]
    # 20 voxels per mesh interval. Sample at 1-voxel spacing.
    row, col = np.mgrid[(3*20):((h-4)*20+1),(3*20):((w-4)*20+1)] / 20
    xyz = np.stack([ndi.map_coordinates(mesh[...,i], [row,col], order=3) for i in range(3)],-1)
    normals = np.cross(*np.gradient(xyz, axis=(0,1)))
    normals /= np.linalg.norm(normals, axis=-1, keepdims=True)
    return xyz, normals, row, col


def slices(mesh, hole, z):
    # Marching triangles on the original grid. Restrict to cells touching a hidden node.
    lines = []
    for r in range(len(hole)-1):
        for c in range(hole.shape[1]-1):
            if not hole[r:r+2,c:c+2].any():
                continue
            a,b,d,e = mesh[r:r+2,c:c+2].reshape(4,3)
            for tri in [(a,b,d),(d,b,e)]:
                pair = []
                for start, end in zip(tri,tri[1:]+tri[:1]):
                    if (start[2]>z) != (end[2]>z):
                        pair.append((start+(end-start)*(z-start[2])/(end[2]-start[2]))[:2])
                if len(pair)==2:
                    lines.append(pair)
    return lines


def fetch(group, keys, allow, suffix=''):
    base = BASE+group+'/volumes/'+VOLUMES[group]+'-masked.zarr/0/'
    folder = DATA/group
    if allow:
        folder.mkdir(parents=True, exist_ok=True)
        meta = json.load(urlopen(base+'.zarray', timeout=30))
        assert meta['chunks']==[128]*3 and meta['order']=='C' and meta['compressor'] is None
        assert meta['dtype']=='|u1' and meta['dimension_separator']=='/' and not meta.get('filters')
    def get(key):
        path = folder/('_'.join(map(str,key))+'.bin')
        relative = '/'.join(map(str,key))
        if not path.exists() and allow:
            with urlopen(base+relative, timeout=45) as resp:
                buf = resp.read(128**3+1)
                if len(buf)!=128**3:
                    raise ValueError(f'Short chunk {base+relative}')
                path.write_bytes(buf)
        buf = path.read_bytes()
        if len(buf)!=128**3:
            raise ValueError(path.name)
        return key, buf
    with ThreadPoolExecutor(5) as pool:
        blocks = dict(pool.map(get, sorted(keys)))
    lock = RESULTS/(group+suffix+'-ct.json')
    checks = {base+'/'.join(map(str,k)):hashlib.sha256(v).hexdigest() for k,v in blocks.items()}
    if lock.exists() and json.loads(lock.read_text()) != checks:
        raise ValueError('CT manifest mismatch')
    if not lock.exists():
        lock.write_text(json.dumps(checks,indent=2)+'\n', encoding='utf8')
    return blocks


def render(group, allow, custom=None, suffix=''):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    ref,hole,vc,ours,tag = example(group) if custom is None else custom
    known = np.isfinite(ref).all()
    meshes = [ref,vc,ours] if known else [vc,ours]
    names = (['Published mesh'] if known else [])+['Villa 583a11a','Collar repair']
    colors = (['#51dbe5'] if known else [])+['#ffb05c','#63ed9c']
    surfaces = [points(m) for m in meshes]
    center = meshes[0][hole].mean(axis=0).round().astype(int)
    x,y,z = center
    side = 99 if known else 146
    # CT footprint of the exact surface samples plus interpolation neighbors.
    yy,xx = np.mgrid[y-side:y+side+1,x-side:x+side+1]
    xy = np.stack([xx, yy, np.full_like(xx,z)], axis=-1)
    def chunks(q):
        v = q.reshape(-1,3).astype(int)
        a,b,c = (v//128).T
        code = a*1000000 + b*1000 + c
        return {(int(t%1000),int((t//1000)%1000),int(t//1000000)) for t in np.unique(code)}
    keys = chunks(xy)
    for q,n,*_ in surfaces:
        for axis in np.ndindex(2,2,2):
            for d in [-3,0,3]:
                keys |= chunks(q+n*d+axis)
    if len(keys)>70:
        raise ValueError('Review CT budget')
    print(group,len(keys),'chunks',tag,flush=True)
    blocks = fetch(group,keys,allow,suffix)
    lower = np.min(list(keys),axis=0)
    upper = np.max(list(keys),axis=0)
    ct = np.zeros((upper-lower+1)*128, dtype=np.uint8)
    for key,buf in blocks.items():
        i,j,k = (key-lower)*128
        ct[i:i+128,j:j+128,k:k+128] = np.frombuffer(buf,np.uint8).reshape(128,128,128)
    def sample(q):
        idx = np.moveaxis(q[...,::-1]-128*lower,-1,0)
        return ndi.map_coordinates(ct,idx,order=1,output=np.float32)
    plane = sample(xy)
    pics = [np.mean([sample(q+n*d) for d in [-3,0,3]],axis=0) for q,n,*_ in surfaces]
    row,col = surfaces[0][2:]
    inside = ndi.map_coordinates(hole.astype(float),[row,col],order=0) > .5
    vmin,vmax = np.percentile(np.stack(pics),[1,99])
    low,high = np.percentile(plane,[1,99.7])
    count = len(meshes)
    fig,axes = plt.subplots(2,count, figsize=(count*4.05,8.6),facecolor='#10222f')
    fig.subplots_adjust(left=.05,right=.97,top=.865,bottom=.095,hspace=.18,wspace=.07)
    fig.text(.05,.951,group+'   /   '+tag,fontsize=16,color='white',weight='bold')
    fig.text(.05,.912,f"Surface samples above   ·   XY at z = {z:,} below   ·   {PREFIXES[group][1]:g} µm per voxel",fontsize=10,color='#c6d8df')
    for i,(mesh,pic,color,title) in enumerate(zip(meshes,pics,colors,names)):
        a,b=axes[:,i]
        a.imshow(pic,cmap='gray',vmin=vmin,vmax=vmax,interpolation='nearest')
        a.contour(inside,levels=[.5],colors=color,linewidths=.85)
        a.set_title(title,color=color,weight='bold',fontsize=11)
        b.imshow(plane,cmap='gray',vmin=low,vmax=high,interpolation='nearest',
                 extent=(x-side-.5,x+side+.5,y+side+.5,y-side-.5))
        lines = slices(mesh,hole,z)
        b.add_collection(LineCollection(lines,colors=color,linewidths=1.15))
        if not lines:
            b.set_title('No intersection',color=color)
        b.plot([x-side+9,x-side+9+500/PREFIXES[group][1]],[y+side-10]*2,color='white',lw=2)
        for ax in (a,b):
            ax.axis('off')
    fig.text(.05,.056,'Outline = missing nodes   ·   Line = mesh cut   ·   White bar = 0.5 mm',color='white',fontsize=9)
    fig.text(.05,.023,'Vesuvius Challenge CT   /   CC BY-NC 4.0   /   '+('Artificial gap, original mesh available' if known else 'Unknown geometry, review only'),color='#c6d8df',fontsize=8)
    IMAGES.mkdir(parents=True,exist_ok=True)
    fig.savefig(IMAGES/(group+suffix+'.png'),dpi=154)
    plt.close(fig)
    result = dict(group=group,tag=tag,center_xyz=center.tolist(),chunks=len(keys))
    if known:
        for i,key in [(1,'villa'),(2,'collar')]:
            result[key+'_mean_absolute_ct_difference'] = float(np.mean(abs(pics[0]-pics[i])[inside]))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    args=p.parse_args()
    logs=[render(name,args.fetch) for name in VOLUMES]
    (RESULTS/'sections.json').write_text(json.dumps(logs,indent=2)+'\n',encoding='utf8')
