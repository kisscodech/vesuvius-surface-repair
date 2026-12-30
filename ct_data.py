"""Pinned raw uint8 tile retrieval for local surface experiments. No scan uploads."""
from pathlib import Path
import json, hashlib, time
from itertools import product
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage as ndi
from native import BASE, HERE
from collar import estimate
from repair import load

CACHE=HERE/'data/ct'
LOCK=HERE/'results/ct-guidance'
FRAMES={'PHerc0814':'20250804134230-9.362um-1.2m-113keV','PHerc0009B':'20250521125136-8.640um-1.2m-116keV',
        'PHerc1447':'20250521151220-8.640um-1.2m-116keV',
        'PHerc0343':'20250521140437-8.640um-1.2m-116keV',
        'PHerc0211':'20250821151803-9.362um-1.2m-113keV',
        'PHerc0841':'20250821151531-9.366um-1.2m-113keV'}


def patch(folder, cid):
    grid=load(folder)
    labels,_=ndi.label(~np.all(np.isfinite(grid)&(grid>=0),axis=2),np.ones((3,3)))
    rows,cols=ndi.find_objects(labels)[cid-1]
    box=np.s_[rows.start-5:rows.stop+5,cols.start-5:cols.stop+5]
    mask=labels[box]==cid
    grid=grid[box].astype('f8')
    grid[mask]=np.nan
    grid[mask]=estimate(grid,mask)[0].astype('f4')
    return grid,mask


def required(filled, mask, padding=21):
    points=filled[ndi.binary_dilation(mask)]
    lo=((points-padding)//128).astype(int)
    hi=((points+padding)//128).astype(int)
    return sorted({(k,j,i) for a,b in zip(lo,hi)
                   for i,j,k in product(*(range(s,e+1) for s,e in zip(a,b)))})


def ensure(group,filled,mask,tag,online=False):
    keys=required(filled,mask)
    if tag.startswith("test-"):
        # Cover the 53-pixel XY windows around displaced nodes including rounding.
        pad=np.array([33,33,7])
        for p in filled[mask]:
            lo,hi=((p-pad)//128).astype(int),((p+pad)//128).astype(int)
            keys.extend((k,j,i) for i,j,k in product(*(range(a,b+1) for a,b in zip(lo,hi))))
        keys=sorted(set(keys))
    if len(keys)>80:
        raise ValueError('Region too large')
    root=CACHE/group
    base=BASE+group+'/volumes/'+FRAMES[group]+'-masked.zarr/0/'
    root.mkdir(parents=True,exist_ok=True)
    LOCK.mkdir(parents=True,exist_ok=True)
    lock=LOCK/(group+'-'+tag+'.json')
    def get(key):
        file=root/('_'.join(map(str,key))+'.bin')
        url=base+'/'.join(map(str,key))
        if not file.exists() and online:
            for i in range(3):
                try:
                    with urlopen(url,timeout=35) as r:
                        buf=r.read(128**3+1)
                    if len(buf)!=128**3:
                        raise ValueError("Wrong tile size")
                    file.write_bytes(buf)
                    break
                except OSError:
                    if i==2: raise
                    time.sleep(.5+2*i)
        if file.stat().st_size!=128**3: raise ValueError(file)
        return url,hashlib.sha256(file.read_bytes()).hexdigest()
    with ThreadPoolExecutor(5) as pool:
        manifest=dict(pool.map(get,keys))
    if lock.exists():
        if json.loads(lock.read_text())!=manifest: raise ValueError(f'Tile mismatch {tag}')
    else:
        lock.write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf8')
    print(group,tag,len(keys),'tiles checked',flush=True)
    return root


DEV=[('PHerc0814','20250926051122',38),('PHerc0814','20250925161630',21),
     ('PHerc0009B','20250919064353',15),('PHerc0814','20250925161630',4),
     ('PHerc1447','native',7)]


def folders(group,sid):
    if sid=='native': return HERE/'data/native'/(group+'.tifxyz')
    return HERE/'data/extra'/(group+'-'+sid+'.tifxyz')


if __name__=='__main__':
    import sys
    for group,sid,cid in DEV:
        a,m=patch(folders(group,sid),cid)
        ensure(group,a,m,sid+'-'+str(cid),'--fetch' in sys.argv)
