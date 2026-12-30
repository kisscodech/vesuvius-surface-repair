"""Apply the same exploratory CT checks to small real gaps on other inventories."""
import argparse
import json
import numpy as np
from scipy import ndimage as ndi
import tifffile
from collar import valid
from repair import proposals, load, export, digest
import more
from sections import BASE, VOLUMES, PREFIXES, render, HERE, RESULTS
from inspection import review
from villa_cli import native_fill
from triage import verdict


def choose(records):
    used=set()
    for m in records:
        name=m['group']
        options=[e for e in m['passed'] if e['size']>=4]
        if name in used or m['scale']!=[.05,.05] or not options:
            continue
        used.add(name)
        yield m,min(options,key=lambda e:(e['size'],e['component']))


def trial(m, item, allow):
    group=m['group']
    source=more.DATA/m['local']
    if not all(digest(source/n)==h for n,h in m['sha256'].items()):
        raise ValueError('Source mismatch')
    root=HERE/'private'
    frame=m['ct'].split('/')[-2].removesuffix('-masked.zarr')
    if m['ct']!=BASE+group+'/volumes/'+frame+'-masked.zarr/':
        raise ValueError('Unsupported volume URL')
    VOLUMES[group]=frame
    PREFIXES[group]=(m['id'],m['voxel_um'])
    grid=load(source)
    labels,_=ndi.label(~valid(grid),np.ones((3,3)))
    cid=item['component']
    mask=labels==cid
    out,edits,_=proposals(grid,mask)
    if not np.array_equal(edits,mask):
        raise ValueError('Unexpected mask')
    a,b,c,d=item['bounds_rc']
    box=np.s_[a-5:c+5,b-5:d+5]
    ref=grid[box].astype(float)
    ref[mask[box]]=np.nan
    vc,_=native_fill(ref,mask[box])
    case=(ref,mask[box],vc,out[box].astype(float),f'actual gap {cid}')
    result=render(group,allow,custom=case)
    r=review(group,custom=case)
    result.update(id=m['id'],frame=m['frame'],nodes=int(mask.sum()),slices=len(r['frames']),
                  stats=r['stats'],Collar=verdict(r,'Collar'),Villa=verdict(r,'Villa'))
    if result['Collar']=='inspect':
        selection=root/(group+'-selected.tif')
        tifffile.imwrite(selection,edits,metadata=None)
        target=root/(group+'-screened')
        if not target.exists():
            export(source,target,selection)
        if not np.array_equal(load(target/(target.name+'.tifxyz')),out,equal_nan=True):
            raise ValueError('Stale export')
    r['verdict']=result['Collar']
    return result,r


def run(allow):
    records=json.loads(more.MANIFEST.read_text())['records']
    log=[]
    reviews=[]
    for m,c in choose(records):
        result,r=trial(m,c,allow)
        log.append(result)
        reviews.append(r)
        print(result['group'],result['Collar'],flush=True)
    (RESULTS/'transfer.json').write_text(json.dumps(log,indent=2)+'\n',encoding='utf8')
    (HERE/'private/transfer.js').write_text('cuts.push(...'+json.dumps(reviews,separators=(',',':'))+');\n',encoding='utf8')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    run(p.parse_args().fetch)
