"""Conservative exploratory filter for the PHerc1447 trial. See TRIAGE.md."""
import argparse
from pathlib import Path
import json
import numpy as np
import tifffile
from scipy import ndimage as ndi
from native import DATA, read
from collar import valid
from repair import export, proposals
from sections import HERE, RESULTS, example, fetch
from inspection import review

GROUP='PHerc1447'


def verdict(r, key):
    measure=r['stats'][key]
    if len(r['frames'])<12 or measure['n']<200:
        return 'hold, low coverage'
    if measure['degrees']>12 or measure['conflict_pct']>10:
        return 'hold, direction conflict'
    return 'inspect'


def check(i, download):
    _,hole,vc,_,_=example(GROUP,i)
    x,y,z=map(int,vc[hole].mean(axis=0).round())
    if i!=7:
        keys={(z//128,j,k) for j in range((y-146)//128,(y+146)//128+1)
              for k in range((x-146)//128,(x+146)//128+1)}
        fetch(GROUP, keys, download, suffix=f'-{i}')
    return review(GROUP,i)


def run(download):
    grid=read(GROUP)
    labels,_=ndi.label(~valid(grid),np.ones((3,3)))
    _,_,notes=proposals(grid)
    rows=[]
    extra=[]
    mask=np.zeros(labels.shape,np.uint8)
    for c in notes:
        if c['status']!='passed':
            continue
        i=c['component']
        item=dict(component=i, nodes=c['size'])
        if i in (20,25,26,27,28):
            item.update(Collar='hold, missing CT', Villa='hold, missing CT')
        else:
            r=check(i,download)
            item.update({key:verdict(r,key) for key in ['Collar','Villa']})
            item.update(slices=len(r['frames']),stats=r['stats'])
            if item['Collar']=='inspect':
                mask[labels==i]=1
            if i!=7:
                extra.append(r)
        rows.append(item)
    (RESULTS/'triage.json').write_text(json.dumps(rows, indent=2)+'\n', encoding='utf8')
    root=HERE/'private'
    (root/'extra.js').write_text('cuts.push(...'+json.dumps(extra,separators=(',',':'))+');\n',encoding='utf8')
    selection=root/'selected.tif'
    tifffile.imwrite(selection,mask,metadata=None)
    directory=root/'PHerc1447-screened'
    if mask.any() and not directory.exists():
        export(DATA/(GROUP+'.tifxyz'),directory,selection)
    if directory.exists() and not np.array_equal(tifffile.imread(directory/'proposed.tif'),mask):
        raise RuntimeError('Existing export differs, inspect before creating a new version')
    print(int(mask.sum()),'nodes for inspection')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    run(p.parse_args().fetch)
