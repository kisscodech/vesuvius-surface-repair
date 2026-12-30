"""Repeat the original rim/coverage rule on fresh public mesh gaps."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import collect
from collect import DIR,DATA,RESULTS
import native
import more
import repair
import overlap
import csv
import json
import argparse
from collections import Counter
from types import SimpleNamespace
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree
from scipy.ndimage import label

OLD={('20250926051122',38),('20250925161630',21)}
PRIOR=DIR.parent/'data/extra'


def load(path):
    try:
        return repair.load(path)
    except ValueError as e:
        if 'LZW' not in str(e):
            raise
        channels=[]
        for c in 'xyz':
            with Image.open(path/(c+'.tif')) as im:
                assert im.mode=='F' and im.n_frames==1
                channels.append(np.asarray(im).copy())
        return np.stack(channels,-1)


class Surface(overlap.Surface):
    def __init__(self,row):
        self.row=row
        self.grid=load(DATA/row['local']).astype(float)
        self.valid=repair.valid(self.grid)
        self.rc=np.argwhere(self.valid)
        self.tree=cKDTree(self.grid[self.valid])
        assert np.allclose(row['scale'],[.05,.05])
        self.step=20.


def savecsv(path,rows):
    if not rows:
        return
    with path.open('w',newline='',encoding='utf8') as f:
        wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        wr.writeheader()
        wr.writerows(rows)


def inventory(locked):
    rows=[]
    for m in more.checked_records():
        if m['group'] in collect.GROUPS and np.allclose(m['scale'],[.05,.05]):
            m.update(fresh=False,local='../extra/'+m['local'])
            rows.append(m)
    for g in ('PHerc1447','PHerc0009B'):
        scale=json.loads((native.DATA/(g+'.tifxyz')/'meta.json').read_text())['scale']
        if not np.allclose(scale,[.05,.05]):
            continue
        url,vox=native.PREFIXES[g]
        rows.append(dict(group=g,id=url.split('-')[0],frame=collect.GROUPS[g],scale=scale,
                         voxel_um=vox,local='../native/'+g+'.tifxyz',fresh=False,
                         sha256={file:repair.digest(native.DATA/(g+'.tifxyz')/file) for file in native.FILES}))
    for m in locked:
        if 'excluded' not in m:
            m['fresh']=True
            rows.append(m)
    return rows


def materialize(rows):
    """Compute rim data using only one full source array at a time."""
    by_hash={}
    cases=[]
    summary=[]
    for m in rows:
        file=DATA/m['local']
        for name,h in m['sha256'].items():
            if repair.digest(file/name)!=h: raise ValueError(file)
        sig=tuple(m['sha256'][f+'.tif'] for f in 'xyz')
        if sig in by_hash:
            print('duplicate',m['id'],by_hash[sig],flush=True)
            summary.append(dict(group=m['group'],source=m['id'],fresh=m['fresh'],duplicate=by_hash[sig]))
            continue
        by_hash[sig]=m['id']
        surf=Surface(m)
        _,_,notes=repair.proposals(surf.grid.astype('f4'))
        labs=label(~surf.valid,np.ones((3,3)))[0]
        summary.append(dict(group=m['group'],source=m['id'],fresh=m['fresh'],**Counter(a['status'] for a in notes)))
        for c in notes:
            if c['status']!='passed' or (m['id'],c['component']) in OLD:
                continue
            rim=surf.rim(labs,c)
            cases.append((SimpleNamespace(row=m),c,rim))
        del surf,labs
    savecsv(RESULTS/'screen.csv',summary)
    return cases,[r for r in rows if r['id'] in by_hash.values()]


def rank(r):
    return (not r['primary'],-r['same_normal_2' if r['primary'] else 'same_normal_4']/r['rim'],
            r['median_vox'],r['target'])


def screen(rows):
    cases,rows=materialize(rows)
    print('source gaps',Counter((s.row['group'],s.row['fresh']) for s,c,r in cases),flush=True)
    reports=[]
    matches={}
    for t in rows:
        target=Surface(t)
        for source,c,rim in cases:
            m=source.row
            if m['group']!=t['group'] or m['frame']!=t['frame']: continue
            if m is not t and not (m['fresh'] or t['fresh']): continue
            r=overlap.compare(source,c,target,rim)
            r.update(new_source=m['fresh'],new_target=t['fresh'],bounds_rc=' '.join(map(str,c['bounds_rc'])))
            reports.append(r)
            if m is t:
                r['coverage']='self-control'
                if not r['primary']:
                    print('Self-control warning', m['id'], c['component'],r['same_normal_2'],r['rim'],flush=True)
                continue
            if not r['relaxed']:
                r['coverage']='rim mismatch'
                continue
            if overlap.coherent_patch(r,target,rim) is None: continue
            key=m['id'],c['component']
            p=matches.get(key)
            if p is None or rank(r)<rank(p):
                matches[key]=r
            print('match',r['group'],key,r['target'],r['primary'],flush=True)
        del target
    for r in matches.values():r['selected']=True
    savecsv(RESULTS/'pairs.csv',reports)
    chosen=sorted(matches.values(),key=lambda r:(not r['new_source'],not r['primary'],r['group'],r['source'],r['component']))
    collect.save(RESULTS/'chosen.json',chosen)
    return chosen


def inputs(r,rows=None):
    """Return source crop XYZ with NaNs in gap, boolean mask, target patch, spacing."""
    if rows is None:rows=inventory(json.loads(collect.LOCK.read_text()))
    by={m['id']:m for m in rows}
    s,t=by[r['source']],by[r['target']]
    grid=load(DATA/s['local'])
    a,b,u,v=map(int,r['bounds_rc'].split())
    hole=label(~repair.valid(grid),np.ones((3,3)))[0][a-5:u+5,b-5:v+5]==r['component']
    crop=grid[a-5:u+5,b-5:v+5].astype(float)
    crop[hole]=np.nan
    y,x,yy,xx=map(int,r['target_box_rc'].split())
    target=load(DATA/t['local'])[y:yy,x:xx].astype(float)
    return crop,hole,target,s['voxel_um']


def score(chosen,rows):
    nodes=[]
    by={m['id']:m for m in rows}
    for r in chosen:
        masked,hole,patch,vox=inputs(r,rows)
        obj=SimpleNamespace(row=by[r['source']],grid=masked)
        a,b,u,v=map(int,r['bounds_rc'].split())
        c=dict(bounds_rc=[5,5,5+u-a,5+v-b],component=r['component'])
        try:
            records=overlap.score_interior(obj,hole.astype(int)*c['component'],c,patch,r)
            for p in records:
                p['row']+=a-5
                p['col']+=b-5
            nodes.extend(records)
            r['status']='scored'
        except ValueError as exc:
            if 'crop boundary' not in str(exc): raise
            r['status']='target boundary'
        savecsv(RESULTS/'score.csv',chosen)
    savecsv(RESULTS/'nodes.csv',nodes)


def run():
    RESULTS.mkdir(exist_ok=True,parents=True)
    native.check()
    rows=inventory(json.loads(collect.LOCK.read_text()))
    chosen=screen(rows)
    print(len(chosen),'selected',flush=True)
    score(chosen,rows)


if __name__=='__main__':
    run()
