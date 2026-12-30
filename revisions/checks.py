"""Reject repeated XYZ vertex sets and repeated source rims, then aggregate by source."""
import csv
import json
import hashlib
from pathlib import Path
from collections import defaultdict
from scipy import ndimage as ndi
import numpy as np

from cross_data import validate
from cross_mesh import HERE,dump,grid,repair
from score import choose


def digest(points):
    p=points.astype('<f4')
    p[p==0]=0
    order=np.lexsort((p[:,2],p[:,1],p[:,0]))
    a=p[order]
    unique=np.r_[True,(a[1:]!=a[:-1]).any(1)]
    return hashlib.sha256(a[unique].tobytes()).hexdigest()


def check():
    rows=validate()
    mesh_keys={}
    ring_keys={}
    for r in rows:
        if not r['include']:continue
        g=grid(r,'after')
        ok=repair.valid(g)
        h=digest(g[ok])
        if h in mesh_keys:raise ValueError((r['id'],mesh_keys[h],'exact XYZ duplicate'))
        mesh_keys[h]=r['id']
        labels,n=ndi.label(~ok,np.ones((3,3)))
        for i,sl in enumerate(ndi.find_objects(labels),1):
            y,x=sl
            if min(y.start,x.start,len(g)-y.stop,g.shape[1]-x.stop)<5:continue
            if max(y.stop-y.start,x.stop-x.start)>21:continue
            roi=np.s_[y.start-5:y.stop+5,x.start-5:x.stop+5]
            mask=labels[roi]==i
            if mask.sum()>320 or not ok[roi][~mask].all():continue
            rim=g[roi][ndi.binary_dilation(mask)&~mask]
            ring_keys[(r['id'],str(i))]=digest(rim)
    with (HERE/'cross-matches.csv').open() as f:raw=list(csv.DictReader(f))
    with (HERE/'selected.csv').open() as f:selected=list(csv.DictReader(f))
    assert selected==choose(raw)
    hashes=[ring_keys[r['source'],r['component']] for r in selected]
    if len(set(hashes))<len(hashes):raise ValueError('Exact rim appears more than once')
    print('Distinct meshes',len(mesh_keys),'distinct selected rims',len(set(hashes)))
    with (HERE/'cross-nodes.csv').open() as f:point_rows=list(csv.DictReader(f))
    by_key=defaultdict(list)
    key=lambda r:(r['source'],r['component'],r['target'])
    for n in point_rows:by_key[key(n)].append(n)
    for row in selected:
        points=by_key[key(row)]
        assert len(points)==len({(v['row'],v['col']) for v in points})==int(row['nodes'])
        for name in ('cli','collar','harmonic','biharmonic','triharmonic'):
            value=np.mean([float(p[name+'_vox']) for p in points])*2.215
            np.testing.assert_allclose(value,float(row[name+'_mean_um']),rtol=1.e-10)
    source_stats=[]
    for rule in ['True','False']:
        keep=[r for r in selected if r['primary']==rule]
        gain=lambda r:float(r['cli_mean_um'])-float(r['collar_mean_um'])
        for sid in sorted({r['source'] for r in keep}):
            group=[r for r in keep if r['source']==sid]
            source_stats.append(dict(primary=rule,source=sid,gaps=len(group),
                wins=sum(gain(r)>0 for r in group),median_gain_um=float(np.median([gain(r) for r in group]))))
        medians=[k['median_gain_um'] for k in source_stats if k['primary']==rule]
        print('Primary',rule,'source medians positive',sum(v>0 for v in medians),'of',len(medians),'median',np.median(medians))
        for worst in [min(keep,key=gain),max(keep,key=gain)]:
            print('Extreme',key(worst),float(worst['cli_mean_um']),float(worst['collar_mean_um']))
    dump('source-stats.csv',source_stats)
    dump('geometry.csv',[dict(id=sid,sha256=value) for value,sid in mesh_keys.items()])


if __name__=='__main__':
    check()
