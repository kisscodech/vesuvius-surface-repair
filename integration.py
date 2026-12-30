"""Re-export the ten strict test cases and verify them through the native OBJ converter."""
import csv,json,tempfile
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import tifffile
from extended import evaluate as E
from guided import refine
from repair import export,load,valid
from villa_cli import EXE,SHA256
from verify import converter
from repair import digest
from collar import estimate
from ct_data import CACHE,HERE


def run(out):
    assert digest(EXE)==SHA256
    sources={m['id']:m for m in json.loads(E.collect.LOCK.read_text())}
    records=list(csv.DictReader((E.RESULTS/'guided.csv').open()))
    cases=[r for r in records if r['new_source']==r['primary']=='True']
    accepted=0
    report=[]
    for sid in sorted(set(r['source'] for r in cases)):
        m=sources[sid]
        src=E.DATA/m['local']
        grid=load(src)
        labels=ndi.label(~valid(grid),np.ones((3,3)))[0]
        select=np.zeros(grid.shape[:2],bool)
        expected=grid.copy()
        ct=CACHE/m['group']
        for r in cases:
            if r['source']!=sid:continue
            hole=labels==int(r['component'])
            assert hole.sum()==int(r['nodes'])
            select |= hole
            if r['status']!='inspect':continue
            y,x=np.where(hole)
            b=np.s_[y.min()-5:y.max()+6,x.min()-5:x.max()+6]
            patch=grid[b].astype('f8')
            patch[hole[b]]=np.nan
            patch[hole[b]]=estimate(patch,hole[b])[0].astype('f4')
            p,_=refine(patch,hole[b],ct)
            expected[hole]=p[hole[b]]
        dest=out/('proposal-'+sid)
        if not dest.exists():
            out.mkdir(exist_ok=True,parents=True)
            path=out/(sid+'.tif')
            tifffile.imwrite(path,select.astype('u1'),metadata=None)
            export(src,dest,path,ct=ct,tiles=True)
        trial=dest/(dest.name+'.tifxyz')
        after=load(trial)
        np.testing.assert_array_equal(after,expected)
        new=valid(after)&~valid(grid)
        a=converter(src)
        b=converter(trial)
        # A formerly isolated, valid point may gain its first face after repair.
        # The OBJ exporter omits points without incident faces. Account for any
        # extra vertices separately and verify them against the original grid.
        added=np.setdiff1d(b,a)
        assert not len(np.setdiff1d(np.flatnonzero(new),added))
        reconnected=np.setdiff1d(added,np.flatnonzero(new))
        assert valid(grid).ravel()[reconnected].all()
        np.testing.assert_array_equal(after.reshape(-1,3)[reconnected],grid.reshape(-1,3)[reconnected])
        assert not len(np.setdiff1d(a,b))
        n=int(new.sum())
        accepted+=n
        report.append(dict(source=sid,group=m['group'],requested=int(select.sum()),
                           proposed=n,before=len(a),after=len(b),previously_unexported=reconnected.tolist(),
                           source_vertices_moved=0))
        print(report[-1],flush=True)
    assert accepted==762 and len(report)==5
    (E.RESULTS/'interchange.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run(HERE/'private/guided-exports')
