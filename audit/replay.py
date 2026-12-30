"""Recompute 364 original masks, perturb hidden inputs and verify recorded errors.

Run from the repair directory with python -m audit.replay. No network access,
third-party executables, or writes to the original results.
"""
import csv
from pathlib import Path
import json
import numpy as np
import benchmark
from collar import estimate, safety
import native
import shapes

HERE = Path(__file__).resolve().parent


def cases(split):
    if split == 'shapes':
        yield from shapes.samples()
        return
    source = native.samples() if split == 'native' else benchmark.cases(False)
    for group,meta,grid,r,c,rad in source:
        ref,hole=benchmark.crop(grid,r,c,rad)
        info=dict(group=group,id=meta['id'],row=r,col=c,radius=rad)
        yield info,ref,hole,meta['voxel_um']


def check(split):
    with (benchmark.RESULTS/(split+'.csv')).open(newline='',encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    n=0
    max_error=0.
    for (meta,ref,hole,vox), row in zip(cases(split),rows,strict=True):
        for k,v in meta.items():
            if str(v)!=row[k]:
                raise ValueError((split,k,v,row[k]))
        if int(row['nodes'])!=int(hole.sum()) or float(row['um_per_voxel'])!=vox:
            raise ValueError('Mask mismatch')
        masked=ref.copy()
        masked[hole]=np.nan
        xyz,weights,_=estimate(masked,hole)
        masked[hole]=[937.,101.,506.]
        other,weights2,_=estimate(masked,hole)
        np.testing.assert_array_equal(xyz,other)
        np.testing.assert_array_equal(weights,weights2)
        # Score separately from benchmark.evaluate using explicit central differences.
        i,j = np.nonzero(hole)
        v=ref[i,j+1]-ref[i,j-1]
        u=ref[i+1,j]-ref[i-1,j]
        normal=np.cross(v,u)
        interp=xyz.astype('f4').astype(float)
        err=(interp-ref[hole])*vox
        distances=np.abs(np.einsum('ij,ij->i',normal,err))/np.linalg.norm(normal,axis=1)
        masked[hole]=interp
        if safety(masked,hole)[1]!=row['collar_safe']:
            raise ValueError('Geometry flag differs')
        diff=abs(float(distances.mean())-float(row['collar_normal']))
        if diff>1.e-8:
            raise ValueError('Score differs')
        max_error=max(max_error,diff)
        n+=len(distances)
    return dict(masks=len(rows),nodes=n,max_abs_difference_um=max_error,
                hidden_finite_sentinel_equal=True,geometry_flags_equal=True)


if __name__=='__main__':
    report={s:check(s) for s in ['test','native','shapes']}
    (HERE/'replay.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(report)
