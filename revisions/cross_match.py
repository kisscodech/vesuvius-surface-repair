"""Screen same-frame human-accessible public mesh sequences on PHerc0500P2."""
from collections import Counter
import numpy as np
from scipy import ndimage as ndi
import json
from cross_mesh import Mesh,Chart,dump,HERE
import overlap
import repair
from cross_data import validate


def run():
    records=validate()
    meshes={r['id']:Mesh(r,'after') for r in records if r['include']}
    charts={sid:Chart(m) for sid,m in meshes.items()}
    print('Steps',Counter(round(mesh.step,2) for mesh in meshes.values()),flush=True)
    cases=[]
    pairs=[]
    refs=[]
    for sid,source in meshes.items():
        labels,_=ndi.label(~source.valid,np.ones((3,3)))
        _,_,info=repair.proposals(source.grid.astype('f4'))
        accepted=[c for c in info if c['status']=='passed']
        cases.append(dict(id=sid,series=source.row['series'],total=len(info),eligible=len(accepted),
                          outcomes=json.dumps(Counter(c['status'] for c in info))))
        for c in accepted:
            rim=source.rim(labels,c)
            for tid,target in meshes.items():
                if sid==tid:continue
                # Triangle leg lengths <=1.6 steps. A projected point within 4
                # voxels therefore has a vertex at most 1.6 steps + 4 away.
                upper=1.6*target.step+4.001
                nearby=target.tree.query(rim[0],distance_upper_bound=upper)[0]
                if np.isfinite(nearby).mean()<.8:continue
                rec=overlap.compare(source,c,target,rim)
                rec['source_series']=source.row['series']
                rec['target_series']=target.row['series']
                pairs.append(rec)
                if not rec['relaxed']:continue
                chart=overlap.coherent_patch(rec,charts[tid],rim)
                if chart is not None:
                    y,x,yy,xx=map(int,rec['target_box_rc'].split())
                    refs.append((source,labels,c,target.grid[y:yy,x:xx],rec))
        if accepted:print(sid,len(accepted),'paired candidates so far',len(pairs),'usable',len(refs),flush=True)
    dump('cross-cases.csv',cases)
    dump('cross-matches.csv',pairs)
    print('Total eligible',sum(c['eligible'] for c in cases),Counter((r['primary'],r['relaxed'],r.get('coverage')) for r in pairs),flush=True)
    nodes=[]
    for src,labels,c,chart,record in refs:
        try:
            nodes.extend(overlap.score_interior(src,labels,c,chart,record))
        except ValueError as e:
            if 'crop boundary' not in str(e):raise
            record['coverage']='projection on crop boundary'
    dump('cross-matches.csv',pairs)
    if nodes:dump('cross-nodes.csv',nodes)


if __name__=='__main__':
    run()
