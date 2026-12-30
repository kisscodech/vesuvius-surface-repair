"""Local XY comparisons for the single primary overlap. No point correspondence assumed."""
import argparse
import json
import numpy as np
from scipy import ndimage as ndi
from collar import valid
from repair import proposals, load
from more import DATA as EXTRA
from sections import HERE, RESULTS, VOLUMES, PREFIXES, fetch, slices, render
from inspection import plane_at, tissue_angle, conflicts, encode
from villa_cli import native_fill


def paired(allow):
    group='PHerc0814'
    VOLUMES[group]='20250804134230-9.362um-1.2m-113keV'
    PREFIXES[group]=('20250926051122',9.362)
    src=load(EXTRA/'PHerc0814-20250926051122.tifxyz')
    ref=load(EXTRA/'PHerc0814-20250925182632.tifxyz')[110:132,922:941].astype(float)
    assert valid(ref).all()
    labels,_=ndi.label(~valid(src),np.ones((3,3)))
    mask=labels==38
    assert mask.sum()==154
    out,edits,_=proposals(src,mask)
    assert np.array_equal(mask,edits)
    sl=np.s_[126:151,1492:1514]
    hole=mask[sl]
    inp=src[sl].astype(float)
    inp[hole]=np.nan
    vc,_=native_fill(inp,hole)
    ours=out[sl].astype(float)
    render(group,allow,(inp,hole,vc,ours,'actual gap 38'),suffix='-38')
    x,y,z=map(int,ours[hole].mean(0).round())
    d=192
    keys={(z//128,i,j) for i in range((y-d)//128,(y+d)//128+1)
          for j in range((x-d)//128,(x+d)//128+1)}
    print(len(keys),'public chunks in the reference window', flush=True)
    raw=fetch(group,keys,allow,'-paired')
    blocks={k:np.frombuffer(v,np.uint8).reshape(128,128,128) for k,v in raw.items()}
    methods={'Overlapping mesh':(ref,np.ones(ref.shape[:2],bool)),'Villa':(vc,hole),'Collar':(ours,hole)}
    frames=[]
    errors={name:[] for name in methods}
    low,high=np.percentile(plane_at(blocks,x,y,z,d),[1,99.7])
    for k in range(z-40,z+41,4):
        plane=plane_at(blocks,x,y,k,d)
        if plane is None:
            continue
        img=encode(np.clip((plane-low)*255/max(1.,high-low),0,255).astype('u1'))
        strokes={}
        tangent,reliable=tissue_angle(plane)
        for name,(mesh,patch) in methods.items():
            lines=np.array(slices(mesh,patch,k)).reshape(-1,2,2)-[x-d,y-d]
            strokes[name]=lines.round(2).tolist()
            errors[name].extend(conflicts(lines,tangent,reliable))
        frames.append(dict(z=k,image=img,strokes=strokes))
    stats={}
    for name,v in errors.items():
        stats[name]=dict(n=len(v),degrees=float(np.median(v)),conflict_pct=float(np.mean(np.array(v)>30)*100))
    print(len(frames),'sections',stats)
    entry=dict(group=group,tag='gap 38 · overlapping mesh',center=z,spacing=9.362,frames=frames,
               paired=True,stats=stats)
    (HERE/'private/paired.js').write_text('cuts.push(...'+json.dumps([entry],separators=(',',':'),allow_nan=False)+');\n',encoding='utf8')
    receipt=dict(source='20250926051122',target='20250925182632',center_xyz=[x,y,z],
                 target_rows=[110,131],target_cols=[922,940],slices=len(frames),stats=stats)
    (RESULTS/'paired.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    paired(p.parse_args().fetch)
