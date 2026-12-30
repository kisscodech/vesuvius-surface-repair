"""Offline XY review, plus an exploratory check for local CT direction conflicts."""
import base64
import hashlib
from io import BytesIO
import json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from sections import example, slices, DATA, HERE, RESULTS, IMAGES, VOLUMES
from native import PREFIXES


def tissue_angle(plane):
    """2D structure tensor on a single XY slice. Principal direction is the normal."""
    y,x=np.gradient(ndi.gaussian_filter(plane.astype(float),1.2))
    xx,yy,xy=[ndi.gaussian_filter(a,5) for a in [x*x,y*y,x*y]]
    coherence=np.hypot(xx-yy,2*xy)/np.maximum(xx+yy,1.e-8)
    tangent=.5*np.arctan2(2*xy,xx-yy)+np.pi/2
    return tangent, (coherence>=.35) & ((xx+yy)>1.)


def conflicts(lines, tangent, reliable):
    errors=[]
    for a,b in lines:
        v=b-a
        steps=int(np.ceil(np.linalg.norm(v)))
        if not steps:
            continue
        ix,iy=np.rint(a+((np.arange(steps)+.5)/steps)[:,None]*v).astype(int).T
        h,w=tangent.shape
        good=(ix>=12)&(ix<w-12)&(iy>=12)&(iy<h-12)
        ix,iy=ix[good],iy[good]
        keep=reliable[iy,ix]
        diff=np.arctan2(v[1],v[0])-tangent[iy,ix][keep]
        errors.extend(np.degrees(np.arccos(np.clip(abs(np.cos(diff)),0.,1.))))
    return errors


def cached(group,suffix=''):
    manifest=json.loads((RESULTS/(group+suffix+'-ct.json')).read_text())
    blocks={}
    for key,digest in manifest.items():
        parts=key.split('/')[-3:]
        raw=(DATA/group/('_'.join(parts)+'.bin')).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError('Corrupt local CT')
        blocks[tuple(map(int,parts))]=np.frombuffer(raw,np.uint8).reshape(128,128,128)
    return blocks


def plane_at(blocks,x,y,z,d):
    plane=np.zeros((2*d+1,2*d+1),dtype='u1')
    for i in range((y-d)//128,(y+d)//128+1):
        for j in range((x-d)//128,(x+d)//128+1):
            key=(z//128,i,j)
            if key not in blocks:
                return None
            top,left=i*128,j*128
            a,b=max(y-d,top),min(y+d+1,top+128)
            c,e=max(x-d,left),min(x+d+1,left+128)
            plane[a-y+d:b-y+d,c-x+d:e-x+d]=blocks[key][z%128,a-top:b-top,c-left:e-left]
    return plane


def encode(image):
    data=BytesIO()
    Image.fromarray(image).save(data,format='PNG')
    return base64.b64encode(data.getvalue()).decode('ascii')


def review(group,component=7,custom=None):
    ref, hole, vc, ours, tag = example(group, component) if custom is None else custom
    known=np.isfinite(ref).all()
    meshes=([ref] if known else [])+[vc,ours]
    names=(['Published mesh'] if known else [])+['Villa','Collar']
    cx,cy,cz=map(int,meshes[0][hole].mean(axis=0).round())
    d=99 if known else 146
    blocks=cached(group, '' if component==7 or custom is not None else f'-{component}')
    frames=[]
    all_errors={k:[] for k in names}
    low,high=np.percentile(plane_at(blocks,cx,cy,cz,d),[1,99.7])
    for z in range(cz-40,cz+41,4):
        plane=plane_at(blocks,cx,cy,z,d)
        if plane is None:
            continue
        tangent,reliable=tissue_angle(plane)
        img=encode(np.clip((plane-low)*255/max(1.,high-low),0,255).astype('u1'))
        strokes={}
        for key, mesh in zip(names,meshes):
            lines=np.array(slices(mesh,hole,z)).reshape(-1,2,2)-[cx-d,cy-d]
            strokes[key]=lines.round(2).tolist()
            all_errors[key].extend(conflicts(lines,tangent,reliable))
        frames.append(dict(z=z, image=img, strokes=strokes))
    summary={}
    for key,e in all_errors.items():
        summary[key]=dict(n=len(e),degrees=float(np.median(e)) if e else None,
                          conflict_pct=float(np.mean(np.array(e)>30)*100) if e else None)
    print(group,len(frames),summary,flush=True)
    return dict(group=group, tag=tag, center=cz, spacing=PREFIXES[group][1], frames=frames, stats=summary)


def build():
    reviews=[review(g) for g in VOLUMES]
    summary={r['group']:dict(slices=len(r['frames']),**r['stats']) for r in reviews}
    (RESULTS/'orientation.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    (HERE/'private/cuts.js').write_text('const cuts='+json.dumps(reviews,separators=(',',':'))+';\n',encoding='utf8')


if __name__=='__main__':
    build()
