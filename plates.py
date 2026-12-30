"""Produce comparison figures from the published CT arrays. Run after ct_test.py."""
import csv,json,sys
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import hashlib
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from extended import evaluate as E
from collar import estimate
from guided import refine
from ct_data import HERE, CACHE, FRAMES
from sections import BASE,VOLUMES,slices
from villa_cli import native_fill
from overlap import distance_to_patch

FIG=HERE/'figures'
INPUT=HERE/'results/extended'
PICKS=[('20250919125302',13),('20250928235953',37),('20250919125302',14),('20250919125605',27)]


def plate_blocks(g,keys,sid,cid,allow):
    base=BASE+g+'/volumes/'+FRAMES[g]+'-masked.zarr/0/'
    lock=INPUT/f'plate-{sid}-{cid}.json'
    prior=json.loads(lock.read_text()) if lock.exists() else {}
    def block(k):
        url=base+'/'.join(map(str,k))
        file=CACHE/g/('_'.join(map(str,k))+'.bin')
        if prior.get(url)=='absent':
            return k,None,url
        if allow and not file.exists():
            try:
                with urlopen(url,timeout=40) as r:
                    buf=r.read(128**3+1)
                if len(buf)!=128**3: raise ValueError('Wrong tile size')
                file.write_bytes(buf)
            except HTTPError as e:
                if e.code!=404:raise
                return k,None,url
        return k,file.read_bytes(),url
    with ThreadPoolExecutor(5) as pool:
        fetched=list(pool.map(block,sorted(keys)))
    hashes={url:('absent' if buf is None else hashlib.sha256(buf).hexdigest()) for k,buf,url in fetched}
    if prior and hashes!=prior:raise ValueError('Changed CT input')
    if not prior:lock.write_text(json.dumps(hashes,indent=2)+'\n')
    return {k:v for k,v,url in fetched}


def arrays(mesh,m):
    y,x=np.where(m)
    j,i=np.mgrid[(y.min()-2)*20:(y.max()+2)*20+1,(x.min()-2)*20:(x.max()+2)*20+1]/20
    p=np.stack([ndi.map_coordinates(mesh[...,c],[j,i],order=3) for c in range(3)],axis=-1)
    n=np.cross(*np.gradient(p,axis=(0,1)))
    n/=np.maximum(1.e-8,np.linalg.norm(n,axis=2,keepdims=True))
    return [p+d*n for d in (-3,0,3)],ndi.map_coordinates(m.astype(float),[j,i],order=0)


def need(q):
    a,b,c=np.floor(q).reshape(-1,3).astype(int).T
    out=set()
    for i in [0,1]:
        for j in [0,1]:
            for k in [0,1]:
                for v in np.unique(((a+i)//128)*10**6+((b+j)//128)*1000+((c+k)//128)):
                    out.add((int(v%1000),int((v//1000)%1000),int(v//1000000)))
    return out


def create(sid,cid,allow):
    r=next(k for k in json.loads((INPUT/'chosen.json').read_text()) if k['source']==sid and k['component']==cid)
    g=r['group']
    ref,m,peer,spacing=E.inputs(r)
    original=ref.copy()
    original[m]=estimate(ref,m)[0].astype('f4')
    new,info=refine(original,m,CACHE/g)
    vc,_=native_fill(ref,m)
    meshes=[vc,original,new]
    actual=next(k for k in csv.DictReader((INPUT/'guided.csv').open()) if k['source']==sid and int(k['component'])==cid)
    errors=[distance_to_patch(a[m],peer).mean()*spacing for a in meshes]
    if abs(errors[-1]-float(actual['ct_um']))>1.e-4:
        raise RuntimeError('Different result from benchmark')
    x,y,z=map(int,original[m].mean(axis=0).round())
    radius=int(np.clip(np.max(abs(original[m,:2]-[x,y]))+24,106,228))
    yy,xx=np.mgrid[y-radius:y+radius+1,x-radius:x+radius+1]
    plane=np.stack([xx,yy,np.full_like(xx,z)],-1)
    keys=need(plane)
    sources=[]
    for a in meshes:
        points,mask=arrays(a,m)
        sources.append(points)
        for arr in points:keys |= need(arr)
    print(g,cid,len(keys),'tiles',flush=True)
    assert len(keys)<=75
    VOLUMES[g]=FRAMES[g]
    blocks=plate_blocks(g,keys,sid,cid,allow)
    lo,hi=np.min(list(blocks),0),np.max(list(blocks),0)
    vol=np.full((hi-lo+1)*128,np.nan,dtype='f4')
    for key,buf in blocks.items():
        if buf is None:continue
        i,j,k=128*(key-lo)
        vol[i:i+128,j:j+128,k:k+128]=np.frombuffer(buf,np.uint8).reshape(128,128,128)
    def take(q):
        return ndi.map_coordinates(vol,np.moveaxis(q[...,::-1]-128*lo,-1,0),order=1,output=np.float32)
    images=[np.mean([take(q) for q in samples],axis=0) for samples in sources]
    xy=take(plane)
    vmin,vmax=np.nanpercentile(images,[1,99.5])
    top,bottom=np.nanpercentile(xy,[1,99.6])
    cmap=plt.get_cmap('gray').with_extremes(bad='#493552')
    names=['Villa 583a11a','Geometry only','CT-guided proposal' if m.sum()>=64 else 'CT screen · no motion']
    ink=['#ffba68','#f2d693','#81efae']
    fig=plt.figure(figsize=(12.5,9.6),facecolor='#102330')
    fig.text(.04,.948,f'{g}    /    Natural mesh gap {cid}',color='white',weight='bold',size=19)
    fig.text(.04,.908,f'Segment {sid}    ·    {r["nodes"]} missing nodes    ·    Comparison mesh {r["target"]}',color='#c9dbe6',size=11)
    decision='For inspection' if actual['status']=='inspect' else 'Withheld'
    fig.text(.955,.946,decision,ha='right',color=ink[2] if decision.startswith('For') else ink[0],weight='bold',size=13)
    cuts=slices(peer,np.ones(peer.shape[:2],bool),z)
    for i,(mesh,pic) in enumerate(zip(meshes,images)):
        left=.04+i*.312
        a=fig.add_axes([left,.492,.295,.32])
        b=fig.add_axes([left,.082,.295,.372])
        fig.text(left+.1475,.858,names[i],weight='bold',color=ink[i],ha='center',fontsize=13)
        fig.text(left+.1475,.829,f'{errors[i]:.2f} µm mean distance',color='white',ha='center',fontsize=10)
        a.imshow(pic,vmin=vmin,vmax=vmax,cmap=cmap,interpolation='nearest')
        a.contour(mask,levels=[.5],colors=ink[i],linewidths=.7)
        b.imshow(xy,vmin=top,vmax=bottom,cmap=cmap,extent=(x-radius-.5,x+radius+.5,y+radius+.5,y-radius-.5))
        b.add_collection(LineCollection(slices(mesh,m,z),colors=ink[i],linewidths=1.6))
        b.add_collection(LineCollection(cuts,colors='#52ecff',linewidths=1,linestyles=(0,(4,3))))
        b.plot([x-radius+10,x-radius+10+500/spacing],[y+radius-11]*2,color='white',lw=2)
        b.set_xlim(x-radius,x+radius)
        b.set_ylim(y+radius,y-radius)
        a.axis('off');b.axis('off')
    fig.text(.04,.049,f'XY at z = {z}    ·    Solid line = repair    ·    Dashed cyan = second mesh    ·    White bar = 0.5 mm',color='white',size=10)
    fig.text(.04,.021,'Surface texture above, raw XY below. Purple indicates missing CT.   Vesuvius Challenge CT / CC BY-NC 4.0   ·   Alternate tracing only.',color='#c4d6dc',size=9)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/f'{g}-{cid}.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    for case in PICKS:
        create(*case,'--fetch' in sys.argv)
