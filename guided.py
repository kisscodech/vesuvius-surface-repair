"""Estimate bounded normal displacements using 3-D local orientations from CT."""
from pathlib import Path
from functools import lru_cache, partial
from itertools import product
import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.linalg import spsolve
from collar import safety


class Tiles:
    """Raw scan reader for local, uncompressed 128^3 uint8, slash-separated Zarr v2 or flat tiles."""
    def __init__(self,root,tiles=True):
        self.root=Path(root)
        self.tiles=tiles
        self.block=lru_cache(maxsize=32)(partial(Tiles._block,self.root,self.tiles))

    @staticmethod
    def _block(root,tiles,z,y,x):
        path=root/f'{z}_{y}_{x}.bin' if tiles else root/str(z)/str(y)/str(x)
        if not path.is_file() or path.stat().st_size!=128**3:
            return None
        return np.memmap(path,dtype='u1',mode='r',shape=(128,)*3)

    def patch(self,xyz,r=10):
        lim=np.rint(xyz[::-1]).astype(int)-r
        hi=lim+2*r+1
        out=np.empty((2*r+1,)*3,'f4')
        for index in product(*(range(a//128,(b-1)//128+1) for a,b in zip(lim,hi))):
            tile=self.block(*index)
            if tile is None: return None
            origin=np.array(index)*128
            low,high=np.maximum(lim,origin),np.minimum(hi,origin+128)
            def sl(start):
                return tuple(slice(v,w) for v,w in zip(low-start,high-start))
            out[sl(lim)]=tile[sl(origin)]
        return out


def unit(vec):
    return vec/np.maximum(np.linalg.norm(vec,axis=-1,keepdims=True),1.e-9)


def orientations(reader,points):
    """Smoothed structure tensor. Largest eigenvector estimates the layer normal."""
    vectors=np.zeros_like(points,dtype=float)
    strength=np.zeros(len(points))
    covered=np.zeros(len(points),bool)
    w=np.exp(-np.arange(-10,11)**2/(2*4.2**2)).astype('f4')
    weight=(w[:,None,None]*w[None,:,None]*w[None,None,:]).ravel()
    weight/=weight.sum()
    for lo in range(0,len(points),24):
        chunk=points[lo:lo+24]
        cubes=[reader.patch(p) for p in chunk]
        idx=np.array([i for i,t in enumerate(cubes) if t is not None],dtype=int)
        if not idx.size: continue
        buf=ndi.gaussian_filter(np.stack([cubes[i] for i in idx]),(0,1.2,1.2,1.2))
        grad=np.stack(np.gradient(buf,axis=(3,2,1)),axis=1).reshape(len(idx),3,-1)
        tensor=(grad*weight)@grad.swapaxes(1,2)
        lam,v=np.linalg.eigh(tensor)
        vectors[lo+idx]=v[:,:,-1]
        covered[lo+idx]=True
        strength[lo+idx]=(lam[:,-1]-lam[:,-2])/np.maximum(lam[:,-1],1.)
    return vectors,strength,covered


def samples(filled,hole,reader):
    """Supply a geometry proposal, never hidden true coordinates or the other mesh."""
    normal=unit(np.cross(*np.gradient(filled,axis=(0,1))))
    ids=np.arange(hole.size).reshape(hole.shape)
    edges=[]
    for a,b in [(ids[:-1],ids[1:]),(ids[:,:-1],ids[:,1:])]:
        take=hole.flat[a]|hole.flat[b]
        edges.append(np.stack([a[take],b[take]],1))
    edges=np.vstack(edges)
    u,v=edges.T
    p=filled.reshape(-1,3)
    obs,coherence,covered=orientations(reader,(p[u]+p[v])*.5)
    avg=unit(normal.reshape(-1,3)[u]+normal.reshape(-1,3)[v])
    signed=np.sum(obs*avg,axis=1)
    obs=np.where(signed[:,None]<0,-obs,obs)
    angle=np.degrees(np.arccos(np.clip(abs(signed),0.,1.)))
    return edges,normal,obs,coherence,angle,covered


def solve(filled,hole,measured,damping=.02,smooth=.15,cap=6.):
    """Linearized normal integration with zero displacement at observed neighbors."""
    edges,normal,obs,q,angle,covered=measured
    a,b=edges.T
    pos=filled.reshape(-1,3)
    nn=normal.reshape(-1,3)
    count=len(a)
    row=np.arange(count)
    def difference(left,right):
        op=sparse.csr_matrix((np.r_[-left,right],(np.r_[row,row],np.r_[a,b])),
                             shape=(count,hole.size))
        return op[:,hole.ravel()]
    dot=lambda x,y:np.sum(x*y,axis=-1)
    target=-dot(pos[b]-pos[a],obs)
    op=difference(dot(obs,nn[a]),dot(obs,nn[b]))
    grad=difference(np.ones(count),np.ones(count))
    confidence=np.clip((q-.15)/.5,0,1)*np.clip((35.-angle)/15,0,1)
    anchor=damping*sparse.eye(hole.sum())+smooth*(grad.T@grad)
    delta=np.zeros(hole.sum())
    for _ in range(3):
        robust=np.minimum(1.,2./np.maximum(abs(op@delta-target),1.e-6))
        lhs=op.T@sparse.diags(confidence*robust)
        delta=spsolve((lhs@op+anchor).tocsc(),lhs@target)
    proposal=filled.copy()
    shift=np.clip(delta,-cap,cap) if hole.sum()>=64 else np.zeros_like(delta)
    proposal[hole]=(filled[hole]+shift[:,None]*normal[hole]).astype('f4')
    ok,why=safety(proposal,hole)
    exposed=(q>=.35)&covered
    bad=np.mean(angle[exposed]>30) if exposed.any() else 1.
    stats=dict(edges=count,covered=int(covered.sum()),reliable=int(exposed.sum()),
               large_angle_fraction=float(bad),mean_adjustment=float(np.mean(abs(shift))),
               peak_unclipped=float(abs(delta).max()),geometry=why)
    if not covered.all(): stats['status']='hold, incomplete CT'
    elif exposed.mean()<.6: stats['status']='hold, ambiguous orientation'
    elif bad>.10: stats['status']='hold, orientation conflict'
    elif not ok: stats['status']='hold, '+why
    else: stats['status']='inspect'
    return proposal,stats


def refine(filled,hole,root,tiles=True):
    grid=np.asarray(filled,dtype=float)
    return solve(grid,hole,samples(grid,hole,Tiles(root,tiles)))


def apply_to_components(grid,out,edits,report,ct,tiles):
    """Keep only candidates passing the geometry, 3-D direction and every-node XY checks."""
    from audit.fullspan import node_check, _reader
    _reader(ct,tiles)  # validate layout even if the first proposal has no tile
    for item in report:
        if item['status']!='passed':
            continue
        y,x,yy,xx=item['bounds_rc']
        box=np.s_[y-5:yy+5,x-5:xx+5]
        hole=edits[box].astype(bool)
        if int(hole.sum())!=item['size']:
            raise ValueError('A different component entered the repair window')
        adjusted,stats=refine(out[box],hole,ct,tiles)
        check=(node_check(adjusted,hole,ct,tiles) if stats['geometry']=='passed'
               else {'status':'hold, geometry failed'})
        item.update(orientation=stats,xy=check)
        item['status']=stats['status'] if stats['status']!='inspect' else check['status']
        if item['status']=='inspect':
            out[box][hole]=adjusted[hole]
        else:
            out[box][hole]=grid[box][hole]
            edits[box][hole]=0
