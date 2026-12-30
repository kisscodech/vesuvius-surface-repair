"""Synthetic controls for the XY check, including failure outside a center slab."""
from pathlib import Path
import tempfile
import json
import numpy as np
import pytest
from scipy import ndimage as ndi

from .fullspan import node_check, _angle


@pytest.fixture
def folder():
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent, prefix='ct-test-') as tmp:
        yield Path(tmp)


def test_equivalent_tensor_direction_at_center():
    y,x=np.mgrid[:53,:53]
    image=120+85*np.sin(.35*(x+2*y))
    normal=np.array([2.,2.,1.])
    gy,gx=np.gradient(ndi.gaussian_filter(image,1.2))
    xx,yy,xy=[ndi.gaussian_filter(a,5)[26,26] for a in (gx*gx,gy*gy,gx*gy)]
    direction=.5*np.arctan2(2*xy,xx-yy)
    ref=np.degrees(np.arccos(abs(np.cos(direction-np.pi/4))))
    for sign in [-1,1]:
        status,delta=_angle(image,sign*normal)
        assert status=='measured'
        assert abs(delta-ref)<1.e-8
    assert _angle(image,np.array([.01,.05,1.]))==('projection',None)
    assert _angle(np.full_like(image,5),normal)==('weak',None)


def surface():
    r,c=np.mgrid[:13,:11]
    # X crosses a chunk boundary and Z exceeds the center slab by 50 voxels at each end.
    mesh=np.stack([108.+4*c, np.full_like(r,62.), 8.+10*r],-1)
    hole=(r>0)&(r<12)&(c>=4)&(c<=6)
    return mesh,hole


def blocks(folder,outer_conflict=False):
    y,x=np.mgrid[:128,:128]
    for ix in [0,1]:
        volume=np.empty((128,)*3,np.uint8)
        volume[:]=120+100*np.sin(.3*y)
        if outer_conflict:
            volume[:23]=volume[113:]=120+100*np.sin(.3*(x+128*ix))
        volume.tofile(folder/f'0_0_{ix}.bin')


def test_full_coverage_and_conflict_at_ends(folder):
    mesh,hole=surface()
    blocks(folder)
    s=node_check(mesh,hole,folder,tiles=True,details=True)
    assert s['status']=='inspect' and s['n']==s['covered']==s['reliable']==33
    assert s['conflicts']==0 and len(s['nodes'])==33
    blocks(folder,outer_conflict=True)
    s=node_check(mesh,hole,folder,tiles=True,details=True)
    assert s['status']=='hold, direction conflict'
    assert s['conflicts']==6 and s['degrees']<1.e-6
    assert {q['xyz'][2] for q in s['nodes'] if q['error_deg']>30}=={18,118}


def test_missing_chunk_and_zarr_array_boundary(folder):
    mesh,hole=surface()
    result=node_check(mesh,hole,folder,tiles=True)
    assert result['status']=='hold, low coverage'
    assert result['clipped']==33 and result['degrees'] is None
    blocks(folder)
    root=folder/'zarr'
    path=root/'0'/'0'
    path.mkdir(parents=True)
    spec=dict(zarr_format=2,chunks=[128]*3,dtype='|u1',order='C',compressor=None,
              dimension_separator='/',shape=[118,128,256])
    (root/'.zarray').write_text(json.dumps(spec))
    for i in [0,1]:
        (path/str(i)).write_bytes((folder/f'0_0_{i}.bin').read_bytes())
    result=node_check(mesh,hole,root)
    assert result['clipped']==3 and result['reliable']==30
    assert result['status']=='hold, low coverage'


def test_invalid_inputs(folder):
    mesh,hole=surface()
    with pytest.raises(ValueError):
        node_check(mesh,np.ones_like(hole),folder,True)
    disconnected=hole.copy()
    disconnected[6]=False
    with pytest.raises(ValueError, match='8-connected'):
        node_check(mesh,disconnected,folder,True)
    mesh[1,4]=-1
    with pytest.raises(ValueError):
        node_check(mesh,hole,folder,True)
