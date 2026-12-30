import json
import numpy as np
import pytest
import tifffile
from collar import estimate, interpolate, simplex, safety, valid
from repair import proposals, export, load


def sheet(n=31):
    i, j = np.mgrid[:n,:n]
    return np.stack([100+2*j, 100+2*i, 1000+i-j],-1).astype('f4')


def test_affine_reproduction_no_leakage():
    grid = sheet()
    hole = np.zeros(grid.shape[:2],bool)
    hole[8:18,13:19] = True
    hole[10:13,11:14] = True
    value, weights, candidates = estimate(grid,hole)
    assert np.allclose(candidates,grid[hole],rtol=0,atol=1.e-7)
    assert weights.min()>=0. and np.isclose(weights.sum(),1.)
    grid[hole] = np.nan
    value2, *_ = estimate(grid,hole)
    np.testing.assert_array_equal(value,value2)


def test_bending_reproduces_quadratic():
    grid=sheet().astype(float)
    grid[...,2] += (.03125*(grid[...,0]-130)**2)
    hole=np.zeros(grid.shape[:2],bool)
    hole[9:21,10:23]=True
    pred=interpolate(grid,hole,2)
    np.testing.assert_allclose(pred,grid[hole],rtol=0,atol=1.e-7)


def test_simplex_recover_weights():
    rng=np.random.default_rng(347)
    p=rng.normal(size=(3,12,3))
    for w in [[.2,.3,.5],[0,.8,.2],[0,0,1]]:
        goal=np.einsum('i,ijk->jk',w,p)
        np.testing.assert_allclose(simplex(p,goal),w,atol=1.e-10)


def test_edge_proximity_and_neighbors_rejected():
    g=sheet()
    g[1:6,8]=-1
    g[11,11]=-1
    g[14,14]=np.nan
    out, changed, notes = proposals(g)
    assert changed.sum()==0 and len(notes)==3
    np.testing.assert_array_equal(out,g)


def test_select_full_components_only():
    g=sheet()
    g[7:10,8]=-1
    g[18:20,20]=-1
    sel=np.zeros(g.shape[:2],bool)
    sel[7,8]=True
    sel[18:20,20]=True
    out,changed,notes=proposals(g,sel)
    assert changed.sum()==2 and np.all(out[7:10,8]==-1)
    assert notes[0]['status']=='not wholly selected'
    sel[1,1]=True
    with pytest.raises(ValueError):
        proposals(g,sel)


def test_geometry_guard():
    g=sheet()
    hole=np.zeros(g.shape[:2],bool)
    hole[15,15]=True
    assert safety(g,hole)[0]
    g[15,15]=g[15,16]
    assert not safety(g,hole)[0]
    g[15,15]=np.nan
    assert not safety(g,hole)[0]


def test_large_and_border_rejected():
    g=sheet(71)
    g[0:8,1:11]=-1
    g[12:32,14:34]=-1
    g[40,20:43]=-1
    out, changed, notes = proposals(g)
    assert changed.sum()==0
    assert len(notes)==3 and notes[-1]['status']=='outside size limits'


def test_export(tmp_path):
    g=sheet()
    g[9:12,11:14]=-1
    src = tmp_path/'example.tifxyz'
    src.mkdir()
    (src/'meta.json').write_text(json.dumps(dict(format='tifxyz',scale=[.5,.5])))
    for i, name in enumerate('xyz'):
        tifffile.imwrite(src/(name+'.tif'),g[...,i])
    dest=tmp_path/'test'
    stats=export(src,dest)
    assert stats['changed_nodes']==9
    result=load(dest/'test.tifxyz')
    np.testing.assert_array_equal(result,sheet())
    np.testing.assert_array_equal(load(src),g)
    np.testing.assert_array_equal(tifffile.imread(dest/'proposed.tif'),~valid(g))
    for bad in [src,src/'child',dest]:
        with pytest.raises(ValueError):
            export(src,bad)
