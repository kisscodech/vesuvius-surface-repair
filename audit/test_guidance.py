"""Synthetic 20-voxel grids and local CT. No download or real scan required."""
import json
from pathlib import Path
import tempfile

import numpy as np
import pytest
import tifffile

import guided
import repair


def scene():
    r,c=np.mgrid[:20,:20]
    plane=np.stack([66+20*c,64+0*r,66+20*r],axis=-1).astype('f4')
    hole=np.zeros(plane.shape[:2],bool)
    hole[6:14,6:14]=True
    return plane,hole


def bow(x,z):
    # Zero height at the nearest known rim (x or z at 166 or 346).
    return 12*np.cos(np.pi*(x-256)/180)*np.cos(np.pi*(z-256)/180)


def scan(root,kind='curved'):
    root.mkdir()
    z,y,x=np.ogrid[:128,:128,:128]
    for iz in [1,2]:
        for ix in [1,2]:
            if kind=='partial' and (iz,ix)==(1,1):
                continue
            xx,zz=x+128*ix,z+128*iz
            if kind=='constant':
                phase=0
            elif kind=='conflict':
                phase=xx
            elif kind=='tilted':
                phase=(xx+2*y+3*zz)/np.sqrt(14.)
            else:
                phase=y-64-bow(xx,zz)
            array=np.broadcast_to(127+100*np.cos(.39*phase),(128,)*3)
            array.astype('u1').tofile(root/f'{iz}_0_{ix}.bin')


def write_input(root,grid):
    root.mkdir()
    for k,name in enumerate('xyz'):
        tifffile.imwrite(root/(name+'.tif'),grid[...,k],metadata=None)
    (root/'meta.json').write_text(json.dumps(dict(format='tifxyz',scale=[.05,.05])))


@pytest.fixture
def folder():
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent,prefix='guided-test-') as tmp:
        yield Path(tmp)


def test_xyz_order_and_normal_sign_across_chunk_boundary(folder):
    path=folder/'scan'
    scan(path,'tilted')
    reader=guided.Tiles(path)
    # Repeated rows straddle the boundary between two 24-patch batches.
    points=np.tile([[255.,63.,257.],[257.,65.,255.],[265.,61.,273.]],(10,1))
    observed,strength,coverage=guided.orientations(reader,points)
    reference=np.array([1.,2.,3.])/np.sqrt(14.)
    assert coverage.all() and strength.min()>.95
    assert np.abs(observed@reference).min()>.995
    reader.block.cache_clear()


def test_bounded_motion_toward_ct_and_repeatability(folder):
    path=folder/'scan'
    scan(path)
    plane,hole=scene()
    original=plane.copy()
    adjusted,log=guided.refine(plane,hole,path)
    second,repeat=guided.refine(plane,hole,path)
    assert log==repeat
    np.testing.assert_array_equal(adjusted,second)
    np.testing.assert_array_equal(plane,original)
    np.testing.assert_array_equal(adjusted[~hole],plane[~hole])
    np.testing.assert_array_equal(adjusted[...,[0,2]],plane[...,[0,2]])
    move=adjusted[hole]-plane[hole]
    heights=bow(plane[hole,0],plane[hole,2])
    assert log['status']=='inspect' and log['peak_unclipped']>6
    assert 5.99<=np.linalg.norm(move,axis=1).max()<=6.00001
    assert np.mean(abs(heights-move[:,1]))<np.mean(abs(heights))
    # Reverse the grid's normal convention. Physical motion must be unchanged.
    flipped,_=guided.refine(plane[:,::-1],hole[:,::-1],path)
    np.testing.assert_allclose(flipped[:,::-1],adjusted,atol=1.e-5,rtol=0.)
    # Windows must release memory maps as soon as refine returns.
    tile=path/'1_0_1.bin'
    tile.rename(path/'moved.bin')


def test_small_mask_is_screened_without_moving_it(folder):
    path=folder/'scan'
    scan(path)
    plane,hole=scene()
    hole[6,6]=False
    result,log=guided.refine(plane,hole,path)
    assert hole.sum()==63 and log['reliable']>0 and log['peak_unclipped']>0
    assert log['mean_adjustment']==0.
    np.testing.assert_array_equal(result,plane)


@pytest.mark.parametrize('kind,reason',[
    ('constant','hold, ambiguous orientation'),
    ('conflict','hold, orientation conflict'),
    ('partial','hold, incomplete CT'),
])
def test_unusable_ct_rolls_back_entire_component(folder,kind,reason):
    path=folder/'scan'
    scan(path,kind)
    plane,hole=scene()
    plane[hole]=-1.
    src=folder/'source.tifxyz'
    write_input(src,plane)
    log=repair.export(src,folder/'demo',ct=path,tiles=True)
    assert log['changed_nodes']==0 and log['components'][0]['status']==reason
    assert not tifffile.imread(folder/'demo'/'proposed.tif').any()
    np.testing.assert_array_equal(repair.load(folder/'demo'/'demo.tifxyz'),plane)
    np.testing.assert_array_equal(repair.load(src),plane)
    stats=log['components'][0]['orientation']
    if kind=='constant':
        assert stats['reliable']==0 and stats['mean_adjustment']==0
    if kind=='partial':
        assert 0<stats['covered']<stats['edges']


def test_export_preserves_anchors_and_ignores_masked_xyz(folder):
    path=folder/'scan'
    scan(path)
    plane,hole=scene()
    proposals=[]
    for name,marker in [('missing',[-1.,-1.,-1.]),('unknown',[np.nan,777.,456.])]:
        original=plane.copy()
        original[hole]=marker
        src=folder/(name+'.tifxyz')
        write_input(src,original)
        log=repair.export(src,folder/name,ct=path,tiles=True)
        assert log['changed_nodes']==64
        assert log['components'][0]['status']=='inspect'
        assert log['components'][0]['xy']['covered']==64
        assert log['components'][0]['orientation']['mean_adjustment']>0.
        np.testing.assert_array_equal(repair.load(src),original)
        np.testing.assert_array_equal(tifffile.imread(folder/name/'proposed.tif'),hole)
        filled=repair.load(folder/name/(name+'.tifxyz'))
        np.testing.assert_array_equal(filled[~hole],plane[~hole])
        assert np.isfinite(filled).all()
        proposals.append(filled)
    np.testing.assert_array_equal(*proposals)
