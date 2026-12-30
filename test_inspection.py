import numpy as np
from inspection import tissue_angle, conflicts, plane_at
from sections import slices
from triage import verdict


def test_ct_direction_invariant_to_sign():
    yy,xx=np.mgrid[:121,:121]
    image=120.+90*np.sin(yy*.46)
    tangent,mask=tissue_angle(image)
    assert mask.mean()>.98
    for a,b in [([20,44],[101,44]),([101,44],[20,44])]:
        assert max(conflicts(np.array([[a,b]]),tangent,mask)) < 1.e-5
    vertical=np.array([[[31,18],[31,100]]])
    assert min(conflicts(vertical,tangent,mask))>89.99
    assert not tissue_angle(np.ones((64,64)))[1].any()


def test_slices_follow_plane():
    y,x=np.mgrid[:5,:5]
    points=np.stack([x,y,10+y],axis=-1).astype(float)
    mesh=np.ones((5,5),bool)
    lines=np.asarray(slices(points,mesh,12.6))
    assert len(lines)==8
    np.testing.assert_allclose(lines[...,1],2.6)
    assert not slices(points,mesh,9)


def test_ct_blocks_never_silently_substitute():
    arr=np.ones((128,128,128),'u1')
    blocks={(0,0,0):arr}
    assert plane_at(blocks,128,60,0,15) is None
    blocks[(0,0,1)]=arr*2
    v=plane_at(blocks,128,60,0,15)
    assert v.shape==(31,31) and (v[:,:15]==1).all() and (v[:,15:]==2).all()


def test_coverage_and_angle_hold():
    record=dict(frames=list(range(12)),stats={'test':dict(n=199,degrees=1.,conflict_pct=0.)})
    assert verdict(record,'test')=='hold, low coverage'
    record['stats']['test'].update(n=200,conflict_pct=11.)
    assert verdict(record,'test')=='hold, direction conflict'
    record['stats']['test'].update(conflict_pct=3.)
    assert verdict(record,'test')=='inspect'
