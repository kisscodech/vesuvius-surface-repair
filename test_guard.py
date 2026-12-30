import json
import numpy as np
import pytest
import tifffile
from guard import screen, neighborhood
from repair import export
from test_repair import sheet


def test_hold_without_scan_coverage(tmp_path):
    src=tmp_path/'example.tifxyz'
    src.mkdir()
    root=tmp_path/'scan'
    root.mkdir()
    grid=sheet()
    grid[11:15,9:13]=-1
    (src/'meta.json').write_text(json.dumps(dict(format='tifxyz',scale=[.5,.5])))
    for i,c in enumerate('xyz'):
        tifffile.imwrite(src/(c+'.tif'),grid[...,i])
    target=tmp_path/'check'
    rows=screen(src,root,target,True)
    assert rows[0]['status']=='hold, low coverage'
    assert not (target/'provisional').exists()
    (src/'mask.tif').write_bytes(b'')
    with pytest.raises(ValueError, match="Extra masks"):
        export(src,tmp_path/'new')


def test_reject_wrong_volume(tmp_path):
    (tmp_path/'.zarray').write_text(json.dumps(dict(chunks=[64]*3)))
    with pytest.raises(ValueError, match="Expected uncompressed"):
        neighborhood(tmp_path,30,60,40,False)
